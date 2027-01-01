/**
 * BioPredict — a DeepSeek Harness plugin that analyses a drug molecule end to end.
 *
 * Three surfaces, matching how the user actually works:
 *   - the `biopredict` tool, so the agent can run one stage, the whole pipeline,
 *     or re-run a single stage after fixing it;
 *   - the `biopredict` skill, carrying the rules that keep the output honest
 *     (what may be asserted, what must be marked as predicted);
 *   - a system-prompt card naming the pipeline and its stages.
 *
 * The analysis itself is Python: RDKit for chemistry, the public datasources for
 * pharmacology. This file only shells out to it and shapes the answers, so the
 * science can be tested and re-run without DSH.
 */
import { spawn, spawnSync } from 'node:child_process'
import { existsSync, readFileSync, readdirSync, statSync } from 'node:fs'
import { dirname, join } from 'node:path'
import { fileURLToPath, pathToFileURL } from 'node:url'
import { createRequire } from 'node:module'

const ROOT = dirname(fileURLToPath(import.meta.url))
const PY_ROOT = join(ROOT, 'python')
export function venvPythonPath(root = ROOT, platform = process.platform) {
  return platform === 'win32'
    ? join(root, '.venv', 'Scripts', 'python.exe')
    : join(root, '.venv', 'bin', 'python')
}

function hasRequiredDeps(pythonCmd) {
  const probe = spawnSync(pythonCmd, ['-c', 'import rdkit, reportlab, requests'], {
    encoding: 'utf8',
    timeout: 15_000,
    windowsHide: true,
  })
  return !probe.error && probe.status === 0
}

export function resolvePython({ root = ROOT, platform = process.platform, checkImport = hasRequiredDeps } = {}) {
  const venvPy = venvPythonPath(root, platform)
  if (existsSync(venvPy)) {
    return { python: venvPy, source: 'venv' }
  }
  const candidates = platform === 'win32' ? ['python', 'python3'] : ['python3', 'python']
  for (const cmd of candidates) {
    if (checkImport(cmd)) {
      return { python: cmd, source: 'system' }
    }
  }
  return null
}
const SKILL = readFileSync(join(ROOT, 'skills', 'biopredict', 'SKILL.md'), 'utf8')
const VERSION = JSON.parse(readFileSync(join(ROOT, 'package.json'), 'utf8')).version

/** Stages, in pipeline order; ids are what the tool's `step` argument takes. */
const STAGES = [
  { id: 'input', index: 0, title: '输入解析：名称 / SMILES / InChI / PDF → 唯一分子' },
  { id: 'functional', index: 1, title: '官能团与化学本体：官能团识别 + 物化性质' },
  { id: 'structure3d', index: 2, title: '三维结构：构象生成与可视化' },
  { id: 'labels', index: 3, title: '说明书与类似药物：功能与机制检索' },
  { id: 'kg', index: 4, title: '知识图谱推理：靶点、机理与副作用' },
  { id: 'report', index: 5, title: '报告输出：HTML 控制台与 PDF' },
]
const STAGE_IDS = STAGES.map(s => s.id)

/** Cordis plugin identity. */
export const name = 'biopredict'
/** Tool registry, skill registry, and the system-prompt card. */
export const inject = ['tools', 'skills', 'systemPrompt']

const HOST_IMPORT_FALLBACKS = new Set([
  'ERR_MODULE_NOT_FOUND',
  'ERR_PACKAGE_PATH_NOT_EXPORTED',
  'ERR_UNSUPPORTED_DIR_IMPORT',
])

/**
 * Resolve a package DSH itself ships. A plugin loaded by absolute path from a
 * local checkout cannot rely on Node walking up to DSH's node_modules, so fall
 * back to a running-install anchor (see the Ducktor and honor-pc plugins).
 */
export async function hostImport(specifier, anchors) {
  try {
    return await import(specifier)
  } catch (error) {
    if (!HOST_IMPORT_FALLBACKS.has(error?.code)) throw error
    const attempts = []
    for (const anchor of anchors) {
      if (!anchor) continue
      try {
        const file = createRequire(anchor).resolve(specifier)
        return await import(pathToFileURL(file).href)
      } catch (importError) {
        attempts.push(`${anchor}: ${importError.message}`)
      }
    }
    throw new Error(
      `biopredict: cannot load ${specifier} from ${anchors.filter(Boolean).join('; ') || '(no anchor)'}.`
      + ` Attempts: ${attempts.join(' | ') || 'none'}`,
      { cause: error },
    )
  }
}

/**
 * Run the Python CLI and collect its output.
 *
 * TEMP/TMP are redirected into the workspace because this machine's sandbox
 * refuses writes to the user's real temp directory, which makes Python's own
 * tempfile module fail during any pip/venv work.
 */
function runPython(args, { cwd = ROOT, timeoutMs = 600_000, signal } = {}) {
  const python = resolvePython()?.python || venvPythonPath()
  const env = {
    ...process.env,
    PYTHONPATH: PY_ROOT,
    PYTHONIOENCODING: 'utf-8',
    TEMP: join(ROOT, '.tmp'),
    TMP: join(ROOT, '.tmp'),
  }
  return new Promise((resolve, reject) => {
    const child = spawn(python, args, {
      cwd,
      env,
      windowsHide: true,
      stdio: ['ignore', 'pipe', 'pipe'],
    })
    let stdout = ''
    let stderr = ''
    let settled = false
    const cap = 4 * 1024 * 1024

    const timer = setTimeout(() => {
      if (settled) return
      settled = true
      try { child.kill('SIGKILL') } catch { /* already gone */ }
      reject(new Error(`分析超时（${Math.round(timeoutMs / 1000)} 秒）。可以用 step 分步执行。`))
    }, timeoutMs)

    const onAbort = () => {
      if (settled) return
      settled = true
      clearTimeout(timer)
      try { child.kill('SIGKILL') } catch { /* already gone */ }
      reject(new Error('分析已取消'))
    }
    signal?.addEventListener('abort', onAbort, { once: true })

    child.stdout.on('data', chunk => {
      if (stdout.length < cap) stdout += chunk
    })
    child.stderr.on('data', chunk => {
      if (stderr.length < cap) stderr += chunk
    })
    child.on('error', error => {
      if (settled) return
      settled = true
      clearTimeout(timer)
      reject(new Error(`无法启动 Python：${error.message}。请确认 ${python} 存在。`))
    })
    child.on('close', code => {
      if (settled) return
      settled = true
      clearTimeout(timer)
      signal?.removeEventListener('abort', onAbort)
      resolve({ code, stdout, stderr })
    })
  })
}

/** Read a finished run's aggregate, or undefined when it does not exist. */
function readRun(outDir) {
  if (!outDir) return undefined
  const file = join(outDir, 'run.json')
  if (!existsSync(file)) return undefined
  try {
    return JSON.parse(readFileSync(file, 'utf8'))
  } catch {
    return undefined
  }
}

/** A one-line state per stage, for the tool's summary text. */
function stageLine(step) {
  const state = step.skipped ? '跳过' : step.ok ? (step.warnings?.length ? '警告' : '成功') : '失败'
  const evidence = step.evidence?.length ?? 0
  return `  ${String(step.index).padStart(2)}. ${step.title}  →  ${state}`
    + `  ${step.duration_ms ?? 0} ms  证据 ${evidence} 条`
}

/** The compact block an agent can quote without re-reading run.json. */
function summarise(run, outDir) {
  const lines = []
  const inputStep = run.steps?.find(s => s.id === 'input')
  const molecule = inputStep?.data?.molecule ?? {}
  const label = molecule.name || molecule.query || run.query

  lines.push(`BioPredict 分析：${label}${run.domain ? `（领域：${run.domain}）` : ''}`)
  if (molecule.formula) {
    lines.push(`分子式 ${molecule.formula}，MW ${molecule.mw ?? '?'} g/mol`)
  }
  if (molecule.isomeric_smiles) lines.push(`SMILES ${molecule.isomeric_smiles}`)
  if (molecule.inchikey) lines.push(`InChIKey ${molecule.inchikey}`)
  const ids = []
  if (molecule.cid) ids.push(`CID ${molecule.cid}`)
  if (molecule.chembl_id) ids.push(molecule.chembl_id)
  if (molecule.chebi) ids.push(molecule.chebi)
  if (molecule.rxcui) ids.push(`RxCUI ${molecule.rxcui}`)
  if (ids.length) lines.push(`标识 ${ids.join(' · ')}`)

  lines.push('')
  lines.push('步骤：')
  for (const step of run.steps ?? []) lines.push(stageLine(step))

  // Only the findings that are safe to quote: values a datasource actually gave.
  const functional = run.steps?.find(s => s.id === 'functional')
  const groups = functional?.data?.functional_groups ?? []
  if (groups.length) {
    lines.push('')
    lines.push('官能团：' + groups.map(g => `${g.name}${g.count > 1 ? `×${g.count}` : ''}`).join('、'))
  }
  const labelStep = run.steps?.find(s => s.id === 'labels')
  const functionish = labelStep?.data?.function_summary
  if (functionish) {
    lines.push('')
    lines.push('功能：' + String(functionish).replace(/\s+/g, ' ').slice(0, 400))
  }
  const kg = run.steps?.find(s => s.id === 'kg')
  const targets = kg?.data?.targets ?? []
  if (targets.length) {
    lines.push('')
    lines.push('靶点：' + targets.slice(0, 6)
      .map(t => `${t.gene || t.protein || t.uniprot || '?'}${t.action_type ? `(${t.action_type})` : ''}`)
      .join('、'))
  }
  const sideEffects = kg?.data?.side_effects ?? {}
  const counts = [
    ['说明书列明', sideEffects.from_labels?.length],
    ['不良事件计数', sideEffects.from_faers?.length],
    ['机制延伸候选', sideEffects.from_kg?.length],
  ].filter(([, n]) => typeof n === 'number' && n > 0)
  if (counts.length) {
    lines.push('副作用三类：' + counts.map(([k, n]) => `${k} ${n} 条`).join('，'))
  }

  lines.push('')
  lines.push(`产物目录 ${outDir}`)
  const report = run.steps?.find(s => s.id === 'report')
  if (report?.ok) {
    lines.push(`HTML 控制台 ${join(outDir, 'report.html')}`)
    lines.push(`PDF 报告 ${join(outDir, 'report.pdf')}`)
  }
  return lines.join('\n')
}

/** Check the runtime before spending minutes on a pipeline run. */
export function preflight({ root = ROOT, platform = process.platform, checkImport = hasRequiredDeps } = {}) {
  const problems = []
  const resolved = resolvePython({ root, platform, checkImport })
  if (!resolved) {
    const venvPy = venvPythonPath(root, platform)
    const relVenvPy = platform === 'win32' ? '.venv\\Scripts\\python.exe' : '.venv/bin/python'
    const pyCmd = platform === 'win32' ? 'python' : 'python3'
    problems.push(
      `缺少 Python 环境：${venvPy}（且系统 Python 未安装 rdkit / reportlab / requests）。\n`
      + '  修复：在插件根目录执行\n'
      + `    ${pyCmd} -m venv .venv\n`
      + `    ${relVenvPy} -m pip install rdkit reportlab requests\n`
      + `  （本机可用 uv 更快：uv pip install --python ${relVenvPy} rdkit reportlab requests）`,
    )
  }
  return problems
}

export async function apply(ctx) {
  const anchors = [ctx.get('profileContext')?.installAnchor, process.argv[1]].filter(Boolean)
  const { defineTool } = await hostImport('@deepseek-ai/dsh-tools', anchors)

  ctx.skills.register({
    name: 'biopredict',
    description:
      '用 BioPredict 分析一个药物的分子：官能团与化学本体、三维构象、说明书与类似药物、'
      + '知识图谱靶点与副作用，产出 HTML 可视化控制台和 PDF 报告。'
      + '用户给出药名/SMILES/InChI/分子式/PDF 结构图并想知道它的性质、机理、副作用时使用。',
    whenToUse:
      '用户要求分析某个药物的化学性质、作用机理、靶点或副作用，'
      + '或要求生成该药物的可视化分析报告时。',
    source: 'biopredict',
    content: SKILL,
    invocation: { modelInvocable: true, userInvocable: true },
  })

  ctx.tools.register(defineTool({
    name: 'biopredict',
    description:
      'BioPredict：药物分子六段分析流水线。'
      + '输入药名（中/英）、SMILES、InChI、分子式或 PDF 路径，'
      + '输出官能团与物化性质、三维构象与可视化、说明书与类似药物、'
      + '知识图谱靶点与三类副作用，最后生成 HTML 控制台和 PDF 报告。\n'
      + 'action=run 跑全流程；action=step 只重跑一个步骤；'
      + 'action=status 查看已有运行；action=stages 列出步骤；action=doctor 检查环境。',
    parameters: {
      action: {
        type: 'string',
        required: true,
        enum: ['run', 'step', 'status', 'stages', 'doctor'],
        description: 'run=跑完整流水线；step=重跑单步；status=查看已有运行；stages=列出步骤；doctor=环境自检。',
      },
      query: {
        type: 'string',
        description: '要分析的药物：中文名、英文名、SMILES、InChI、分子式或 PDF 文件路径。action=run 时必填。',
      },
      domain: {
        type: 'string',
        description: '治疗领域，例如 心血管、抗肿瘤、降糖。用于在同分异构体之间裁决和筛选相似药。',
      },
      step: {
        type: 'string',
        description: `action=step 时要重跑的步骤：${STAGE_IDS.join(' / ')}。`,
      },
      run_dir: {
        type: 'string',
        description: 'action=step/status 时的运行目录；省略则用最近一次运行。',
      },
      only: {
        type: 'string',
        description: '只跑部分步骤，逗号分隔，例如 input,functional。用于快速试验。',
      },
    },
    timeoutMs: 900_000,
    output: {
      schema: { type: 'string' },
      render: (_args, value) => [{ type: 'text', text: value }],
    },

    async execute(args, exec) {
      if (exec.signal.aborted) throw new Error('biopredict aborted')

      switch (args.action) {
        case 'stages':
          return [
            'BioPredict 六段流水线：',
            ...STAGES.map(s => `  ${s.index}. ${s.id.padEnd(12)} ${s.title}`),
            '',
            '用 action=step + step=<id> 重跑单步。',
          ].join('\n')

        case 'doctor': {
          const problems = preflight()
          if (problems.length) return '环境有问题：\n\n' + problems.join('\n\n')
          const probe = await runPython(['-c', 'import rdkit, reportlab, requests;'
            + 'print("rdkit", rdkit.__version__);'
            + 'print("reportlab", reportlab.Version)'], { timeoutMs: 60_000, signal: exec.signal })
          const activePy = resolvePython()?.python || venvPythonPath()
          return `环境正常。\n插件版本 ${VERSION}\nPython ${activePy}\n${probe.stdout.trim()}\n`
            + `工作目录 ${ROOT}`
        }

        case 'status': {
          const runDir = args.run_dir
            || guessLatestRun()
          if (!runDir) return '还没有任何运行记录。用 action=run 跑一个药物。'
          const run = readRun(runDir)
          if (!run) return `目录 ${runDir} 里没有 run.json。`
          return summarise(run, runDir)
        }

        case 'step': {
          if (!args.step) throw new Error('action=step 需要 step 参数')
          if (!STAGE_IDS.includes(args.step)) {
            throw new Error(`未知步骤 ${args.step}；可选：${STAGE_IDS.join(', ')}`)
          }
          const problems = preflight()
          if (problems.length) throw new Error(problems.join('\n\n'))
          const runDir = args.run_dir || guessLatestRun()
          if (!runDir) throw new Error('没有可用的运行目录；先 action=run 跑一次，或传 run_dir。')

          const result = await runPython(
            ['-m', 'biopredict.cli', 'step', '--run-dir', runDir, '--step', args.step],
            { timeoutMs: 600_000, signal: exec.signal },
          )
          const tail = [result.stdout.trim(), result.stderr.trim()].filter(Boolean).join('\n')
          if (result.code !== 0 && !tail) {
            throw new Error(`步骤 ${args.step} 失败（退出码 ${result.code}）`)
          }
          return `${tail}\n\n运行目录 ${runDir}`
        }

        case 'run':
        default: {
          if (!args.query) throw new Error('action=run 需要 query（药名 / SMILES / InChI / 分子式 / PDF 路径）')
          const problems = preflight()
          if (problems.length) throw new Error(problems.join('\n\n'))

          const cli = ['-m', 'biopredict.cli', 'run', '--query', args.query]
          if (args.domain) cli.push('--domain', args.domain)
          if (args.only) cli.push('--only', args.only)

          const result = await runPython(cli, { timeoutMs: 900_000, signal: exec.signal })
          if (result.code !== 0 && !result.stdout.trim()) {
            throw new Error(
              `分析失败（退出码 ${result.code}）：\n${result.stderr.trim() || '(无输出)'}`,
            )
          }
          // The CLI prints the summary block; hand it back verbatim so the agent
          // quotes the same numbers the terminal would show.
          const out = result.stdout.trim()
          const stderr = result.stderr.trim()
          return stderr ? `${out}\n\n--- 步骤日志 ---\n${stderr}` : out
        }
      }
    },
  }))

  // A prompt card, re-rendered each request so it never accumulates in history.
  ctx.systemPrompt.section({
    name: 'biopredict',
    order: 8800,
    interpolate: false,
    text: [
      '【BioPredict 药物分析】本项目已装 biopredict 插件。',
      '用户要分析某个药物的性质/机理/副作用，或要一份药物可视化报告时，用 biopredict 工具（先 action=doctor 自检，再 action=run）。',
      '流水线六步：' + STAGES.map(s => `${s.index}.${s.id}`).join(' → ') + '。',
      '汇报规矩：只引用工具输出里出现过的数字；预测值必须说明算法（Crippen/TPSA/ETKDG）；',
      '副作用必须区分说明书列明、不良事件计数（OpenTargets 显著性筛选 / openFDA 原始报告，均非发生率）、机制延伸候选三类；数据源没给的一律说「未获取」，不要用记忆补。',
    ].join('\n'),
  })

  ctx.logger.info('biopredict %s: %d stages, skill ready', VERSION, STAGES.length)
}

/** Most recently modified run directory under artifacts/, if any. */
function guessLatestRun() {
  const artifacts = join(ROOT, 'artifacts')
  if (!existsSync(artifacts)) return undefined
  try {
    const dirs = readdirSync(artifacts)
      .map(d => join(artifacts, d))
      .filter(p => existsSync(join(p, 'run.json')))
      .map(p => ({ p, mtime: statSync(p).mtimeMs }))
      .sort((a, b) => b.mtime - a.mtime)
    return dirs[0]?.p
  } catch {
    return undefined
  }
}
