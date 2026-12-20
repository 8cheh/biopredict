/* BioPredict 控制台主脚本 —— vanilla JS，无框架，无构建。
 *
 * 数据来自 <script id="run-data">（由 m5_report.py 内嵌）。
 * 本文件严格对齐 web/console.css 的类名约定：
 *   - 步骤选中态用 aria-selected="true"（不是 .active）
 *   - 面板切换用 hidden 属性（@media print 会自动全展开）
 *   - 物化值依据用 .tag.measured/.predicted/.heuristic/.unavailable
 *   - 副作用三分栏固定 .se-triple > .se-col.{labels,faers,kg}
 *   - 数据缺失统一 .empty-state > .es-title + .es-sub
 *   - 3D 兜底必须加 .show 类才显示
 */
(function () {
  'use strict'

  var RUN = { steps: [], query: '', domain: '' }
  var rawEl = document.getElementById('run-data')
  if (rawEl) {
    try { RUN = JSON.parse(rawEl.textContent || '{}') } catch (e) { console.error('run-data 解析失败', e) }
  }
  if (!Array.isArray(RUN.steps)) RUN.steps = []

  var GROUP_COLORS = ['#57a8ff', '#38d39f', '#f7c352', '#ff6b6b', '#b58bff', '#4fd6e3',
    '#ff9f5a', '#7ee787', '#ff8ad1', '#8fa3ff', '#d4e157', '#ffd166']
  var VIEW3D = null

  // ---------------------------------------------------------------- helpers
  function esc(s) {
    return String(s == null ? '' : s)
      .replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;')
      .replace(/"/g, '&quot;').replace(/'/g, '&#39;')
  }
  function has(v) {
    if (v === undefined || v === null || v === '') return false
    if (Array.isArray(v)) return v.length > 0
    if (typeof v === 'object') return Object.keys(v).length > 0
    return true
  }
  function num(v, d) {
    if (v === null || v === undefined || v === '') return '—'
    var n = Number(v)
    if (!isFinite(n)) return String(v)
    return d != null ? n.toFixed(d) : String(Math.round(n * 100) / 100)
  }
  function link(url, text) {
    if (!url) return esc(text || '')
    return '<a href="' + esc(url) + '" target="_blank" rel="noopener noreferrer">' + esc(text || url) + '</a>'
  }
  function empty(title, sub) {
    return '<div class="empty-state"><div class="es-title">' + esc(title || '本步未产出数据') + '</div>' +
      (sub ? '<div class="es-sub">' + esc(sub) + '</div>' : '') + '</div>'
  }
  function card(title, body, mods) {
    return '<div class="card ' + (mods || '') + '">' +
      (title ? '<div class="card-title">' + title + '</div>' : '') + body + '</div>'
  }
  function kvRows(pairs) {
    var inner = pairs.filter(function (p) { return p && has(p[1]) || (p && p[2]) }).map(function (p) {
      return '<dt>' + esc(p[0]) + '</dt><dd' + (p[3] ? ' class="mono"' : '') + '>' + p[1] + '</dd>'
    }).join('')
    return inner ? '<dl class="kv">' + inner + '</dl>' : ''
  }
  function srcLine(html) { return html ? '<div class="src-line">' + html + '</div>' : '' }

  function step(id) {
    for (var i = 0; i < RUN.steps.length; i++) if (RUN.steps[i].id === id) return RUN.steps[i]
    return null
  }
  function data(id) {
    var s = step(id)
    return (s && s.ok && s.data) ? s.data : null
  }

  var STATE_TEXT = { ok: '成功', warn: '警告', fail: '失败', skip: '跳过' }
  function stateOf(s) {
    if (!s) return 'skip'
    if (s.skipped) return 'skip'
    if (!s.ok) return 'fail'
    if (s.warnings && s.warnings.length) return 'warn'
    return 'ok'
  }

  // 依据徽章：CSS 用 .tag.measured/.predicted/.heuristic/.unavailable
  var BASIS_TEXT = { measured: '实测', predicted: '预测', heuristic: '启发式', unavailable: '未获取' }
  function basisTag(basis) {
    var b = String(basis || 'unavailable').toLowerCase()
    if (BASIS_TEXT[b] === undefined) b = 'unavailable'
    return '<span class="tag ' + b + '">' + BASIS_TEXT[b] + '</span>'
  }

  // ------------------------------------------------------- M0 输入解析
  function renderInput() {
    var d = data('input')
    if (!d) return empty('本步未产出数据')
    var mol = d.molecule || {}
    var res = d.resolution || {}
    var out = []

    var left = '<div>' +
      '<div class="mol-name">' + esc(mol.name || RUN.query) +
      (res.query_kind ? '<small>' + esc(res.query_kind) + '</small>' : '') + '</div>' +
      (has(mol.formula) ? '<div class="mol-formula">' + esc(mol.formula) + '</div>' : '') +
      kvRows([
        ['分子量', has(mol.mw) ? num(mol.mw, 2) + ' g/mol' : '', true],
        ['查询输入', esc(RUN.query) + (RUN.domain ? '（' + esc(RUN.domain) + '）' : ''), true],
        ['SMILES', '<code>' + esc(mol.isomeric_smiles || mol.smiles || '—') + '</code>', true],
        ['InChI', '<code>' + esc(mol.inchi || '—') + '</code>', true],
        ['InChIKey', '<code>' + esc(mol.inchikey || '—') + '</code>', true],
        ['电荷', has(mol.charge) ? num(mol.charge, 0) : '', true],
        ['立体中心', has(mol.stereocenters) ? num(mol.stereocenters, 0) : '', true],
      ]) + '</div>'

    var right = ''
    if (has(d.svg)) right = '<div class="structure-box">' + d.svg + '<div class="cap">RDKit 2D 结构式</div></div>'
    out.push(card('', '<div class="mol-hero">' + left + (right || '<div></div>') + '</div>', 'flush'))

    // 交叉引用
    var ids = d.identifiers || []
    if (ids.length) {
      var rows = ids.map(function (i) {
        return '<tr><td class="key">' + esc(i.label) + '</td><td class="mono">' +
          (i.url ? link(i.url, i.value) : esc(i.value)) + '</td></tr>'
      }).join('')
      out.push(card('交叉引用', '<div class="table-wrap"><table class="data">' +
        '<thead><tr><th>数据库</th><th>标识符</th></tr></thead><tbody>' + rows + '</tbody></table></div>'))
    }

    // 裁决说明
    var cands = res.candidates || []
    if (has(res.rule) || cands.length) {
      var body = ''
      if (has(res.rule)) body += '<div class="notice info">' + esc(res.rule) + '</div>'
      if (cands.length) {
        body += '<div class="table-wrap" style="margin-top:10px"><table class="data">' +
          '<thead><tr><th>候选</th><th>来源</th><th class="num">得分</th><th>为何</th></tr></thead><tbody>' +
          cands.slice(0, 25).map(function (c) {
            return '<tr><td>' + esc(c.name || c.id || '—') + '</td><td>' + esc(c.source || '—') +
              '</td><td class="num">' + num(c.score) + '</td><td>' + esc(c.why || '') + '</td></tr>'
          }).join('') + '</tbody></table></div>'
      } else {
        body += empty('无歧义', '直接命中唯一分子，无需在候选间裁决')
      }
      out.push(card('为何是这一个分子', body))
    }
    return out.join('')
  }

  // ------------------------------------------------------ M1 官能团/性质
  function renderFunctional() {
    var d = data('functional')
    if (!d) return empty('本步未产出数据')
    var out = []

    var groups = d.functional_groups || []
    if (groups.length) {
      var cards = groups.map(function (g) {
        var meta = []
        if (g.category) meta.push('<span class="tag">' + esc(g.category) + '</span>')
        if (g.polarity) meta.push('<span class="tag">' + esc(g.polarity) + '</span>')
        if (g.count > 1) meta.push('<span class="tag">×' + g.count + '</span>')
        var atoms = (g.atoms || [])
        return '<div class="fg-card">' +
          '<div class="fg-top"><span class="fg-name">' + esc(g.name || '?') + '</span>' +
          (g.count > 1 ? '<span class="fg-count">×' + g.count + '</span>' : '') + '</div>' +
          (g.description ? '<div class="fg-desc">' + esc(g.description) + '</div>' : '') +
          '<div class="fg-meta">' + meta.join('') + '</div>' +
          (g.reactivity ? srcLine(esc(g.reactivity)) : '') +
          (g.smarts ? '<details><summary>SMARTS</summary><div class="smarts mono">' + esc(g.smarts) +
            (atoms.length ? '<br>原子索引 ' + esc(atoms.slice(0, 20).join(', ')) : '') + '</div></details>' : '') +
          '</div>'
      }).join('')
      out.push(card('官能团 <span class="hint">' + groups.length + ' 类，按 SMARTS 匹配</span>',
        '<div class="fg-grid">' + cards + '</div>'))
    } else {
      out.push(card('官能团', empty('未识别到官能团', '可能是 SMARTS 库未覆盖的结构类型')))
    }

    // 物化性质
    var phys = d.physchem || {}
    var rows = ''
    Object.keys(phys).forEach(function (k) {
      if (k.charAt(0) === '_') return
      var v = phys[k]
      if (v === null || v === undefined) return
      if (typeof v === 'object' && !Array.isArray(v)) {
        var show = has(v.value) ? (v.value + (v.unit ? ' ' + v.unit : '')) : '—'
        rows += '<tr><td class="key">' + esc(v.label || k) + '</td><td class="mono">' + esc(show) + '</td>' +
          '<td>' + basisTag(v.basis) + '</td><td>' + esc(v.method || '—') +
          (v.source_url ? ' ' + link(v.source_url, '来源') : '') + '</td></tr>'
      } else if (typeof v !== 'object') {
        rows += '<tr><td class="key">' + esc(k) + '</td><td class="mono">' + esc(num(v, 3)) + '</td>' +
          '<td>' + basisTag('predicted') + '</td><td>RDKit</td></tr>'
      }
    })
    if (rows) {
      out.push(card('物化性质', '<div class="table-wrap"><table class="data">' +
        '<thead><tr><th>性质</th><th>值</th><th>依据</th><th>方法 / 来源</th></tr></thead><tbody>' +
        rows + '</tbody></table></div>' +
        srcLine('依据：<span class="tag measured">实测</span> 数据源实验值 · ' +
          '<span class="tag predicted">预测</span> 算法计算 · ' +
          '<span class="tag heuristic">启发式</span> 按规则推断 · ' +
          '<span class="tag unavailable">未获取</span> 数据源未提供（未做推测）')))
    }

    // 类药性
    var dl = d.druglikeness || {}
    var meters = ''
    ;['lipinski', 'veber', 'egan', 'ghose', 'muegge'].forEach(function (key) {
      var r = dl[key]
      if (!r) return
      var total = r.total || 1
      var fail = r.violations || 0
      var pct = Math.round((total - fail) / total * 100)
      var cls = r.pass ? 'ok' : 'warn'
      meters += '<div class="meter-row">' +
        '<div class="label">' + esc(r.name || key) + '<small>' + total + ' 条判据</small></div>' +
        '<div class="meter ' + cls + '"><i style="width:' + pct + '%"></i></div>' +
        '<div class="verdict ' + (r.pass ? 'pass' : 'fail') + '">' +
        (r.pass ? '通过' : '违反 ' + fail + '/' + total) + '</div></div>'
      if (r.failed && r.failed.length) {
        meters += '<div class="src-line" style="margin:-4px 0 6px 140px">未满足：' + esc(r.failed.join('；')) + '</div>'
      }
    })
    if (has(dl.qed)) {
      meters += '<div class="meter-row"><div class="label">QED<small>类药性综合</small></div>' +
        '<div class="meter ' + (dl.qed > 0.6 ? 'ok' : 'warn') + '"><i style="width:' +
        Math.round(dl.qed * 100) + '%"></i></div>' +
        '<div class="verdict">' + num(dl.qed, 3) + '</div></div>'
    }
    if (meters) out.push(card('类药性规则', '<div class="meter-group">' + meters + '</div>'))

    // 本体
    var onto = d.ontology || {}
    var ontoBody = ''
    if (has(onto.chebi_ids)) {
      ontoBody += kvRows([['ChEBI', esc(Array.isArray(onto.chebi_ids) ? onto.chebi_ids.join(', ') : onto.chebi_ids)],
        ['ChEBI 标签', esc(onto.chebi_label || '')]])
      if (has(onto.chebi_parents)) {
        ontoBody += '<div class="src-line">ChEBI 直接本体父类：' +
          esc(onto.chebi_parents.join('；')) + '</div>'
      }
      if (has(onto.chebi_roles)) {
        var roles = onto.chebi_roles
        ontoBody += '<details style="margin-top:8px"><summary style="cursor:pointer">ChEBI 作用本体注释 (' +
          esc(roles.length) + '；不等同于批准适应症)</summary><div class="chips" style="margin-top:6px">' +
          roles.map(function (r) {
            var label = typeof r === 'string' ? r : (r.label || r.chebi_id || '')
            var title = typeof r === 'string' ? '' : (r.definition || (r.categories || []).join(', '))
            var chip = '<span class="tag"' + (title ? ' title="' + esc(title) + '"' : '') + '>' + esc(label) + '</span>'
            return (typeof r === 'object' && r.url)
              ? '<a href="' + esc(r.url) + '" target="_blank" rel="noopener noreferrer">' + chip + '</a>'
              : chip
          }).join('') + '</div></details>'
      }
    }
    if (onto.classyfire && has(onto.classyfire.superclass)) {
      var cf = onto.classyfire
      var levels = [['kingdom', '界'], ['superclass', '超类'], ['cls', '类'], ['subclass', '亚类'], ['direct_parent', '直接母体']]
      ontoBody += '<div class="atc-tree" style="margin-top:10px">' + levels.filter(function (l) { return has(cf[l[0]]) })
        .map(function (l) {
          return '<div class="atc-row"><div class="code">' + esc(l[1]) + '</div>' +
            '<div class="meaning">' + esc(cf[l[0]]) + '</div></div>'
        }).join('') + '</div>'
      if (has(cf.molecular_framework)) ontoBody += '<div class="src-line">分子骨架：' + esc(cf.molecular_framework) + '</div>'
      if (has(cf.ancestors)) ontoBody += '<details style="margin-top:6px"><summary style="cursor:pointer">ClassyFire 祖先分类 (' +
        esc(cf.ancestors.length) + ')</summary><div class="src-line">' + esc(cf.ancestors.join('；')) + '</div></details>'
    }
    if (onto.classyfire_basis) ontoBody += srcLine(esc(onto.classyfire_basis))
    if (has(onto.mesh_terms)) {
      ontoBody += '<div class="chips" style="margin-top:10px">' + onto.mesh_terms.slice(0, 14).map(function (m) {
        var t = typeof m === 'string' ? m : (m.label || m.id || '')
        return '<span class="tag">' + esc(t) + '</span>'
      }).join('') + '</div>'
    }
    if (has(onto.mesh_tree_numbers)) {
      ontoBody += '<div class="src-line">MeSH 树号：' + esc(onto.mesh_tree_numbers.join('；')) + '</div>'
    }
    ;(onto.mesh_descriptors || []).slice(0, 3).forEach(function (descriptor) {
      var broader = descriptor.broader_descriptors || []
      var actions = descriptor.pharmacological_actions || []
      if (!broader.length && !actions.length) return
      ontoBody += '<details style="margin-top:6px"><summary style="cursor:pointer">' + esc(descriptor.label || descriptor.id) + ' 的 MeSH 关系</summary>'
      if (broader.length) ontoBody += '<div class="src-line">上位 descriptor：' + broader.map(function (x) {
        return link(x.url, x.label || x.id)
      }).join('；') + '</div>'
      if (actions.length) ontoBody += '<div class="src-line">药理作用标引：' + actions.map(function (x) {
        return link(x.url, x.label || x.id)
      }).join('；') + '</div>'
      ontoBody += '</details>'
    })
    if (ontoBody) out.push(card('化学本体分类', ontoBody))

    // 警报
    var alerts = d.alerts
    if (Array.isArray(alerts)) {
      if (alerts.length) {
        var ars = alerts.map(function (a) {
          return '<tr><td class="key">' + esc(a.name || '?') + '</td><td>' +
            '<span class="badge ' + (a.level === 'high' ? 'fail' : 'warn') + '">' + esc(a.level || 'alert') +
            '</span></td><td>' + esc(a.note || '') + '</td></tr>'
        }).join('')
        out.push(card('结构警报', '<div class="table-wrap"><table class="data">' +
          '<thead><tr><th>警报</th><th>级别</th><th>说明</th></tr></thead><tbody>' + ars + '</tbody></table></div>'))
      } else {
        out.push(card('结构警报', empty('未命中警报', 'PAINS / Brenk / NIH 过滤均通过')))
      }
    }
    return out.join('') || empty('本步未产出数据')
  }

  // --------------------------------------------------------- M2 三维结构
  function renderStructure3d() {
    var d = data('structure3d')
    if (!d) return empty('本步未产出数据')
    var vis = d.visual || {}
    var conf = d.conformer || {}
    var geo = d.geometry || {}
    var cv = d.cross_validation || {}
    var out = []

    var pane = '<div class="viewer-pane">' +
      '<div id="viewer3d" class="viewer3d"></div>' +
      '<div id="viewer-fallback" class="viewer-fallback">' +
      '<div class="fb-note">3D 视图需要 3Dmol.js，当前不可用。</div>' +
      '<div class="fb-note">结构数据已随本页保存，可下载 structure.pdb 用本地软件查看。</div>' +
      '</div>' +
      '<div class="view-controls no-print">' +
      '<span class="ctrl-group">' +
      '<button class="ctrl-btn" data-style="ballstick" aria-pressed="true">球棍</button>' +
      '<button class="ctrl-btn" data-style="stick" aria-pressed="false">棍状</button>' +
      '<button class="ctrl-btn" data-style="sphere" aria-pressed="false">空间填充</button></span>' +
      '<span class="ctrl-group"><button class="ctrl-btn" id="toggle-h" aria-pressed="true">显示氢</button></span>' +
      '<span class="ctrl-group"><button class="ctrl-btn" id="toggle-groups" aria-pressed="false">官能团着色</button></span>' +
      '<span class="ctrl-group"><button class="ctrl-btn" id="toggle-spin" aria-pressed="false">自动旋转</button></span>' +
      '</div></div>'

    var side = '<div class="viewer-side">' +
      kvRows([
        ['构象来源', esc(conf.source || '—')],
        ['原子数', esc((conf.total_atom_count || vis.total_atom_count || '—') +
          (has(vis.heavy_atom_count) ? '（重原子 ' + vis.heavy_atom_count + '）' : ''))],
        ['嵌入算法', esc(conf.embed_method || conf.method || '—')],
        ['能量力场', esc(conf.energy_ff || conf.embed_ff || '—')],
        ['构象能量', has(conf.energy_kcal) ? num(conf.energy_kcal, 2) + ' kcal/mol' : '', true],
        ['回转半径', has(geo.radius_of_gyration) ? num(geo.radius_of_gyration, 3) + ' Å' : '', true],
        ['非球度 b/λ₁', has(geo.asphericity) ? num(geo.asphericity, 3) : '', true],
        ['相对形状各向异性 κ²', has(geo.relative_shape_anisotropy)
          ? num(geo.relative_shape_anisotropy, 3) : '', true],
        ['形状', esc(geo.shape || '')],
        ['惯性分类', esc(geo.inertia_class || '')],
        ['构象 RMSD', has(cv.rmsd_angstrom) ? num(cv.rmsd_angstrom, 3) + ' Å' : '', true],
        ['集合级 RMSD', has(cv.ensemble_rmsd_angstrom)
          ? num(cv.ensemble_rmsd_angstrom, 3) + ' Å' : '', true],
      ]) +
      (cv.verdict ? '<div class="notice info" style="margin-top:10px">' + esc(cv.verdict) + '</div>' : '') +
      (cv.delivered_vs_ensemble_note
        ? '<div class="src-line">' + esc(cv.delivered_vs_ensemble_note) + '</div>' : '') +
      srcLine('非球度 b/λ₁ 与相对形状各向异性 κ² 是同一形状的两种标准度量（κ²=(b²+0.75c²)/tr²），' +
        '并列给出以免误读')

    var groups = vis.atoms_per_group || {}
    var gKeys = Object.keys(groups)
    if (gKeys.length) {
      side += '<div class="legend" style="margin-top:12px">' + gKeys.map(function (name, i) {
        return '<div class="legend-item" data-group="' + esc(name) + '" role="button" tabindex="0">' +
          '<span style="display:inline-block;width:10px;height:10px;border-radius:3px;flex:0 0 auto;background:' +
          GROUP_COLORS[i % GROUP_COLORS.length] + '"></span>' +
          '<span class="lg-name">' + esc(name) + '</span>' +
          '<span class="lg-count">' + (groups[name] || []).length + '</span></div>'
      }).join('') + '</div>' + srcLine('点图例单独高亮该类官能团；来源 ' + esc(vis.groups_source || ''))
    }
    if (conf.pdb_path) {
      side += '<div class="dl-row no-print" style="margin-top:12px">' +
        '<a class="dl-btn" href="' + esc(conf.pdb_path) + '" download>下载 structure.pdb</a></div>'
    }
    side += '</div>'

    out.push(card('三维构象', '<div class="viewer-shell">' + pane + side + '</div>', 'flush'))

    if (d.shape_summary && (d.shape_summary.reading || d.shape_summary.heuristic)) {
      var body = ''
      if (d.shape_summary.reading) body += '<div class="notice info">' + esc(d.shape_summary.reading) + '</div>'
      if (d.shape_summary.caveat) body += srcLine(esc(d.shape_summary.caveat))
      out.push(card('形状对结合口袋的意义', body))
    }
    var notes = d.notes || []
    if (notes.length) {
      out.push(card('说明', '<ul class="se-list">' + notes.map(function (n) {
        return '<li><span>' + esc(typeof n === 'string' ? n : JSON.stringify(n)) + '</span></li>'
      }).join('') + '</ul>'))
    }

    setTimeout(function () {
      init3D((data('structure3d') || {}).visual || {}, (data('structure3d') || {}).sdf_text || '')
    }, 0)
    return out.join('') || empty('本步未产出数据')
  }

  function init3D(vis, sdfText) {
    var host = document.getElementById('viewer3d')
    var fallback = document.getElementById('viewer-fallback')
    function showFallback() {
      if (host) host.style.display = 'none'
      if (fallback) fallback.classList.add('show')
    }
    if (!host) return
    if (!window.$3Dmol) { showFallback(); return }
    if (!sdfText && (!vis.atoms || !vis.atoms.length)) { showFallback(); return }

    try {
      var viewer = window.$3Dmol.createViewer(host, { backgroundColor: '#080c12', antialias: true })
      VIEW3D = viewer

      // Prefer the SDF molblock: it carries the bond orders (4 = aromatic) and
      // the connection table, which 3Dmol parses natively. Falling back to XYZ
      // loses every bond, so it is only used when no molblock exists.
      if (sdfText) {
        viewer.addModel(sdfText, 'sdf')
      } else {
        var lines = [String(vis.atoms.length), 'biopredict']
        vis.atoms.forEach(function (a) {
          lines.push(a.e + ' ' + Number(a.x).toFixed(4) + ' ' +
            Number(a.y).toFixed(4) + ' ' + Number(a.z).toFixed(4))
        })
        viewer.addModel(lines.join('\n'), 'xyz')
        // addBond is not exposed on the viewer in 3Dmol v3, so without a
        // molblock the structure renders as bare atoms — say so rather than
        // showing a bondless cloud as if it were the molecule.
        if (fallback) {
          fallback.insertAdjacentHTML('beforeend',
            '<div class="fb-note">当前无 SDF 连接表，仅显示原子位置，不显示化学键。</div>')
        }
      }

      var style = 'ballstick'
      var showH = true
      var groupOn = false

      function apply() {
        viewer.setStyle({}, {})
        if (style === 'sphere') viewer.setStyle({}, { sphere: { scale: 1.0 } })
        else if (style === 'stick') viewer.setStyle({}, { stick: { radius: 0.14 } })
        else viewer.setStyle({}, { stick: { radius: 0.13 }, sphere: { scale: 0.28 } })
        if (!showH) viewer.setStyle({ elem: 'H' }, { sphere: { hidden: true }, stick: { hidden: true } })
        if (groupOn) {
          var groups = vis.atoms_per_group || {}
          Object.keys(groups).forEach(function (name, i) {
            var idx = groups[name] || []
            if (!idx.length) return
            var color = GROUP_COLORS[i % GROUP_COLORS.length]
            var sel = { index: idx }
            viewer.addStyle(sel, {
              stick: { radius: 0.24, color: color },
              sphere: { scale: 0.36, color: color },
            })
          })
        }
        viewer.render()
      }

      apply()
      viewer.zoomTo()
      viewer.render()

      document.querySelectorAll('[data-style]').forEach(function (btn) {
        btn.addEventListener('click', function () {
          document.querySelectorAll('[data-style]').forEach(function (b) { b.setAttribute('aria-pressed', 'false') })
          btn.setAttribute('aria-pressed', 'true')
          style = btn.getAttribute('data-style')
          apply()
        })
      })

      var hBtn = document.getElementById('toggle-h')
      if (hBtn) hBtn.addEventListener('click', function () {
        showH = !showH
        hBtn.textContent = showH ? '显示氢' : '隐藏氢'
        hBtn.setAttribute('aria-pressed', String(showH))
        apply()
      })

      var gBtn = document.getElementById('toggle-groups')
      if (gBtn) gBtn.addEventListener('click', function () {
        groupOn = !groupOn
        gBtn.setAttribute('aria-pressed', String(groupOn))
        apply()
      })

      var sBtn = document.getElementById('toggle-spin')
      if (sBtn) {
        var spinning = false
        sBtn.addEventListener('click', function () {
          spinning = !spinning
          sBtn.setAttribute('aria-pressed', String(spinning))
          viewer.spin(spinning ? 'y' : false)
        })
      }

      document.querySelectorAll('.legend-item').forEach(function (item) {
        var activate = function () {
          var name = item.getAttribute('data-group')
          var idx = (vis.atoms_per_group || {})[name] || []
          if (!idx.length) return
          viewer.setStyle({}, { stick: { radius: 0.10 }, sphere: { radius: 0.14 } })
          viewer.addStyle({ index: idx }, {
            stick: { radius: 0.30, color: '#ffd166' },
            sphere: { scale: 0.48, color: '#ffd166' },
          })
          viewer.render()
        }
        item.addEventListener('click', activate)
        item.addEventListener('keydown', function (e) { if (e.key === 'Enter' || e.key === ' ') activate() })
      })
    } catch (e) {
      console.error('3D 初始化失败', e)
      showFallback()
    }
  }

  // ------------------------------------------------------ M3 说明书/类似药
  var SECTION_TITLES = {
    indications: '适应症', mechanism_of_action: '作用机制',
    dosage_and_administration: '用法用量', warnings: '警告',
    contraindications: '禁忌症', adverse_reactions: '不良反应',
    drug_interactions: '药物相互作用', clinical_pharmacology: '临床药理',
    boxed_warning: '黑框警告', use_in_specific_populations: '特殊人群',
    overdosage: '过量', description: '成分描述',
  }

  function renderLabels() {
    var d = data('labels')
    if (!d) return empty('本步未产出数据')
    var out = []

    // 中文改写优先显示（逐句可追溯），原文引用作为补充
    var zhFn = d.function_summary_zh || null
    var zhMech = d.mechanism_summary_zh || null
    if (has(d.function_summary) || has(d.mechanism_summary) || zhFn || zhMech) {
      var body = ''
      var fnText = (zhFn && zhFn.text) || d.function_summary
      var mechText = (zhMech && zhMech.text) || d.mechanism_summary

      function block(label, text, zh) {
        if (!has(text)) return ''
        // .notice 是 flex 容器，多段内容必须包在一个子元素里，否则会被横向拆成窄列
        var h = '<div class="notice info" style="display:block">' +
          '<b>' + esc(label) + '</b><br>' + esc(text)
        // 逐句溯源：显示覆盖率与原文对照
        if (zh && zh.coverage) {
          var cov = zh.coverage
          h += '<div class="src-line" style="margin-top:6px">逐句改写覆盖 ' +
            esc(cov.sentences_rewritten) + '/' + esc(cov.sentences_total) + ' 句' +
            (cov.sentences_rewritten < cov.sentences_total
              ? '（未覆盖的句子不译，保留原文，不做意译）' : '') + '</div>'
        }
        if (zh && zh.sentences && zh.sentences.length) {
          var rows = zh.sentences.map(function (s) {
            return '<div style="margin-top:6px;padding:6px 8px;border-left:2px solid var(--line);' +
              'font-size:12.4px"><div>' + esc(s.zh || '') + '</div>' +
              '<div class="src-line" style="margin-top:3px">原文：' + esc(s.source_en || '') +
              (s.template ? '　·　模板 ' + esc(s.template) : '') +
              (function () {
                var idxs = Array.isArray(s.source_indices) && s.source_indices.length
                  ? s.source_indices
                  : (typeof s.source_index === 'number' ? [s.source_index] : [])
                return idxs.length
                  ? '　·　原文第 ' + idxs.map(function (i) { return i + 1 }).join('、') + ' 句'
                  : ''
              })() +
              '</div></div>'
          }).join('')
          h += '<details style="margin-top:6px"><summary style="cursor:pointer;font-size:11.8px;' +
            'color:var(--muted)">显示逐句原文对照</summary>' + rows + '</details>'
        }
        return h + '</div>'
      }

      body += block('功能', fnText, zhFn)
      body += block('机制', mechText, zhMech)
      if (body) {
        out.push(card('这个药是干什么的', body + srcLine(
          '以上文字只改写自本次真的抓到的说明书文本，每句可回溯到原文；' +
          '未命中的句子不译，未使用模型记忆补药理')))
      }
    }

    var label = d.label || {}
    var sections = label.sections || {}
    var missing = label.missing_reasons || {}
    var missingIsDocProperty = label.missing_is_document_property === true
    var keys = Object.keys(sections).filter(function (k) { return has(sections[k]) })
    if (keys.length) {
      var secHtml = keys.map(function (key) {
        var text = sections[key]
        var joined = Array.isArray(text) ? text.join('\n\n') : String(text)
        var clipped = joined.length > 2600 ? joined.slice(0, 2600) + '\n…（已截断）' : joined
        var isBoxed = key === 'boxed_warning'
        return '<details class="sect"' + (isBoxed ? ' open' : '') + '>' +
          '<summary>' + esc(SECTION_TITLES[key] || key) +
          (isBoxed ? ' <span class="badge fail">黑框</span>' : '') + '</summary>' +
          '<div class="sect-body">' + esc(clipped) + '</div></details>'
      }).join('')

      // 缺失的节按原因区分：该标签本就没有（中性）vs 抓取失败（告警）
      var missingHtml = ''
      Object.keys(missing).forEach(function (key) {
        var info = missing[key] || {}
        var status = String(info.status || '')
        var title = SECTION_TITLES[key] || key
        if (status === 'not_in_label') {
          missingHtml += '<div class="src-line" style="margin-top:4px">· ' + esc(title) +
            '：<span style="color:var(--muted)">该说明书本身不含此节</span>' +
            (missingIsDocProperty ? '（文档属性，非抓取失败）' : '') + '</div>'
        } else if (status === 'fetch_failed') {
          missingHtml += '<div class="banner-inner" style="margin-top:4px;border-left-color:var(--amber)">' +
            '! ' + esc(title) + '：抓取失败 —— ' + esc(info.note || '') + '</div>'
        } else if (status === 'empty_section') {
          missingHtml += '<div class="src-line" style="margin-top:4px">· ' + esc(title) +
            '：<span style="color:var(--muted)">节存在但无正文</span></div>'
        }
      })

      var head = ''
      if (label.spl_title) {
        head = srcLine(esc(label.spl_title) + (label.spl_date ? ' · ' + esc(label.spl_date) : '') +
          (label.doc_type ? ' · ' + esc(label.doc_type) : '') +
          (label.spl_url ? ' · ' + link(label.spl_url, 'DailyMed 原文') : ''))
      }
      out.push(card('说明书（DailyMed SPL）<span class="hint">' + keys.length + ' 节</span>',
        head + secHtml + missingHtml))
    } else {
      out.push(card('说明书（DailyMed SPL）',
        empty('未获取到说明书文本', 'DailyMed / openFDA 均未返回可解析的 SPL 内容')))
    }

    // 类似药物：按药物状态分级（已上市 / 在研 / 无药物记录）
    // 0.69-0.72 那批多是合成中间体或代谢物，混在「类似药物」里会让人以为是同类已上市药
    var sims = d.similar_drugs || []
    var simMeta = d.similar_drugs_meta || {}
    if (sims.length) {
      var STATUS_CLASS = { approved: 'ok', investigational: 'warn', no_drug_record: 'skip' }
      var STATUS_TEXT = { approved: '已上市', investigational: '在研', no_drug_record: '无药物记录' }
      var counts = simMeta.counts || {}

      var pills = Object.keys(STATUS_TEXT).filter(function (k) {
        return counts[k]
      }).map(function (k) {
        return '<span class="pill ' + STATUS_CLASS[k] + '">' + STATUS_TEXT[k] + ' ' +
          esc(counts[k]) + '</span>'
      }).join('')

      var named = simMeta.named_drugs || []
      var namedHtml = ''
      if (named.length) {
        namedHtml = '<div class="src-line" style="margin-bottom:8px">已核实的同类药物：' +
          named.map(function (x) {
            var url = x.cid ? 'https://pubchem.ncbi.nlm.nih.gov/compound/' + x.cid : ''
            return (url ? link(url, x.name) : esc(x.name)) +
              ' <span class="badge ' + (STATUS_CLASS[x.drug_status] || 'skip') + '">' +
              esc(STATUS_TEXT[x.drug_status] || x.drug_status) + '</span>' +
              ' <span class="mono" style="color:var(--muted)">' + num(x.similarity, 3) + '</span>'
          }).join('　·　') + '</div>'
      }

      // 默认只展开有药物记录的，中间体折叠
      function simRows(list) {
        return list.map(function (s) {
          var sim = Number(s.similarity || 0)
          var tier = sim >= 0.85 ? 'tier-high' : (sim >= 0.7 ? 'tier-mid' : 'tier-low')
          var tierText = sim >= 0.85 ? '高度相似' : (sim >= 0.7 ? '同类' : '共同骨架')
          var url = s.cid ? 'https://pubchem.ncbi.nlm.nih.gov/compound/' + s.cid : ''
          var status = s.drug_status || 'no_drug_record'
          return '<tr><td class="key">' +
            (url ? link(url, s.name || ('CID ' + s.cid)) : esc(s.name || '—')) + '</td>' +
            '<td><span class="badge ' + (STATUS_CLASS[status] || 'skip') + '">' +
            esc(STATUS_TEXT[status] || status) + '</span></td>' +
            '<td><span class="tier-tag ' + tier + '">' + tierText + '</span></td>' +
            '<td><div class="sim-track"><div class="meter"><i style="width:' +
            Math.round(sim * 100) + '%"></i></div><span class="sim-val">' + num(sim, 3) +
            '</span></div></td>' +
            '<td>' + esc(s.note || (s.scaffold_shared ? '共享 Murcko 骨架' : '')) + '</td></tr>'
        }).join('')
      }

      var withDrug = sims.filter(function (s) { return (s.drug_status || '') !== 'no_drug_record' })
      var noDrug = sims.filter(function (s) { return (s.drug_status || '') === 'no_drug_record' })

      var tableHead = '<thead><tr><th>药物</th><th>状态</th><th>档位</th><th>Tanimoto</th><th>关系</th></tr></thead>'
      var body = pills ? '<div class="summary-pills" style="margin-bottom:10px">' + pills + '</div>' : ''
      body += namedHtml

      if (withDrug.length) {
        body += '<div class="table-wrap"><table class="data">' + tableHead +
          '<tbody>' + simRows(withDrug) + '</tbody></table></div>'
      }
      if (noDrug.length) {
        body += '<details style="margin-top:10px"><summary style="cursor:pointer;' +
          'font-size:12px;color:var(--muted)">结构邻居但无药物记录（' + noDrug.length +
          ' 个，多为合成中间体/代谢物/试剂）</summary>' +
          '<div class="table-wrap" style="margin-top:8px"><table class="data">' + tableHead +
          '<tbody>' + simRows(noDrug) + '</tbody></table></div></details>'
      }

      out.push(card('类似药物 <span class="hint">' + sims.length + ' 个结构邻居</span>',
        body +
        srcLine('相似度用 ECFP4 Morgan 指纹计算；药物状态只用可核实记录判定'
          + '（ChEMBL 有分子记录＝药物，max_phase 4 或有 ATC＝已上市），不靠名字猜。'
          + '档位：≥0.85 高度相似 / 0.70–0.85 同类 / 0.55–0.70 共同骨架')))
    }

    // ATC
    var atc = d.atc || []
    if (atc.length) {
      out.push(card('ATC 分类', '<div class="atc-tree">' + atc.map(function (a) {
        return '<div class="atc-row"><div class="code">' + esc(a.code || '—') + '</div>' +
          '<div class="meaning">' + esc(a.meaning || '') + '</div>' +
          (has(a.level) ? '<div class="lvl">L' + esc(a.level) + '</div>' : '') + '</div>'
      }).join('') + '</div>'))
    }
    return out.join('') || empty('本步未产出数据')
  }

  // ------------------------------------------------------- M4 知识图谱
  function renderKg() {
    var d = data('kg')
    if (!d) return empty('本步未产出数据')
    var out = []

    // ARAX/RTX-KG2 降级诊断：服务端故障时明示原因，避免读者误以为查询写错
    function araxDiag() {
      var ad = d.arax_diagnosis
      if (!ad || ad.reachable) return ''
      var attempts = ad.attempts || []
      var detail = attempts.length
        ? esc(String(attempts[0]).slice(0, 200)) : ''
      return '<div class="notice warn" style="margin-top:8px"><b>ARAX/RTX-KG2 未使用</b>：' +
        '查询失败（' + (has(ad.status) ? 'HTTP ' + esc(num(ad.status, 0)) + '，' : '') +
        '是服务端或网络问题，不是查询写错）。机理链已降级为 OpenTargets + ChEMBL 直接机制记录' +
        (attempts.length > 1 ? '；探测 ' + attempts.length + ' 次' : '') + '。' +
        (detail ? '<div class="src-line" style="margin:4px 0 0">' + detail + '…</div>' : '') +
        '</div>'
    }

    var targets = d.targets || []
    if (targets.length) {
      var rows = targets.map(function (t) {
        // 家族靶点：并列全部成员，绝不显示成单一基因
        var geneCell
        if (t.is_family) {
          var members = (t.genes || []).filter(Boolean)
          geneCell = '<b>' + esc(t.protein || '靶点家族') + '</b>' +
            '<div class="src-line" style="margin:2px 0 0">家族' +
            (members.length ? '：' + esc(members.slice(0, 4).join(' + ')) : '') + '</div>'
        } else {
          geneCell = '<b>' + esc(t.gene || t.protein || '—') + '</b>'
        }
        // 活性：样本不足时必须显示警示，不能只给一个单次测量值
        var aff = t.affinity || {}
        var affCell
        if (has(t.affinity_nm)) {
          affCell = '<span class="mono">' + num(t.affinity_nm) + ' nM</span>'
          if (aff.low_sample) {
            affCell += ' <span class="badge warn" title="' +
              esc(aff.sample_note || '样本不足') + '">n=' + esc(num(aff.n, 0)) +
              ' 样本不足</span>'
          } else if (has(aff.n)) {
            affCell += '<div class="src-line" style="margin:2px 0 0">n=' + esc(num(aff.n, 0)) +
              (aff.organisms && aff.organisms.length ? ' · ' + esc(aff.organisms.join('/')) : '') +
              '</div>'
          }
        } else {
          affCell = esc(t.affinity_text || '—')
        }
        if (Array.isArray(t.component_affinities) && t.component_affinities.length) {
          var componentHtml = t.component_affinities.map(function (item) {
            var name = item.gene || item.protein || item.target_chembl_id || '成员靶点'
            var value = item.type + ' ' + num(item.median) + ' ' + item.unit + ' (n=' + num(item.n, 0) + ')'
            return '<div class="src-line" style="margin-top:4px">成员 ' +
              (item.url ? link(item.url, name) : esc(name)) + '：' + esc(value) +
              (item.organism && item.organism.length ? ' · ' + esc(item.organism) : '') +
              (item.low_sample ? ' · 样本少' : '') + '</div>'
          }).join('')
          affCell += componentHtml
        }
        return '<tr><td class="key">' + geneCell + '</td>' +
          '<td>' + esc(t.target_type || '') + '</td>' +
          '<td>' + esc(t.action_type || '') + '</td>' +
          '<td>' + affCell + '</td>' +
          '<td>' + (t.url ? link(t.url, t.source || '来源') : esc(t.source || '')) + '</td></tr>'
      }).join('')

      // 收集样本不足与家族说明，统一放在表下
      var notesUnder = []
      var families = targets.filter(function (t) { return t.is_family })
      if (families.length) {
        notesUnder.push('本药作用于蛋白家族/复合体：' + families.map(function (t) {
          return (t.protein || '') + '（' + ((t.genes || []).slice(0, 4).join(' + ') || '?') + '）'
        }).join('、') + '。家族靶点的机制断言针对整个家族，不是对单一成员的断言。')
      }
      targets.forEach(function (t) {
        if (t.affinity && t.affinity.sample_note && notesUnder.indexOf(t.affinity.sample_note) < 0) {
          notesUnder.push(t.affinity.sample_note)
        }
      })
      var potencyNote = ''
      for (var ti = 0; ti < targets.length; ti++) {
        if (targets[ti].affinity_note) { potencyNote = targets[ti].affinity_note; break }
      }
      out.push(card('靶点 <span class="hint">' + targets.length + ' 个</span>',
        '<div class="table-wrap"><table class="data">' +
        '<thead><tr><th>靶点</th><th>类型</th><th>作用</th><th>活性</th><th>来源</th></tr></thead><tbody>' +
        rows + '</tbody></table></div>' +
        notesUnder.map(function (n) { return srcLine(esc(n)) }).join('') +
        (potencyNote ? srcLine(esc(potencyNote)) : '') +
        srcLine('活性值按靶点分组，只汇总本靶点、同标准类型与同单位的记录；' +
          '不同实验条件差异很大，不能直接当作临床效力或强度排序依据')))
    } else if (d.targets_note) {
      out.push(card('靶点', empty('未获取到靶点', d.targets_note)))
    }

    // ---- families_note：家族说明的预留渲染位。数据层当前不产出该字段
    // （家族说明走 step 警告与靶点表下注记），字段存在且非空时才渲染，容错不依赖。
    if (d.families_note) {
      out.push(card('靶点家族判定', '<div class="notice">' + esc(d.families_note) + '</div>'))
    }

    // ---- OpenTargets 关联适应症（相关证据，非监管批准适应症）
    var ot = d.opentargets || {}
    if (ot.indications && ot.indications.length) {
      var inds = ot.indications.slice(0, 10)
      var indRows = inds.map(function (x) {
        return '<tr><td class="key">' + esc(x.name || '?') + '</td>' +
          '<td>' + esc(x.max_phase || '—') + '</td>' +
          '<td class="mono">' + esc(x.efo_id || '—') + '</td></tr>'
      }).join('')
      out.push(card('关联适应症（证据） <span class="hint">' + ot.indications.length + ' 条</span>',
        '<div class="disclaimer"><span class="warn-icon">⚠</span><div>OpenTargets 关联证据' +
        '（文献/临床试验/trials 共现），<b>不是监管批准的适应症</b>；max_phase 表示支持该关联' +
        '的最高临床阶段，APPROVAL 只代表有获批记录，不等于本药获批该适应症。</div></div>' +
        '<div class="table-wrap"><table class="data">' +
        '<thead><tr><th>适应症（关联）</th><th>最高阶段</th><th>EFO</th></tr></thead><tbody>' +
        indRows + '</tbody></table></div>' +
        (ot.indications.length > inds.length
          ? srcLine('共 ' + ot.indications.length + ' 条，显示前 ' + inds.length + ' 条')
          : '') +
        srcLine('来源：OpenTargets disease associations（关联证据 ≠ 批准适应症）')))
    }

    // ---- UniProt 通路注释
    var pths = d.pathways || []
    if (pths.length) {
      var pwRows = pths.map(function (x) {
        return '<div class="kg-item"><span class="term">' +
          (x.url ? link(x.url, x.name || x.id) : esc(x.name || x.id)) + '</span>' +
          (x.source ? '<span class="src">' + esc(x.source) + '</span>' : '') +
          (x.id ? '<span class="src mono">' + esc(x.id) + '</span>' : '') + '</div>'
      }).join('')
      out.push(card('相关通路 <span class="hint">' + pths.length + ' 条</span>',
        pwRows + srcLine('来源：UniProt PATHWAY 注释（靶点蛋白参与的代谢/信号通路，非药物直接作用通路证明）')))
    }

    var chain = d.mechanism_chain || []
    if (chain.length) {
      // Group by `from` so one drug pointing at several targets renders as
      // "Drug → inhibits → A, B" instead of "Drug → Drug → B" — the naive
      // one-node-per-edge loop drops every target but the last.
      var groups = []
      chain.forEach(function (e) {
        var key = String(e.from || '')
        var group = null
        for (var i = 0; i < groups.length; i++) {
          if (groups[i].from === key && groups[i].relation === String(e.relation || '')) { group = groups[i]; break }
        }
        if (!group) {
          group = { from: key, relation: String(e.relation || ''), tos: [] }
          groups.push(group)
        }
        group.tos.push(e)
      })

      if (groups.length === 1) {
        var g = groups[0]
        var html = '<div class="chain">' +
          '<div class="chain-node"><div class="n-name">' + esc(g.from) + '</div></div>' +
          '<div class="chain-edge"><span class="e-label">' + esc(g.relation) + '</span>' +
          (g.tos[0].provenance_detail ? '<span class="e-conf">' + esc(g.tos[0].provenance_detail) + '</span>' : '') +
          '</div>' +
          '<div class="chain-col">' + g.tos.map(function (e) {
            return '<div class="chain-node">' +
              '<div class="n-name">' + esc(e.to) + '</div>' +
              '<div class="n-src">' + (e.url ? link(e.url, e.source || '来源') : esc(e.source || '')) + '</div>' +
              '</div>'
          }).join('') + '</div></div>'
        if (d.kg_source) html += srcLine('图谱来源：' + esc(d.kg_source))
        html += araxDiag()
        out.push(card('作用机理链', html))
      } else {
        var rows = groups.map(function (g) {
          return '<div class="chain" style="padding-bottom:10px">' +
            '<div class="chain-node"><div class="n-name">' + esc(g.from) + '</div></div>' +
            '<div class="chain-edge"><span class="e-label">' + esc(g.relation) + '</span></div>' +
            '<div class="chain-col">' + g.tos.map(function (e) {
              return '<div class="chain-node"><div class="n-name">' + esc(e.to) + '</div>' +
                '<div class="n-src">' + (e.url ? link(e.url, e.source || '来源') : esc(e.source || '')) +
                '</div></div>'
            }).join('') + '</div></div>'
        }).join('')
        out.push(card('作用机理链 <span class="hint">' + chain.length + ' 条边</span>',
          rows + (d.kg_source ? srcLine('图谱来源：' + esc(d.kg_source)) : '') + araxDiag()))
      }
    } else {
      out.push(card('作用机理链', empty('未取得可追溯的机理链',
        d.mechanism_note || '知识图谱查询无结果；未构造未经证实的通路')))
    }

    // ---- 副作用三分栏（核心）
    var se = d.side_effects || {}
    var filteredEvents = se.from_opentargets_filtered || []
    var rawEvents = se.from_openfda_raw || []
    // Older artifacts retain only the preferred source in from_faers.
    if (!filteredEvents.length && !rawEvents.length) {
      if (se.from_faers_kind === 'opentargets_filtered') filteredEvents = se.from_faers || []
      else rawEvents = se.from_faers || []
    }

    function col(kind, kicker, title, caption, inner) {
      return '<div class="se-col ' + kind + '">' +
        '<div class="se-head"><div class="se-kicker">' + esc(kicker) + '</div>' +
        '<div class="se-title">' + esc(title) + '</div>' +
        '<div class="se-caption">' + esc(caption) + '</div></div>' +
        '<div class="se-body">' + inner + '</div></div>'
    }

    var labList = se.from_labels || []
    var labInner = labList.length
      ? '<ul class="se-list">' + labList.map(function (x) {
        var term = typeof x === 'string' ? x : (x.term || x.name || '')
        var freq = (typeof x === 'object' && x.freq) ? x.freq : ''
        var url = (typeof x === 'object' && x.url) ? x.url : ''
        return '<li><span class="term">' + (url ? link(url, term) : esc(term)) + '</span>' +
          (freq ? '<span class="freq">' + esc(freq) + '</span>' : '') + '</li>'
      }).join('') + '</ul>'
      : empty('说明书未列出', '监管文本中没有可抽取的不良反应条目')

    function eventPanel(items, heading, disclaimer, criticalValue) {
      if (!items || !items.length) return ''
      var maxCount = 0
      items.forEach(function (x) { var n = Number(x.count) || 0; if (n > maxCount) maxCount = n })
      return '<section class="se-event-source"><b>' + esc(heading) + '</b>' +
        '<div class="disclaimer"><span class="warn-icon">⚠</span><div>' + esc(disclaimer) + '</div></div>' +
        '<div class="bars">' + items.slice(0, 15).map(function (x) {
          var pct = maxCount ? Math.round((Number(x.count) || 0) / maxCount * 100) : 0
          var label = x.url ? link(x.url, x.term) : esc(x.term)
          return '<div class="bar-row"><div class="bar-label" title="' + esc(x.term) + '">' +
            label + '</div><div class="bar-track"><div class="bar-fill" style="width:' + pct +
            '%"></div></div><div class="bar-val">' + num(x.count, 0) + '</div></div>'
        }).join('') + '</div>' +
        (criticalValue != null
          ? srcLine('OpenTargets criticalValue = ' + esc(num(criticalValue, 1)) + '；筛选信号阈值') : '') +
        '</section>'
    }

    var filteredCritical = se.faers_critical_value
    if (filteredCritical == null) {
      (filteredEvents || []).some(function (x) {
        if (x.critical_value != null) { filteredCritical = x.critical_value; return true }
        return false
      })
    }
    var faersInner = eventPanel(filteredEvents, 'OpenTargets 显著性筛选结果',
      se.from_opentargets_disclaimer || '基于 FAERS 的统计筛选信号；报告数不是发生率。', filteredCritical) +
      eventPanel(rawEvents, 'openFDA FAERS 原始报告计数',
        se.from_openfda_disclaimer || '原始自发报告条数，不是发生率，受报告偏倚影响。', null)
    if (!faersInner) faersInner = empty('无不良事件计数', 'openFDA 与 OpenTargets 均未返回该药的不良事件数据')

    var faersTitle = '不良事件数据'
    var faersCaption = filteredEvents.length && rawEvents.length
      ? '同时展示筛选信号与原始报告；两组量纲口径不同，不可互相比较'
      : (filteredEvents.length ? 'OpenTargets 基于 FAERS 的统计筛选信号（非原始全量计数）'
        : 'openFDA 不良事件系统的原始报告数（不是发生率）')

    var kgList = se.from_kg || []
    var kgInner = kgList.length
      ? kgList.map(function (x) {
        var term = typeof x === 'string' ? x : (x.term || x.name || '')
        var rel = (typeof x === 'object' && x.relation) ? x.relation : ''
        var url = (typeof x === 'object' && x.url) ? x.url : ''
        var src = (typeof x === 'object' && x.source) ? x.source : ''
        var note = (typeof x === 'object' && x.note) ? x.note : ''
        return '<div class="kg-item"><span class="term">' + (url ? link(url, term) : esc(term)) + '</span>' +
          (rel ? '<span class="rel">' + esc(rel) + '</span>' : '') +
          (src ? '<span class="src">' + esc(src) + '</span>' : '') +
          (note ? '<div class="src">' + esc(note) + '</div>' : '') + '</div>'
      }).join('')
      : empty('无机制延伸候选', '知识图谱与机制记录均未推出额外的副作用候选')

    out.push(card('可能的副作用 <span class="hint">三类，互不合并</span>',
      '<div class="se-triple">' +
      col('labels', 'LABEL', '说明书列明', '监管文本中的不良反应与警告（DailyMed）', labInner) +
      col('faers', 'ADVERSE EVENTS', faersTitle, faersCaption, faersInner) +
      col('kg', 'MECHANISM', '机制延伸候选', '由药理机制外推的可能后果，未经临床验证（非独立图推理）', kgInner) +
      '</div>' +
      srcLine('三类来源不合并：说明书=监管文本；不良事件=数据库计数（报告计数≠发生率）；' +
        '机制延伸=由已记录的机制外推，属于推理而非观测，未经临床验证')))

    // 禁忌/相互作用
    var misc = ''
    ;[['contraindications', '禁忌'], ['interactions', '相互作用']].forEach(function (pair) {
      var v = d[pair[0]]
      if (!has(v)) return
      var text = typeof v === 'string' ? v : (v.text || (Array.isArray(v) ? v.join('\n') : ''))
      if (!has(text)) return
      misc += '<div class="notice warn" style="margin-bottom:8px"><b>' + pair[1] + '</b><br>' +
        esc(String(text).slice(0, 1200)) + '</div>'
    })
    if (misc) out.push(card('禁忌与相互作用', misc))

    // 置信度
    var cs = d.confidence_summary
    if (has(cs)) {
      var LBL = { targets_conf: '靶点', mechanism_conf: '机理', side_effect_conf: '副作用' }
      var rows2 = Object.keys(LBL).filter(function (k) { return has(cs[k]) }).map(function (k) {
        var v = String(cs[k])
        var cls = v === 'high' ? 'ok' : (v === 'low' ? 'fail' : 'warn')
        var vmap = { high: '高', med: '中', medium: '中', low: '低' }
        return '<div class="meter-row" style="grid-template-columns:100px 1fr"><div class="label">' +
          LBL[k] + '</div><div><span class="badge ' + cls + '">' + esc(vmap[v] || v) + '</span>' +
          (cs[k + '_basis'] ? ' <span class="src-line" style="display:inline">' + esc(cs[k + '_basis']) + '</span>' : '') +
          '</div></div>'
      }).join('')
      out.push(card('证据置信度', '<div class="meter-group">' + rows2 + '</div>' +
        (cs.basis ? srcLine(esc(cs.basis)) : '')))
    }
    return out.join('') || empty('本步未产出数据')
  }

  // ------------------------------------------------------------ M5 报告
  function renderReport() {
    var d = data('report') || {}
    var pills = ['report.html', 'report.pdf', 'run.json', 'structure.pdb'].map(function (f) {
      return '<a class="pill info" href="' + esc(f) + '" download>' + esc(f) + '</a>'
    }).join('')
    var body = '<div class="summary-pills">' + pills + '</div>'
    if (d.sections && d.sections.length) {
      body += srcLine('章节：' + d.sections.map(function (s) { return esc(s.title || s) }).join(' · '))
    }
    body += srcLine('本控制台可直接离线打开；3D 视图优先使用内嵌的 3Dmol 库，' +
      '没有时从 CDN 加载，其余内容全部内嵌。' +
      '打印或导出 PDF 时，浏览器会先自动把六个步骤全部展开再出纸（打印专用视图），' +
      '不必逐页切换。')
    return card('导出与产物', body)
  }

  // ------------------------------------------------------------- 全局聚合
  var RENDERERS = {
    input: renderInput, functional: renderFunctional, structure3d: renderStructure3d,
    labels: renderLabels, kg: renderKg, report: renderReport,
  }

  // 证据汇总：交互视图的「全部数据来源」和打印版附录共用同一份数据
  function collectEvidenceRows() {
    var seen = {}, rows = []
    RUN.steps.forEach(function (s) {
      ;(s.evidence || []).forEach(function (e) {
        var key = (e.source || '') + '|' + (e.url || '') + '|' + (e.note || '')
        if (seen[key]) return
        seen[key] = 1
        rows.push({ step: s.id, source: e.source, url: e.url, note: e.note, retrieved: e.retrieved })
      })
    })
    return rows
  }

  function renderSources() {
    var host = document.getElementById('sources')
    if (!host) return
    var rows = collectEvidenceRows()
    if (!rows.length) {
      host.innerHTML = empty('本次运行没有记录外部证据', '所有数值均为本地计算')
      return
    }
    host.innerHTML = '<div class="table-wrap"><table class="data sources-table">' +
      '<thead><tr><th>步骤</th><th>来源</th><th>说明</th><th>链接</th><th>抓取时间</th></tr></thead><tbody>' +
      rows.map(function (r) {
        return '<tr><td class="mono">' + esc(r.step) + '</td><td>' + esc(r.source || '') +
          '</td><td>' + esc(r.note || '') + '</td><td class="url">' +
          (r.url ? link(r.url, r.url) : '<span class="tag local">本地计算</span>') +
          '</td><td class="mono">' + esc((r.retrieved || '').replace('T', ' ').slice(0, 19)) +
          '</td></tr>'
      }).join('') + '</tbody></table></div>'
  }

  function paintTopbar() {
    var molecule = {}
    var s = step('input')
    if (s && s.ok) molecule = (s.data || {}).molecule || {}
    var nameEl = document.getElementById('top-mol-name')
    if (nameEl) nameEl.textContent = molecule.name || RUN.query || ''
    var meta = document.getElementById('query-strip')
    if (meta) {
      var bits = []
      if (RUN.query) bits.push('输入 ' + RUN.query)
      if (RUN.domain) bits.push('领域 ' + RUN.domain)
      if (has(molecule.formula)) bits.push(molecule.formula)
      if (has(molecule.mw)) bits.push('MW ' + num(molecule.mw, 2))
      if (RUN.created_at) bits.push(RUN.created_at.replace('T', ' ').slice(0, 19))
      meta.innerHTML = bits.map(function (b) { return '<span class="query-chip">' + esc(b) + '</span>' }).join('')
    }
  }

  function buildStepper() {
    var host = document.getElementById('stepper')
    if (!host) return
    host.innerHTML = RUN.steps.map(function (s) {
      var st = stateOf(s)
      return '<button class="step-btn" role="tab" aria-selected="false" data-step="' + esc(s.id) + '">' +
        '<span class="step-num">' + s.index + '</span>' +
        '<span class="step-main"><span class="step-title">' + esc(s.title) + '</span>' +
        '<span class="step-sub"><span class="badge ' + st + '">' + STATE_TEXT[st] + '</span>' +
        '<span>' + (s.duration_ms || 0) + ' ms</span>' +
        '<span>证据 ' + ((s.evidence || []).length) + '</span></span></span></button>'
    }).join('') +
      '<button class="step-btn" role="tab" aria-selected="false" data-step="sources">' +
      '<span class="step-num">∑</span><span class="step-main">' +
      '<span class="step-title">全部数据来源</span>' +
      '<span class="step-sub"><span>证据汇总与链接</span></span></span></button>'

    host.querySelectorAll('[data-step]').forEach(function (btn) {
      btn.addEventListener('click', function () { selectStep(btn.getAttribute('data-step')) })
    })
  }

  function selectStep(id) {
    var btns = document.querySelectorAll('#stepper .step-btn')
    for (var i = 0; i < btns.length; i++) {
      btns[i].setAttribute('aria-selected', String(btns[i].getAttribute('data-step') === id))
    }
    var host = document.getElementById('panel-host')
    if (!host) return

    if (id === 'sources') {
      host.innerHTML = '<section class="panel">' +
        '<div class="panel-head"><h2>全部数据来源</h2>' +
        '<div class="meta">本次运行真的请求成功的链接，本地计算单独标注</div></div>' +
        '<div id="sources"></div></section>'
      renderSources()
      window.scrollTo({ top: 0, behavior: 'smooth' })
      return
    }

    var s = step(id)
    if (!s) { host.innerHTML = '<section class="panel">' + empty('没有这个步骤') + '</section>'; return }

    var st = stateOf(s)
    var head = '<div class="panel-head"><h2><span class="idx">' + s.index + '.</span> ' +
      esc(s.title) + '</h2><div class="meta"><span class="badge ' + st + '">' + STATE_TEXT[st] +
      '</span><span>耗时 ' + (s.duration_ms || 0) + ' ms</span>' +
      '<span>证据 ' + ((s.evidence || []).length) + ' 条</span>' +
      (s.started_at ? '<span>' + esc(s.started_at.replace('T', ' ').slice(0, 19)) + '</span>' : '') +
      '</div></div>'

    var body
    if (s.skipped) {
      body = empty('本步已跳过', (s.warnings && s.warnings[0]) || '上游未产出所需数据')
    } else if (!s.ok && !(s.data && Object.keys(s.data).length)) {
      body = empty('本步执行失败', (s.errors && s.errors[0]) || '模块返回错误')
    } else {
      try {
        body = RENDERERS[id] ? RENDERERS[id]() : empty('没有为这一步准备渲染器')
      } catch (e) {
        console.error('渲染 ' + id + ' 失败', e)
        body = empty('渲染出错', String(e && e.message ? e.message : e))
      }
    }

    var warnHtml = ''
    ;(s.errors || []).forEach(function (e) {
      warnHtml += '<div class="banner-inner" style="border-left-color:var(--red);margin-top:6px">✘ ' + esc(e) + '</div>'
    })
    ;(s.warnings || []).forEach(function (w) {
      warnHtml += '<div class="banner-inner" style="border-left-color:var(--amber);margin-top:6px">! ' + esc(w) + '</div>'
    })
    if (warnHtml) {
      body += '<div class="card"><div class="card-title">警告与错误 <span class="hint">' +
        ((s.warnings || []).length + (s.errors || []).length) + ' 条</span></div>' + warnHtml + '</div>'
    }

    host.innerHTML = '<section class="panel">' + head + body + '</section>'
    window.scrollTo({ top: 0, behavior: 'smooth' })
  }

  function bindKeys() {
    document.addEventListener('keydown', function (e) {
      if (e.target && /INPUT|TEXTAREA|SELECT/.test(e.target.tagName)) return
      var order = RUN.steps.map(function (s) { return s.id }).concat(['sources'])
      var cur = document.querySelector('#stepper .step-btn[aria-selected="true"]')
      var idx = cur ? order.indexOf(cur.getAttribute('data-step')) : -1
      if (e.key === 'ArrowDown' || e.key === 'ArrowRight') {
        e.preventDefault(); selectStep(order[Math.min(idx + 1, order.length - 1)])
      } else if (e.key === 'ArrowUp' || e.key === 'ArrowLeft') {
        e.preventDefault(); selectStep(order[Math.max(idx - 1, 0)])
      }
    })
  }

  // 打印支持：console 只把一个 panel 放进 DOM，所以 @media print 的
  // 「展开所有 panel」规则针对的结构根本不存在。beforeprint 时把六步全部
  // 渲染进一个打印专用容器，afterprint 后移除，避免影响交互视图。
  var PRINT_HOST_ID = 'print-all'

  function buildPrintView() {
    var host = document.getElementById('panel-host')
    if (!host || document.getElementById(PRINT_HOST_ID)) return
    var wrap = document.createElement('div')
    wrap.id = PRINT_HOST_ID

    RUN.steps.forEach(function (s) {
      var section = document.createElement('section')
      section.className = 'panel print-panel'
      var st = stateOf(s)
      var head = '<div class="panel-head"><h2><span class="idx">' + s.index + '.</span> ' +
        esc(s.title) + '</h2><div class="meta"><span class="badge ' + st + '">' +
        STATE_TEXT[st] + '</span><span>耗时 ' + (s.duration_ms || 0) + ' ms</span>' +
        '<span>证据 ' + ((s.evidence || []).length) + ' 条</span></div></div>'
      var body
      if (s.skipped) {
        body = empty('本步已跳过', (s.warnings && s.warnings[0]) || '上游未产出所需数据')
      } else if (!s.ok && !(s.data && Object.keys(s.data).length)) {
        body = empty('本步执行失败', (s.errors && s.errors[0]) || '模块返回错误')
      } else {
        try {
          body = RENDERERS[s.id] ? RENDERERS[s.id]() : empty('无渲染器')
        } catch (e) {
          body = empty('渲染出错', String(e && e.message ? e.message : e))
        }
      }
      var warnHtml = ''
      ;(s.errors || []).forEach(function (e) {
        warnHtml += '<div class="banner-inner">✘ ' + esc(e) + '</div>'
      })
      ;(s.warnings || []).forEach(function (w) {
        warnHtml += '<div class="banner-inner">! ' + esc(w) + '</div>'
      })
      if (warnHtml) {
        body += '<div class="card"><div class="card-title">警告与错误</div>' + warnHtml + '</div>'
      }
      section.innerHTML = head + body
      wrap.appendChild(section)
    })

    // 全部数据来源也进打印版：直接复用 renderSources 的逻辑拼一段表格
    try {
      var rows = collectEvidenceRows()
      if (rows.length) {
        var evSection = document.createElement('section')
        evSection.className = 'panel print-panel'
        evSection.innerHTML = '<div class="panel-head"><h2>全部数据来源</h2>' +
          '<div class="meta">本次运行真的请求成功的链接（' + rows.length + ' 条）</div></div>' +
          '<div class="table-wrap"><table class="data sources-table">' +
          '<thead><tr><th>步骤</th><th>来源</th><th>说明</th><th>链接</th></tr></thead><tbody>' +
          rows.map(function (r) {
            return '<tr><td class="mono">' + esc(r.step) + '</td><td>' + esc(r.source || '') +
              '</td><td>' + esc(r.note || '') + '</td><td class="url">' +
              (r.url ? esc(r.url) : '本地计算') + '</td></tr>'
          }).join('') + '</tbody></table></div>'
        wrap.appendChild(evSection)
      }
    } catch (e) {
      // 打印版缺一个附录不影响主体，但不能因此丢掉六个步骤
      console.warn('打印版数据来源附录生成失败', e)
    }

    host.appendChild(wrap)
    // 3D 视图在打印前确保已初始化
    try {
      var vis = (data('structure3d') || {}).visual || {}
      var sdf = (data('structure3d') || {}).sdf_text || ''
      if (vis.atoms && vis.atoms.length) {
        var probe = wrap.querySelector('.viewer3d')
        if (probe) { probe.id = 'viewer3d-print' }
      }
    } catch (e) { /* 打印时 3D 不可交互，用 2D 图即可 */ }
  }

  function removePrintView() {
    var wrap = document.getElementById(PRINT_HOST_ID)
    if (wrap) wrap.remove()
    var host = document.getElementById('panel-host')
    if (host) {
      // 回到交互视图：重新选当前步骤
      var cur = document.querySelector('#stepper .step-btn[aria-selected="true"]')
      selectStep(cur ? cur.getAttribute('data-step') : RUN.steps[0].id)
    }
  }

  function bindPrint() {
    window.addEventListener('beforeprint', buildPrintView)
    window.addEventListener('afterprint', removePrintView)
    if (window.matchMedia) {
      var mq = window.matchMedia('print')
      var handler = function (m) { if (m.matches) buildPrintView(); else removePrintView() }
      if (mq.addEventListener) mq.addEventListener('change', handler)
      else if (mq.addListener) mq.addListener(handler)
    }
  }

  function boot() {
    if (!RUN.steps.length) {
      var host = document.getElementById('panel-host')
      if (host) host.innerHTML = '<section class="panel">' +
        empty('run.json 里没有任何步骤记录', '分析可能在第一步之前就失败了') + '</section>'
      return
    }
    paintTopbar()
    buildStepper()
    bindKeys()
    bindPrint()
    // 默认打开第一个真正失败的步骤，方便排查；全成功就打开第一步
    var firstProblem = null
    for (var i = 0; i < RUN.steps.length; i++) {
      if (!RUN.steps[i].ok && !RUN.steps[i].skipped) { firstProblem = RUN.steps[i]; break }
    }
    selectStep((firstProblem || RUN.steps[0]).id)
  }

  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', boot)
  else boot()
})()
