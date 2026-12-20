# biopredict —— 药物分子分析流水线

用 `biopredict` 工具分析一个药物的分子，回答「它是什么、长什么样、干什么用、怎么起效、可能有什么风险」。

## 什么时候用

用户给出以下任意一种输入，并想了解该药的化学性质、作用机理、靶点、副作用，或要一份可视化报告时：

- 中文药名（阿司匹林、二甲双胍、青蒿素…）
- 英文通用名（aspirin、metformin…）
- SMILES / InChI / 分子式
- PDF 文献或说明书里的结构

## 怎么调用

```
1. biopredict action="doctor"                                  # 先自检环境
2. biopredict action="run" query="阿司匹林" domain="心血管"      # 跑全流程
3. biopredict action="status"                                  # 查看结果摘要
4. biopredict action="step" step="functional" run_dir="..."     # 修完模块后重跑单步
5. biopredict action="stages"                                  # 列出六步 id
```

**验收纪律**：任何模块或渲染改动后，先 `doctor` 确认环境，再跑回归测试 + selfcheck 做契约与反幻觉验收。`--quick` 不联网（12 项契约检查）；带 `--run-dir` 的完整模式会实跑各阶段（联网）：

```powershell
$env:PYTHONPATH="$PWD\python"
$env:TEMP="$PWD\.tmp"; $env:TMP="$PWD\.tmp"
.venv\Scripts\python.exe -m unittest discover -s tests -v   # 回归测试，纯标准库，不联网
.venv\Scripts\python.exe -m biopredict.selfcheck --quick
# 连同产物一起查（推荐每次改渲染层后）：
.venv\Scripts\python.exe -m biopredict.selfcheck --run-dir artifacts\aspirin
```

`domain` 是治疗领域，例如 心血管、抗肿瘤、降糖、抗感染。它有两个实际用途：在分子式或宽泛名称命中多个同分异构体时帮忙裁决；在筛选相似药物时加权。

`only` 可以只跑部分步骤（`input,functional`），用于快速试验而不是完整分析。

**耗时预期**：全流程 3–6 分钟（外部 API 抖动大，labels 与 kg 两步最耗时）。插件层超时 run 15 分钟 / 单步 10 分钟；超时按整体失败报错，宁可失败也不返回半真半假的数据。

## 六段流水线

| 步骤 | id | 做什么 |
|---|---|---|
| 0 | `input` | 药名 / SMILES / InChI / 分子式 / PDF → **唯一**规范分子记录（含 CID、ChEMBL、ChEBI、RxCUI 交叉引用） |
| 1 | `functional` | 官能团识别（SMARTS 库）、环系统、物化性质（实测 vs 预测分标）、类药性五规则、化学本体（ChEBI/ClassyFire/MeSH/ATC）、结构警报（PAINS/Brenk/NIH） |
| 2 | `structure3d` | 三维构象（PubChem 3D 优先，RDKit ETKDG + MMFF 兜底，两者 RMSD 交叉验证）、几何分析（Rg、asphericity、惯性分类）、3Dmol.js 可视化载荷、PDB 落盘 |
| 3 | `labels` | DailyMed 说明书结构化抽取（适应症/机制/警告/禁忌/不良反应/相互作用）、PubChem+ChEMBL 类似药物检索、ATC 分类、两段可追溯的中文摘要 |
| 4 | `kg` | 靶点（ChEMBL mechanism + OpenTargets）、机理链（ARAX/RTX-KG2，不可达则降级为 OpenTargets 证据）、**三类分开**的副作用（说明书 / 不良事件计数 / 机制延伸候选） |
| 5 | `report` | 自包含 HTML 控制台（六步 stepper、3Dmol 交互、副作用三分栏）+ PDF 报告 |

## 汇报规矩（不可违反）

用户要的是可信的药理分析，不是看起来合理的编造。以下每条都必须遵守：

1. **只引用工具输出里真的出现过的数字**。工具没给的，说「未获取」或「数据源未提供」，不要从记忆里补。药物化学最容易出错的地方就是「我记得这个药的 IC50 大概是…」。

2. **预测值必须说明算法**。logP 是 Crippen 还是 ALOGPS、TPSA 是 Ertl 还是别的、构象是 ETKDGv3 + MMFF94s 还是 PubChem 实验构象——这些差别很大，混作一谈就是把预测当实测。

3. **副作用必须区分三类**，绝不能合并成一个列表：
   - 说明书列明（DailyMed SPL 的 adverse_reactions / warnings）
   - FAERS 语义看 `side_effects.from_faers_kind`：`opentargets_filtered` = OpenTargets 基于 FAERS 做过统计学显著性筛选的结果（不是原始全量计数）；`openfda_raw` = openFDA 原始自发性上报计数（**不是发生率**，不能用于比较药物风险）。引用时按 kind 报口径，两种口径都不能当发生率
   - 机制延伸候选（机制记录或知识图谱推出的，未经临床验证）

4. **「本品可治 X」必须有出处**。能追到说明书文本或知识图谱的具体边才能说；追不到就写「文献/图推断：候选」。

5. **空白不是零**。某个性质拿不到时，说「该数据源未提供」，不要说「无此性质」。

6. **引用链接要真实**。报告里的每条证据都带 URL，那些是本次真的请求成功的地址。不要自己拼一个看起来对的链接。

## 产物

每次运行落到 `artifacts/<药名>/`：

```
00_input.json 01_functional.json 02_structure3d.json
03_labels.json 04_kg.json 05_report.json
run.json          # 聚合，所有消费者读这个
report.html       # 主交付物：可视化控制台
report.pdf        # 打印版
structure.pdb     # 三维结构
```

### 产物消费指引（下游读数）

`run.json` 是唯一聚合入口：`run.steps[]` 每项含 `{id, index, title, ok, data, evidence, warnings, errors, duration_ms}`。要拿某一步的数据，先按 `id` 找到 step，再读它的 `data`：

- 靶点/副作用：`steps[4].data.targets`（`is_family=true` 时 `gene` 留空、`components` 并列全部成员基因、`component_affinities` 给出成员靶点活性）、`steps[4].data.side_effects`（三桶 `from_labels / from_faers / from_kg` 互不合并；`from_opentargets_filtered` 与 `from_openfda_raw` 可同时存在，各带免责声明）
- 物化性质：`steps[1].data.physchem`，每个值区分 `measured / predicted / heuristic / unavailable`
- 3D 载荷：`steps[2].data.visual`（3Dmol.js 可直接吃的 atoms/bonds/groups）
- 证据链接：任何 step 的 `evidence[]`，只有本次真的请求成功的 URL 才会出现在里面

单步文件 `0N_<stage>.json` 与 run.json 中对应 step 内容一致，调试单步时读它更快。

读数前先看状态：`ok=false` 的步骤 data 可能不完整；`skipped=true` 表示该步被跳过（数据是旧的或缺）；`warnings[]` 里的条目说明该步哪些数据项缺失及原因——引用前必须核对，别把 warning 步的数据当完整结论。


## 排查

- **`action=doctor` 报缺 Python 环境**：在插件根目录建 venv 并装依赖。
  ```powershell
  python -m venv .venv
  .venv\Scripts\python.exe -m pip install rdkit reportlab requests
  ```
  本机有 uv，更快：`uv pip install --python .venv\Scripts\python.exe rdkit reportlab requests`

- **某一步失败**：`action=status` 看哪步红了，`action=step step="<id>"` 单独重跑看完整错误。单步重跑不会重跑前面的步骤。
- **`run_dir` 不传会自动取最近一次运行目录**：跑过多个药物后，省略 `run_dir` 的 `status`/`step` 可能查的不是你以为的那个药——多药场景显式传 `run_dir`（或 `query`），别依赖「最近」。

- **中文药名解析不到**：本地中文别名表 `python/biopredict/data/zh_drugs.json` 覆盖常用药。表里没有的中文名，让用户给英文名或 SMILES——不要自己猜英文名，猜错就整条链全错。

- **网络受限**：wikidata / wikipedia / drugbank / reactome 在本机不可达，别浪费时间重试。PubChem、ChEMBL、RxNorm、DailyMed、openFDA、OpenTargets、ChEBI、ClassyFire、UniProt、KEGG、PubMed 可用。

- **ARAX/RTX-KG2 已知服务端故障**：任何 CURIE 都返回 HTTP 400 且响应体是 `KeyError: 'infores:rtx-kg2'` 的 traceback（服务端问题，不是查询写错）。代码自动降级为 OpenTargets + ChEMBL 直接证据并在 `arax_diagnosis` 记录原始错误，看到降级属正常，别反复重试。
- **ChEBI 查询已改用 ChEBI backend**：OLS4 的 ancestors 路由已 404，现在用 `es_search` 搜索后以化合物记录里的 `standard_inchi_key` 与输入精确核对，再读 `ontology_relations`。名称搜索排名不能作为身份证据（可能把盐排前面）。
- **PubChem fastsimilarity 阈值语义反直觉**：阈值越高返回的是「与查询分子最像的 top-N」，不是「相似度高于阈值的全集」。正确做法是 99→95→90→85 逐档查询再合并去重（代码已按此实现）。


## 设计原则（改代码时守住的）

- 模块只读写 JSON，互相不导入。
- 一个模块失败不中断流水线，后续模块继续跑，控制台显示哪步坏了。
- 所有外部调用有超时和降级，失败返回 `None` 并记 warning，不抛异常拖垮整步。
- 任何「看起来合理但没被数据源证实」的内容都不许写进输出。
