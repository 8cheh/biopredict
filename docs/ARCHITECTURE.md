# BioPredict 架构

药物分子 → 六个模块流水线 → HTML 控制台 + PDF 报告，封装为 DSH 插件 `/biopredict`。

## 设计约束（不可协商）

1. **模块只读写 JSON**。每个模块接收上游的 `dict`，返回 `StepResult`。没有模块导入另一个模块。
2. **唯一规范分子**。M0 必须把「药名 / SMILES / InChI / 分子式 / PDF 结构图」解析成**恰好一个**分子记录（`molecule.py` 里的形状）。用户要求唯一性，M0 遇到歧义必须按规则裁决并记进 `resolution`，不能返回多个候选让下游猜。
3. **没有证据就不写数字**。公开 API 拿不到的性质留空 + `warnings`，绝不用记忆补。每个事实带 `Evidence(source, url)`。
4. **单位统一**：质量 g/mol，长度 Å，能量 kcal/mol，温度 K（展示时另给 °C）。
5. **失败不中断**。模块抛异常被 `StepClock` 捕获，`ok=False`，后续模块继续跑。

## 目录

```
python/biopredict/
  __init__.py      版本
  contract.py      StepResult / Evidence / Run / StepClock / STEPS 注册表
  net.py           HTTP 封装（超时、重试、失败返回 None）
  molecule.py      规范分子记录 + slug + identifiers
  descriptors.py   RDKit 共用助手（供 M0/M1/M2 使用，由 lead 维护）
  m0_input.py      输入解析
  m1_functional.py 官能团 + 化学本体 + 物化性质
  m2_structure3d.py 3D 构象 + 可视化载荷
  m3_labels.py     说明书 / 类似药物检索 → 功能与机制
  m4_kg.py         知识图谱 → 靶点、机理、副作用
  m5_report.py     HTML 控制台 + PDF
  pipeline.py      编排器
  cli.py           命令行入口
web/               控制台静态资源
plugin/            DSH 插件外壳
artifacts/<slug>/  每次运行的产物
```

## 模块契约

### `StepResult`（`contract.py`）

```python
StepResult(id, index, title, ok, data, evidence, warnings, errors, started_at, duration_ms, skipped)
```

模块函数签名统一：

```python
def run(record: dict, ctx: dict) -> StepResult
```

`ctx` 携带 `{"run_dir": Path, "step": StepResult, "options": dict}`，模块把自己的产物写进 `ctx["run_dir"]`（大文件如 PDB），小数据放 `result.data`。

### 各模块 data 形状

**M0 input** → `data["molecule"]` = 规范分子记录（`molecule.py` 字段），外加
`data["resolution"] = {"query_kind": "name|smiles|inchi|formula|pdf",
"candidates": [...], "chosen": ..., "rule": "为什么选它"}`。

**M1 functional** → `data` 含
`functional_groups: [{name, smarts, count, category, polarity, reactivity, description, atoms:[idx...]}]`、
`ring_systems: [{type, count, aromatic, rings:[idx...]}]`、
`physchem: {mw, exact_mass, logp, logp_method, tpsa, hbd, hba, rotatable_bonds, rings,
heavy_atoms, fraction_csp3, molar_refractivity, charge, pka_acid, pka_base, solubility,
bbb_likely, ...}`（每个值区分 `measured` / `predicted` / `unavailable`）、
`druglikeness: {lipinski:{pass, violations, rules},
veber:{...}, egan:{...}, ghose:{...}, muegge:{...}, qed}`、
`ontology: {chebi_ids, chebi_parents, chebi_parent_terms, chebi_roles,
classyfire:{kingdom, superclass, cls, subclass, direct_parent, molecular_framework, ancestors},
mesh_terms, mesh_tree_numbers, mesh_descriptors, atc, source_urls}` — ChEBI 先用 InChIKey 搜索并与化合物记录结构键核对；ClassyFire 按 InChIKey 查分类；MeSH 树号从 descriptor 级字段读，药理作用/上位项链接可追溯、各源失败明示 warning、绝不拿一种本体替代另一种、
`alerts: [{name, level, note}]`（PAINS / Brenk / 反应性基团）。

**M2 structure3d** → `data` 含
`conformer: {source: "pubchem3d|rdkit_etkdg|rdkit_embed", energy_kcal, mmff_optimized, atom_count,
rotatable_bonds, pdb_path, pdb_string, sdf_path}`、
`geometry: {rmsd_to_pubchem, radius_of_gyration, asphericity, principal_moments, inertia_class}`、
`visual: {atoms:[{i,e,x,y,z}], bonds:[{a,b,order}], groups:[{name, color, atoms}]}`（3Dmol.js 直接吃）。

**M3 labels** → `data` 含
`label: {spl_setid, spl_title, spl_date, sections:{...}, section_titles, doc_type,
active_ingredients, single_ingredient, selection_score, sections_available,
sections_unavailable, missing_reasons:{节名:{status, note}}, missing_is_document_property}`、
`similar_drugs: [{cid, name, similarity, scaffold, scaffold_shared, shared_targets,
drug_status: approved|investigational|no_drug_record, drug_status_note, is_named_drug, note}]`、
`similar_drugs_meta: {counts:{approved, investigational, no_drug_record}, named_drugs:[...]}`、
`atc: [{code, level, meaning}]`、
`function_summary` / `mechanism_summary`（原文引用口径）、
`function_summary_zh` / `mechanism_summary_zh`：
`{text, sentences:[{zh, template, source_index, source_en}], unmatched, coverage:{sentences_total, sentences_rewritten}, policy}` ——
只有整句命中模板且槽位全部落在术语表内的句子才翻译，未命中的只进 `unmatched`，不进正文；每一句都能回溯到原文第几句、
`indication_keywords`。

**M4 kg** → `data` 含
`targets: [{gene, gene_display, genes, protein, target_type, is_family,
components:[{component_id, description, genes, accessions}], component_affinities:[{target_chembl_id, gene, type, unit, median, n, organisms}],
uniprot, accessions, organism, action_type, affinity:{type,unit,median,n,min,max,
organisms,low_sample,sample_note}, affinity_text, affinity_note, source, url}]` —
蛋白家族靶点（如 COX = `PROTEIN FAMILY`，含 PTGS1 + PTGS2）并列全部成员；
家族成员活性只映射到同一 ChEMBL component ID、同物种的单蛋白记录，未按基因名跨物种推断、
`activities_per_target: {target_chembl_id: {...}}` —— 活性按靶点、标准类型、单位及物种分组，
仅将精确关系值（`=`）纳入点估计；偶数 n 使用中间两值均值；非摩尔单位不标成 nM、
`activity_rows_total`、
`pathways: [{id, name, source, url}]`、
`opentargets: {name, is_approved, max_phase, indications:[{name, efo_id, max_phase}]}`
（`max_phase` 读 `maxClinicalStage`）、
`mechanism_chain: [{from, relation, to, source, url, confidence,
is_family_edge, derived_from_model, targets?}]` —— 一次声明多个靶点时标
`derived_from_model=true` 并以家族/多靶点形式呈现、
`kg_source`, `working_curie`, `curies_tried`,
`arax_diagnosis: {reachable, status, attempts}` —— ARAX 服务端报错时保留原始
traceback 片段（如 `KeyError: 'infores:rtx-kg2'`），把「服务端故障」与「无数据」区分开、
`side_effects: {from_labels:[{term, label_section, source}],
from_faers:[{term, count, source, url}], from_faers_kind: opentargets_filtered|openfda_raw|none,
from_faers_label, from_opentargets_filtered, from_openfda_raw,
from_opentargets_disclaimer, from_openfda_disclaimer,
faers_critical_value, from_kg:[{term, relation, source, kind}],
faers_disclaimer, counts:{labels, faers, opentargets_filtered, openfda_raw, kg}}` ——
**三类互不合并**，`from_faers` 的标签与 disclaimer 随 `from_faers_kind` 切换；
`from_opentargets_filtered`（显著性筛选）与 `from_openfda_raw`（原始报告）可同时存在，
各带自己的声明，**不能互相比较**、
`contraindications`, `interactions`, `confidence_summary`。

**M5 report** → 生成 `report.html`（自包含，内嵌 3Dmol.js 的 CDN 或本地副本）与 `report.pdf`，
`data` 里给 `{html_path, pdf_path, sections:[{title, anchors}]}`。

## 反幻觉规则（每个模块都必须遵守）

- 任何「本品可治疗 X」的断言必须能追到 M3 的说明书文本或 M4 的图边，否则不许写。
- 预测值必须标注来源算法（RDKit Crippen、Ertl TPSA、ChemAxon…），不许标成实测。
- 副作用必须区分「说明书列明」「不良事件计数」「机制延伸候选」三类，不许混合成一个列表。
  不良事件计数若来自 OpenTargets 的显著性筛选，**必须标明是筛选结果，不能称为原始计数**。
- **蛋白家族靶点不许伪装成单一基因**。`PROTEIN FAMILY` 类靶点并列全部成员、`gene` 留空。
  取 `genes[0]` 当代表，等于把「COX 家族」说成「PTGS2」。
- **亲和力按靶点分组**。跨靶点、跨物种、跨单位求中位数是错的——同一分子的 IC50
  可能横跨 19 个靶点、含绵羊与人、含非蛋白靶点。统计只纳入精确关系值（`=`），
  偶数样本取中间两值均值；非摩尔单位不得标成 nM。
- **单步重跑必须保留跨阶段输入**。`stages.rerun_stage` 要把 M3 的
  `_label_sections` / `_indication_keywords` 按 `_absorb` 的规则重建进 record，
  否则 `cli step --step kg` 会让「说明书列明」桶凭空消失。
- **缓存不得缓存失败**。`cache.get_or_fetch` 仅在 fetch 成功时 `set`；`None`
  只计 `stats.failures`，下次运行仍可重试。
- `Evidence.url` 只能是本次真的请求成功的链接。

## 渲染层必须跟上的两条

HTML 与 PDF 是同一份数据的两个出口，**修了 HTML 不等于修了 PDF**。以下两项两侧都要实现：

| 项目 | HTML | PDF |
|---|---|---|
| 副作用来源随 `from_faers_kind` 切标题与 disclaimer | `console.js` 的 `faersTitle` / `faersCaption`；同时展示 `from_opentargets_filtered` 与 `from_openfda_raw` | `m5_report.py` 的 `_side_effect_labels`；两个来源分别成节 |
| 靶点区分单一蛋白/家族、活性带样本量 | 靶点表 `is_family` / `sample_note`；`component_affinities` 成员活性 | `_pdf_body` 的 kg 分支；家族成员活性表 |
| 化学本体：ChEBI/ClassyFire/MeSH/ATC | 本体卡片含父类、作用注释、树号、药理作用链接 | `_pdf_body` 的 functional 分支「化学本体分类」表 |

历史上这条被违反过两次：FAERS 标签与靶点家族在 HTML 修了、PDF 没修，导致 PDF 读者看到错误信息。

## 超时策略（已定：数据完整优先）

**决策：不给流水线加步骤级超时截断。** 接受偶发的慢（单步 3 分钟内），换取数据完整。

理由：这个工具的价值在于「每条事实都能追到来源」。若某步超时就用占位数据，报告会呈现成「看起来完整、实际缺失」，读者无法分辨——比如靶点表显示「无数据」时，究竟是这个药真的没有已知靶点，还是查询超时了？这种情况比慢更危险。

现有的超时都**不截断数据**：

| 层级 | 设置 | 作用 |
|---|---|---|
| 请求级（`net.py`） | 单次 25 s、重试 2 次 | 一个 API 卡住时放弃该请求、记 warning，**其余数据照常返回** |
| 插件层（`index.js`） | `run` 15 分钟 / `step` 10 分钟 | 兜底防挂死；超时是整体失败报错，**不返回半真半假的数据** |

被放弃的单个请求会进 `StepResult.warnings` 并在控制台该步的「警告与错误」区显示，所以「某项数据缺失」永远是可见的，不会被静默填充。

实测耗时（外部 API 抖动大，以下为观测区间）：

| 步骤 | 区间 | 主要成本 |
|---|---|---|
| M0 | 4–38 s | ChEMBL 单次 2–20 s 抖动 |
| M1 | 30–62 s | PubChem PUG-View 约 10 s + 4 个本体查询 |
| M2 | 1.4–5 s | 本地 RDKit |
| M3 | 32–100 s | openFDA 预筛 + DailyMed SPL 下载 |
| M4 | 75–185 s | ChEMBL 活性分页 + OpenTargets + ARAX 探针超时 |
| M5 | 0.3–0.6 s | 本地渲染 |

若将来确实需要确定性时间上限（例如做成定时任务），必须同时定义「超时的步骤如何在报告里自证是超时而非无数据」，不能只加一个 `timeout` 参数。

## 运行

```powershell
# 全流程
.venv\Scripts\python.exe -m biopredict.cli run --query "阿司匹林" --domain "心血管"
# 单模块（调试/复查）
.venv\Scripts\python.exe -m biopredict.cli step --step m1 --run-dir artifacts/aspirin
```

## 产物消费契约（下游如何读数）

`run.json` 是唯一聚合入口，结构为 `{slug, query, domain, created_at, version, steps: [StepResult...]}`。
每个 step 含 `id / index / title / ok / data / evidence / warnings / errors / started_at / duration_ms / skipped`。

| 消费需求 | 读取路径 |
|---|---|
| 靶点、副作用、机理链 | `steps[id="kg"].data`（targets / side_effects / mechanism_chain） |
| 官能团、物化、类药性 | `steps[id="functional"].data` |
| 3D 载荷（3Dmol.js） | `steps[id="structure3d"].data.visual` |
| 说明书、类似药、ATC | `steps[id="labels"].data` |
| 报告文件路径 | `steps[id="report"].data`（html_path / pdf_path） |
| 某步为何缺数据 | 该 step 的 `warnings[]` 与 `errors[]` |
| 证据 URL | 任意 step 的 `evidence[]`，`url` 仅含本次请求成功的链接 |

单步文件 `0N_<stage>.json` 与 run.json 中对应 step 内容一致；单步重跑（`cli step`）只更新对应文件与 run.json 中该步，不触碰其他步产物。

超时语义（已定，数据完整优先）：请求级 25 s × 2 重试（net.py）；插件层 run 15 min / step 10 min（index.js，超时按整体失败报错，不返回半真半假数据）。
