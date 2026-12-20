# 模块开发简报（每个子 agent 必读）

BioPredict：把一种药物解析成分子，做六段分析，输出 HTML 控制台 + PDF，封装成 DSH 插件 `/biopredict`。

## 工作区与运行

- 工作区：仓库根目录（本机克隆路径可能不同，下文以 `<repo>` 表示）
- Python：`<repo>/.venv/Scripts/python.exe`（Windows；Linux/macOS 为 `.venv/bin/python`）
- 运行前建议设 TEMP（避免沙箱拒绝临时目录）：
  ```powershell
  $env:TEMP="$PWD\.tmp"; $env:TMP="$PWD\.tmp"
  ```
- 包根：`<repo>/python`，导入形如 `from biopredict.contract import ...`，
  运行时设 `$env:PYTHONPATH="<repo>/python"`。
- 只写自己名下的文件（prompt 里写明 write scope）。**不要改** `contract.py`、`net.py`、
  `molecule.py`、`descriptors.py` —— 那是 lead 维护的共享层，需要改就报告给 lead。

## 共享层已就绪（直接 import，不要重写）

`biopredict/contract.py`
- `StepResult(id, index, title, ok, data, evidence, warnings, errors, started_at, duration_ms, skipped)`
- 方法：`warn(msg)` `fail(msg)` `add_evidence(source, url="", note="")`
- `Evidence(source, url, note, retrieved)` —— `url` 只能是**本次真的请求成功**的链接
- `StepClock(result)` 上下文管理器：填 timing，吞异常并记 `ok=False`
- `blank_step(step_id)` / `STEPS` 注册表
- `Run(slug, query, domain, out_dir, steps)` —— `write_step(step)` `write_run()` `data(step_id)`

`biopredict/net.py`
- `get_json(url, timeout=25, retries=2, strict=False) -> Any | None`
- `post_json(url, payload, ...)`、`get_text(url, ...)`
- `q(value)` URL 编码、`pug(seed)` PubChem 基址、`round_sig(value, digits)`
- 失败返回 `None` 而不抛异常（除非 `strict=True`）。用它拿到 None 就记 `warn()`。

`biopredict/molecule.py`
- `empty_molecule(query, domain)` 规范分子记录（字段见文件 `MOLECULE_FIELDS`）
- `slugify(text)`、`key_salt(record)`、`merged(base, extra)`、`display_name(record)`、
  `is_resolved(record)`、`identifiers(record)`（→ [{label, value, url}]）

`biopredict/descriptors.py`（RDKit 助手，M0/M1/M2 都会用）
- `parse_smiles / parse_inchi / parse_sdf / with_hydrogens / to_smiles / to_inchi / mol_formula`
- `physchem(mol)` → mw, exact_mass, logp(Crippen), tpsa(Ertl), hbd, hba, rotatable_bonds,
  rings, aromatic_rings, heavy_atoms, fraction_csp3, molar_refractivity, charge
- `druglikeness(mol, phys)` → lipinski/veber/egan/ghose/muegge(各含 pass, violations, failed[]) + qed
- `scaffold(mol)` Murcko 骨架、`mcs_smiles(mols)`、`morgan_fp`、`tanimoto(a, b)`
- `embed(mol, n_conformers=8)` → `(mol_with_1_conf | None, meta)`，meta 含 method/energy_kcal/ff
- `geometry(mol)` → radius_of_gyration, asphericity, principal_moments, inertia_class, shape, bbox
- `rmsd(mol_a, mol_b)`

## 模块函数签名（统一）

```python
def run(record: dict, ctx: dict) -> StepResult
```

`record` 是规范分子记录（上一步产物），`ctx = {"run_dir": Path, "options": dict}`。
函数内部 `step = blank_step("<step_id>")`，用 `with StepClock(step):` 包裹主体，`return step`。

## 数据源实测结论（2026-11-27 本机）

**可用**（都已验证 200）：
| 用途 | 端点 |
|---|---|
| PubChem 名称/CID/属性/SDF(3D)/相似/同义词 | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/...` |
| PubChem 物性（熔点沸点溶解度等） | `https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/<cid>/JSON` |
| PubChem 自动补全 | `https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/<前缀>/json?limit=10` |
| RxNorm（名称→rxcui、分类 ATC/VA/MeSH） | `https://rxnav.nlm.nih.gov/REST/...` |
| DailyMed 说明书 SPL | `https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json?drug_name=X` |
| DailyMed SPL XML | `.../spls/<setid>.xml` |
| openFDA 不良事件 | `https://api.fda.gov/drug/event.json?search=...` |
| openFDA 标签 | `https://api.fda.gov/drug/label.json?search=...`（**间歇 500，必须容错**） |
| ChEMBL 分子/机制/靶点/活性 | `https://www.ebi.ac.uk/chembl/api/data/...` |
| UniProt | `https://rest.uniprot.org/uniprotkb/search?query=...` |
| PubMed E-utilities | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/...` |
| OpenTargets GraphQL | `https://api.platform.opentargets.org/api/v4/graphql` |
| ARAX(TRAPI 1.6) RTX-KG2 入口 | `https://arax.ncats.io/api/arax/v1.4/query` |
| ChEBI 本体（结构核验 + 关系） | `https://www.ebi.ac.uk/chebi/backend/api/public/es_search/?term=X` → `compound/<id>` |
| ClassyFire 分类 | `http://classyfire.wishartlab.com/entities/<InChIKey>.json` |
| MeSH | `https://id.nlm.nih.gov/mesh/lookup/descriptor?label=X&match=exact` |
| KEGG drug | `https://rest.kegg.jp/find/drug/<term>` |
| Cactus 名称→SMILES（仅英文） | `https://cactus.nci.nih.gov/chemical/structure/<name>/smiles` |

**不可用（不要浪费预算重试）**：
- `wikidata.org` / `zh.wikipedia.org` / `en.wikipedia.org` —— SSL 握手超时（网络阻断）
- `go.drugbank.com` —— 403。**DrugBank 开放数据也不能直连**，只能通过标识符提及
- `reactome.org/ContentService` —— 403
- `mychem.info` —— 返回空 hits（索引不可用）
- **中文药名**：PubChem、Cactus 全部 404/500。必须靠本地 zh→en 字典或调用方传英文名提示。

## 反幻觉铁律

1. 拿不到的值留空 + `warn()`，**绝不凭记忆填**。
2. 每条事实带 `Evidence`，`url` 必须是本次请求成功的真链接；本地计算写 `source="local:rdkit"`，`url=""`。
3. 预测值必须标来源算法（Crippen / Ertl TPSA / ETKDGv3 / MMFF94s），不许混作实测值。
4. 副作用必须区分「说明书列明」「不良事件计数」「机制延伸候选」三类，分别成列；不良事件同时保留 OpenTargets 显著性筛选与 openFDA 原始报告，口径不同不可互比。
5. 「本品可治 X」必须能追到说明书文本或图边，否则写成「文献/图推断：候选」。
6. 中文注释，英文标识符。代码里不要留 TODO 占位实现。

## 交付要求

- 单文件实现自己的模块，**必须能独立跑通**：写一个 `if __name__ == "__main__":` 自测块，
  用阿司匹林（SMILES `CC(=O)Oc1ccccc1C(O)=O`，CID 2244）验证。
- 产出写进 `ctx["run_dir"]`，大文件（PDB/SDF）落盘，小数据进 `step.data`。
- 自查清单：所有 API 调用有超时、失败有 warn、无未捕获异常、字段名与 ARCHITECTURE.md 一致。
- 完成后回报：跑了什么、真实输出摘要、哪些字段拿不到、留给 lead 的注意事项。
