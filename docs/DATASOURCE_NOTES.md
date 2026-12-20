# 数据源实测记录

本机（2026-11-27，Windows / HONOR FIX-XX）对每个外部接口的实测结果。**不要凭记忆写代码，先看这里。**

## 一、可用（已逐一验证 200）

| 用途 | 端点 | 备注 |
|---|---|---|
| PubChem 名称/属性/SDF | `https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/...` | 名称查询只认拉丁名 |
| PubChem 物性（实验值） | `https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/<cid>/JSON` | 单次约 10–13 s，**不要按 heading 逐个查** |
| PubChem 相似性 | `.../fastsimilarity_2d/cid/<cid>/cids/JSON?Threshold=85&MaxRecords=25` | 语义反直觉，见下 |
| PubChem 自动补全 | `https://pubchem.ncbi.nlm.nih.gov/rest/autocomplete/compound/<前缀>/json` | 拼写纠错 |
| ChEMBL 分子/机制/靶点/活性 | `https://www.ebi.ac.uk/chembl/api/data/...` | **必须加 `.json`**，单次约 5 s |
| DailyMed SPL 列表/文档 | `https://dailymed.nlm.nih.gov/dailymed/services/v2/spls...` | 见 LOINC 陷阱 |
| openFDA 不良事件 | `https://api.fda.gov/drug/event.json` | 稳定 |
| openFDA 标签 | `https://api.fda.gov/drug/label.json` | **间歇 500，必须容错** |
| RxNorm / RxClass (ATC) | `https://rxnav.nlm.nih.gov/REST/...` | 需英文名 |
| ChEBI backend | `https://www.ebi.ac.uk/chebi/backend/api/public/...` | `es_search` 搜索 + `compound/<id>` 结构键核验；OLS4 ancestors 路由已 404 |
| ClassyFire | `http://classyfire.wishartlab.com/entities/<InChIKey>.json` | HTTPS 间歇 TLS 失败，代码显式回退 HTTP |
| MeSH | `https://id.nlm.nih.gov/mesh/lookup/descriptor?label=X&match=exact` | 需英文名；树号在 descriptor 级 `treeNumber` |
| UniProt | `https://rest.uniprot.org/uniprotkb/search` / `/<acc>.json` | PATHWAY 注释在 `comments[].texts[].value` |
| OpenTargets GraphQL | `https://api.platform.opentargets.org/api/v4/graphql` | 字段名须查 schema，见下 |
| PubMed E-utilities | `https://eutils.ncbi.nlm.nih.gov/entrez/eutils/` | |
| KEGG drug | `https://rest.kegg.jp/find/drug/<term>` | 只认英文/日文 |
| Cactus 名称→SMILES | `https://cactus.nci.nih.gov/chemical/structure/<name>/smiles` | 仅英文；中文 500 |

## 二、不可用（不要浪费预算重试）

| 端点 | 症状 | 处置 |
|---|---|---|
| `wikidata.org` | SSL 握手超时 | 中文名桥改用本地字典 |
| `zh.wikipedia.org` / `en.wikipedia.org` | SSL 握手超时 | 不可用 |
| `go.drugbank.com` | 403 | 开放数据也不能直连 |
| `reactome.org/ContentService` | 403 | 改读 UniProt PATHWAY 注释 |
| `mychem.info` | 空 hits | 索引不可用 |
| **ARAX / RTX-KG2** `arax.ncats.io/api/arax/v1.4/query` | **400，服务端 traceback**（`'infores:rtx-kg2'` 内部异常）；任何 CURIE 均如此 | 必须降级并在报告里明示「服务端报错」，不可说成「无数据」 |

## 三、踩过的坑（每条都曾导致静默错数）

### 1. 中文药名在 PubChem / Cactus 上必然解析失败
`阿司匹林` → PubChem 404、Cactus 500。**唯一可靠桥是本地字典** `python/biopredict/data/zh_drugs.json`（275 条，每条 CID 均经 PubChem 实测验证）。

### 2. 西方本体服务只认英文名
OLS4 / MeSH / RxClass 传入中文名会返回空，看起来像「该化合物不在 ChEBI 里」，实际是「用错语言问了」。必须先取拉丁同义词（`record["synonyms"]`）或本地字典的 `en` 字段。

### 3. ChEBI 查询：OLS4 已不可用，改用 ChEBI backend 并核验结构键
EBI OLS4 的 `hierarchy/ancestors` 路由实测全部 404（`hierarchy/ancestors?iri=`、`ancestors?id=` 等变体均如此），不再是可用数据源。现在的做法：
- `es_search/?term=<InChIKey 或名称>` 拿到候选 `chebi_accession`；
- 逐个请求 `compound/<id>`，用 `default_structure.standard_inchi_key` 与输入 InChIKey 精确比对；没有 InChIKey 时只接受规范名完全一致；
- 从 `ontology_relations.outgoing_relations` 提取 `is a` / `has functional parent` 父类与 `has role` 作用注释；
- **名称搜索排名不能作为身份证据**：`es_search` 会把 `CHEBI:759292 aspirin trelamine`（盐类似物）排在 aspirin 前面，必须核结构键。
- ClassyFire 独立按 InChIKey 查询，绝不用 ChEBI 祖先冒充。

### 4. PubChem PUG-View 的真实结构
- `Value` 是**字典**不是列表（把它当列表遍历 → 零结果，曾导致所有实测物性丢失）
- 单位常在字符串内部（`"275 °F (NTP, 1992)"`），不能照抄外层 `Unit` 字段，否则把华氏度标成摄氏度
- 实测一次拿全记录即可，按 heading 分别请求每个约 10 s

### 5. PubChem 批量属性接口的 SMILES 键名
传 `property/CanonicalSMILES`，返回字段叫 **`ConnectivitySMILES`**（有时还有 `SMILES`）。只读 `CanonicalSMILES` 会全部取空 → tanimoto 算不出 → 类似药为 0。

### 6. PubChem fastsimilarity 阈值语义反直觉
**阈值越高返回的是越像的 top-N**，不是「只返回相似度高于 85% 的」。`Threshold=85` 的 25 个 CID 用 RDKit ECFP4 复核后 ≥0.5 的只有 4 个（含自身）。正确做法：99→95→90→85 全走一遍再合并去重，且用本地指纹复核。

### 7. DailyMed 的 LOINC 陷阱（重要）
**`34067-9` 恒为 indications，从不是机制。** 实测 4/4 份 SPL：OTC 标题叫 `Uses`，处方标签叫 `INDICATIONS AND USAGE`。

**机制的真正代码是 `43679-0`**（`12.1 Mechanism of Action`）。`34091-9` 是 `13.2 Animal Toxicology and/or Pharmacology`，`34090-1` 只是 `12 CLINICAL PHARMACOLOGY` 父节。

另有两条陷阱：
- `42229-5` 是**子节通用代码**，实测被 18 个不同子节复用，**绝不能按代码映射，只能靠 title**。
- `43685-7` **同时充当父节和子节**（既可能是 `5 WARNINGS AND PRECAUTIONS`，也可能是 `5.1 Lactic Acidosis`），按代码归类必须结合层级。

确证映射表：

| LOINC | 语义 | 实测 title 样本 |
|---|---|---|
| 34067-9 | indications | `1 INDICATIONS AND USAGE` / `Uses` |
| 34068-7 | dosage_and_administration | `2 DOSAGE AND ADMINISTRATION` / `Directions` |
| 34070-3 | contraindications | `4 CONTRAINDICATIONS` |
| 34071-1 | warnings（OTC 专论） | `Warnings` |
| 43685-7 | warnings_and_precautions（Rx） | `5 WARNINGS AND PRECAUTIONS` |
| 34084-4 | adverse_reactions | `6 ADVERSE REACTIONS` |
| 34073-7 | drug_interactions | `7 DRUG INTERACTIONS` |
| **43679-0** | **mechanism_of_action** | `12.1 Mechanism of Action` |
| 34090-1 | clinical_pharmacology（父节） | `12 CLINICAL PHARMACOLOGY` |
| 43681-6 | pharmacodynamics | `12.2 Pharmacodynamics` |
| 43682-4 | pharmacokinetics | `12.3 Pharmacokinetics` |
| 34066-1 | boxed_warning | `WARNING: LACTIC ACIDOSIS` |
| 34088-5 | overdosage | `10 OVERDOSAGE` |
| 34089-3 | description | `11 DESCRIPTION` |
| 43680-8 | nonclinical_toxicology | `13 NONCLINICAL TOXICOLOGY` |
| 34092-7 | clinical_studies | `14 CLINICAL STUDIES` |
| 34069-5 | how_supplied | `16 HOW SUPPLIED/STORAGE AND HANDLING` |

其他 SPL 细节：
- **父节常常没有正文**，正文全在子节（`5.1/5.2/6.1`）。只取父节 `<text>` 会把该节误判为「缺失」。回填子节时必须**只回填、且跳过同 key 的后代**，否则 `12 CLINICAL PHARMACOLOGY` 回填会吞掉 `12.1 Mechanism of Action`。
- namespace 处理：**不要剥 xmlns**。`xsi:schemaLocation` 会变成未绑定前缀导致 ElementTree 直接 `ParseError`。正确做法是逐元素用 `tag.rsplit("}", 1)[-1]` 取本地名，对默认命名空间天然免疫。

### 8. DailyMed 只用药名查不到机制节
`drug_name=aspirin` 返回 100 条**全是 OTC 专论标签**，机制节命中 0 —— 因为处方标签的成分名写作 `ACETYLSALICYLIC ACID`。**必须用 PubChem synonyms 扩充检索词**。这条对任何「药名 ≠ 成分名」的药都成立。

### 9. OpenTargets GraphQL 字段名必须查 schema
猜字段名会 400。实测正确字段：
- `Drug.maximumClinicalStage`（不是 `maximumClinicalTrialPhase`）
- `Drug.isApproved` **不存在**
- `Drug.indications.rows` 的类型是 `clinicalIndicationsFromDrug`，字段名 `maxClinicalStage`（不是 `maxPhaseForIndication`）
- `Drug.adverseEvents { count criticalValue rows { name count meddraCode } }` —— 这是**基于 FAERS 但已做统计学显著性筛选**的结果，比原始计数更有价值

### 10. 力场调用的两个静默失败
- `AllChem.MMFFGetMoleculeForceField(mol, confId=cid)` 缺 `props` 会抛 TypeError 被吞掉 → 静默降级到 UFF。正确：先 `MMFFGetMoleculeProperties(mol, mmffVariant="MMFF94s")` 再传入。
- `descriptors._eigenvalues_sym` 曾把 `a33` 与 `a23` 用混，**特征值之和 ≠ 迹**，导致所有形状描述符错。记住不变量：`sum(eigenvalues) == trace`，`diag(3,2,1)` 必须得 `[3,2,1]`。

### 11. 3Dmol.js v3 的 API
- **`viewer.addBond` 不存在** —— 想画键必须给 SDF molblock（自带连接表），XYZ 只有坐标没有键。
- `$3Dmol` 从 CDN 加载：Python `requests` 可取（200），但 **PowerShell / urllib SSL 失败**，浏览器正常。所以 CDN 兜底不可省。实测：`https://3dmol.csb.pitt.edu/build/3Dmol-min.js` 在 urllib 下 SSL 握手失败（`SSLV3_ALERT_HANDSHAKE_FAILURE`），而 `https://cdn.jsdelivr.net/npm/3dmol@3.0.0/build/3Dmol-min.js` 返回 200（`application/javascript`）——所以 CDN 地址用 jsdelivr 并锁版本 3.0.0。本地 `.tmp/3Dmol-min.js`（580,288 B，头部即 `3dmol v3.0.0`）是同一版本的副本，离线模式会内嵌它。

### 12. 沙箱与临时目录
Python 的 `ensurepip` / venv 在默认 `%TEMP%` 下可能 `PermissionError`。**把 `TEMP`/`TMP` 指到工作区内**（如 `$PWD/.tmp`）。本机 `uv` 比 pip 快一个数量级，用：
```powershell
uv pip install --python .venv\Scripts\python.exe -r requirements.txt
```
注意 `uv` 的 cache 目录也需在工作区内（`UV_CACHE_DIR`）。

## 四、性能基线

| 步骤 | 典型耗时 |
|---|---|
| M0 输入解析 | 5–40 s（同分异构体裁决时最慢） |
| M1 官能团+本体 | 25–35 s |
| M2 三维构象 | 2–15 s（紫杉醇 113 原子 ETLDG 约 10 s） |
| M3 说明书+类似药 | 90–140 s（受 DailyMed 多份 SPL 与 ChEMBL 批量调用影响） |
| M4 知识图谱 | 25–70 s（ARAX 探针超时会拖慢） |
| M5 报告 | 1–3 s |

整条流水线 3–5 分钟。慢主要来自外部 API，不是本地计算。
