# BioPredict

把一个药物的分子拆开看：它有哪些官能团、三维长什么样、说明书怎么说、知识图谱里连着什么靶点、可能有什么副作用。六段流水线，每段独立可跑、可复查、可替换。产出 HTML 可视化控制台和 PDF 报告，并封装为 DSH 插件。

> 仅供研究与学习，不构成医疗建议。所有预测值均标注算法与依据，未获取的数据保持 `unavailable`，不用记忆补全。

## 快速开始

```powershell
# 1. 建虚拟环境并安装依赖（本机推荐 uv，比 pip 快）
python -m venv .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt

# 2. 跑一个药物（中文名直接可用）
$env:PYTHONPATH="$PWD\python"
.venv\Scripts\python.exe -m biopredict.cli run --query "阿司匹林" --domain "心血管"

# 3. 打开产物
start artifacts\aspirin\report.html
```

Linux / macOS 下：

```bash
python3 -m venv .venv
uv pip install --python .venv/bin/python -r requirements.txt
export PYTHONPATH="$PWD/python"
.venv/bin/python -m biopredict.cli run --query "aspirin" --domain cardiovascular
```

装成 DSH 插件后在会话里直接用：

```
biopredict action="run" query="阿司匹林" domain="心血管"
```

插件挂载步骤见 [docs/INSTALL.md](docs/INSTALL.md)。

## 六段流水线

```
输入（药名/SMILES/InChI/分子式/PDF）
  │
  ├─ M0 input        解析成唯一规范分子，补全 CID / ChEMBL / ChEBI / RxCUI / UNII
  ├─ M1 functional   官能团 SMARTS 识别 · 物化性质（实测/预测分标）· 类药性 · 化学本体 · 结构警报
  ├─ M2 structure3d  三维构象（PubChem 3D + RDKit ETKDG 双路交叉验证）· 几何分析 · 3Dmol 载荷
  ├─ M3 labels       DailyMed 说明书结构化 · PubChem/ChEMBL 类似药物 · ATC 分类
  ├─ M4 kg           靶点（ChEMBL/OpenTargets）· 机理链（RTX-KG2/ARAX）· 三类副作用
  └─ M5 report       自包含 HTML 控制台 + PDF 报告
```

每段的产物同时落盘为 `artifacts/<药名>/0N_<stage>.json`，聚合在 `run.json`。控制台里每一步都能看到耗时、状态、证据条数——出问题时你知道是哪一段、为什么。

## 为什么这样拆

药物分析最容易出的问题不是算不出来，而是**算错了却看不出来**：一个编造的 IC50、一个把预测当实测的 logP、一个把 FAERS 报告数说成发生率的副作用列表。所以：

- **每段只读写 JSON，互不导入**。M1 的官能团识别写错了，不影响 M2 的构象生成；改完重跑 `--step functional` 即可。
- **每个值带来源**。`{value, unit, basis, method, source_url}`，`basis` 只能是 `measured` / `predicted` / `heuristic` / `unavailable`。控制台据此上色，读者一眼分清哪是实验值、哪是算法猜的。
- **副作用强制三类分开**：说明书列明 / 不良事件计数 / 机制延伸候选。合并成一个列表是这类工具最常见的误导。
- **失败留白，不留假数**。数据源没给就是 `unavailable`，配上警告和尝试记录。空白是有信息量的，编造没有。
- **本体信息按源独立呈现**：ChEBI 结构核验后的父类与作用注释、ClassyFire 层级、MeSH 树号与药理作用、ATC，各带来源；一个源失败不会拿另一个本体代填。

## 数据源

全部为公开 API，无需密钥：

| 用途 | 来源 |
|---|---|
| 分子标识、属性、3D 构象、相似性 | PubChem PUG-REST / PUG-View |
| 生物活性、机制、靶点 | ChEMBL |
| 说明书（SPL） | DailyMed |
| 不良事件、标签 | openFDA |
| 药物分类、ATC | RxNorm / RxClass |
| 本体分类 | ChEBI backend、ClassyFire、MeSH |
| 蛋白注释、通路 | UniProt、KEGG |
| 疾病-靶点证据、显著性不良事件 | OpenTargets |
| 知识图谱查询 | ARAX（RTX-KG2 公开入口） |
| 本地化学计算 | RDKit（Crippen logP、Ertl TPSA、ETKDG 构象、MMFF94s 优化、PAINS/Brenk 过滤） |

本机不可达（代码里已处理降级，不必重试）：wikidata、wikipedia、drugbank、reactome、mychem。ARAX 当前服务端故障（返回 400 + `KeyError: 'infores:rtx-kg2'`），机理链降级为 OpenTargets + ChEMBL 证据，并在报告里明示降级原因。逐条实测见 [docs/DATASOURCE_NOTES.md](docs/DATASOURCE_NOTES.md)。

## 中文药名

PubChem 和 Cactus 都不认中文名。本地别名表 `python/biopredict/data/zh_drugs.json`（275 条，每条 CID 经 PubChem 实测验证）是唯一可靠的桥。**表里没有的中文名请直接给英文名或 SMILES**——猜英文名会污染整条链。

## 目录

```
python/biopredict/
  contract.py       StepResult / Evidence / Run —— 模块间契约
  net.py            HTTP 封装（超时、重试、失败返回 None、可保留错误体）
  cache.py          文件缓存（TTL、去重、失败不缓存）
  ratelimit.py      令牌桶与熔断器
  molecule.py       规范分子记录
  descriptors.py    RDKit 助手（解析、描述符、类药性、构象、几何）
  m0_input.py       …六个阶段
  m5_report.py
  pipeline.py       编排器（失败不中断，跳过与失败区分）
  stages.py         阶段注册表与执行器
  cli.py            命令行
  selfcheck.py      验收检查（契约 + 反幻觉 + 产物完整性）
web/               控制台静态资源（vanilla JS，无构建）
skills/biopredict/ DSH 技能
index.js           DSH 插件外壳
artifacts/aspirin/ 示例运行产物（HTML/PDF/JSON）
docs/              架构、数据源实测、复查记录、安装
```

## 自检

```powershell
# 契约自检（不联网，12 项）
.venv\Scripts\python.exe -m biopredict.selfcheck --quick

# 连同示例产物一起查（离线检查产物字段）
.venv\Scripts\python.exe -m biopredict.selfcheck --run-dir artifacts/aspirin --quick

# 完整自检（联网实跑各阶段）
.venv\Scripts\python.exe -m biopredict.selfcheck --run-dir artifacts/aspirin
```

检查的是契约与诚实性，不是科学正确性：证据链接是否真实、副作用是否三类分开、物化值是否都带 basis、3D 载荷索引是否自洽、PDF 是否真的生成、蛋白家族靶点是否被伪装成单一基因、ChEBI/ClassyFire/MeSH 来源是否如实标注。科学正确性靠控制台里逐条可点的来源，自己判断。

官能团库另有独立复查：12 个结构各异的真实药物回归，以及 92 条 SMARTS 逐条探针，全部通过。详见 [docs/REVIEW_LOG.md](docs/REVIEW_LOG.md)。

## 已知局限

- **整条流水线 3–6 分钟，且耗时波动大**（外部 API 抖动，ChEMBL 单次请求实测 2–20 s）。这是**有意的取舍**：不设步骤级超时，宁可慢也不返回「看起来完整、实际缺失」的报告。某次查询失败只会让对应数据项缺失并在控制台标黄警告，不会被静默填充。详见 [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) 的超时策略。
- **`pka_estimate()` 未区分酚与环烯醇**。华法林这类分子的启发式 pKa 区间会偏（实测 5.0，启发式给 8–10.5）。该值只在「无实测 pKa」时展示且明确标 `heuristic`；有 PubChem 实测值时以实测为准。
- **类药性结论是规则性判断**，不代表实际可成药性。
- **ARAX/RTX-KG2 不可用时**，机理链降级为 ChEMBL + OpenTargets 的直接机制记录，不做多跳推断。
- **FAERS 数据口径**：副作用栏同时保留两个不良事件来源——OpenTargets 基于 FAERS 的统计学显著性筛选结果（`from_opentargets_filtered`）与 openFDA FAERS 的原始报告计数（`from_openfda_raw`），各自带独立免责声明；两组数据口径不同，不可互相比较。
- **控制台渲染有取舍**：`opentargets.indications`（关联证据，非批准适应症，取前 10 条渲染）、`pathways`（UniProt 通路注释）、`arax_diagnosis`（ARAX 降级诊断）已渲染进控制台；完整数据（如全部 20 条适应症）仍在 run.json，下游可直接消费。
- **中文名只认本地 275 条字典**，表外请给英文名或 SMILES。

## 环境要求

Python 3.10+、RDKit、reportlab、requests、portalocker、pypdf（自检另需 pymupdf）。Windows 下若要建 venv，注意沙箱可能拒绝写系统临时目录，把 `TEMP`/`TMP` 指到工作区内即可。

## License

[MIT](LICENSE)
