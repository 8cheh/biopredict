# BioPredict

<p align="center">
  <strong>🧬 把一个药物分子拆开看 —— 六段流水线 · 每个数字都能点回来源</strong>
</p>

<p align="center">
  <a href="LICENSE"><img alt="License: MIT" src="https://img.shields.io/badge/license-MIT-blue.svg"></a>
  <img alt="Python" src="https://img.shields.io/badge/python-3.10%2B-3776AB?logo=python&logoColor=white">
  <img alt="RDKit" src="https://img.shields.io/badge/RDKit-2026.09-3d8b37">
  <img alt="Stages" src="https://img.shields.io/badge/pipeline-6%20stages-6f42c1">
  <img alt="Report" src="https://img.shields.io/badge/output-HTML%20%2B%20PDF-e34c26">
</p>

> 🧪 **输入一种药物**（中文名 / 英文名 / SMILES / InChI / 分子式 / PDF）  
> 🔬 **输出一份可追溯的分子档案**：它有哪些官能团、三维长什么样、说明书怎么说、知识图谱里连着什么靶点、可能有什么副作用。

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

```mermaid
flowchart TD
    Q["🧪 输入<br/>药名 / SMILES / InChI / 分子式 / PDF"]:::input

    subgraph P["BioPredict 六段流水线"]
        direction TB
        M0["① 🔎 <b>M0 · input</b><br/>解析唯一规范分子<br/>补全 CID · ChEMBL · ChEBI · RxCUI · UNII"]:::m0
        M1["② 🧬 <b>M1 · functional</b><br/>官能团 SMARTS · 物化性质（实测/预测分标）<br/>类药性 · 化学本体（ChEBI/ClassyFire/MeSH/ATC）· 结构警报"]:::m1
        M2["③ 🧊 <b>M2 · structure3d</b><br/>PubChem 3D + RDKit ETKDG 双路构象<br/>几何分析 · 3Dmol 载荷 · PDB/SDF"]:::m2
        M3["④ 📋 <b>M3 · labels</b><br/>DailyMed 说明书结构化<br/>类似药物 · ATC · 可追溯中文摘要"]:::m3
        M4["⑤ 🕸️ <b>M4 · kg</b><br/>靶点（ChEMBL/OpenTargets）· 机理链<br/>副作用三类分开（说明书/计数/机制延伸）"]:::m4
        M5["⑥ 📄 <b>M5 · report</b><br/>自包含 HTML 控制台<br/>+ PDF 报告"]:::m5

        M0 --> M1 --> M2 --> M3 --> M4 --> M5
    end

    OUT["📦 artifacts/&lt;药名&gt;/<br/>00–05 JSON · run.json · report.html · report.pdf · structure.pdb"]:::output
    SRC[("🌐 公开数据源<br/>PubChem · ChEMBL · DailyMed<br/>openFDA · OpenTargets · RxNorm<br/>ChEBI · ClassyFire · MeSH · UniProt")]:::source

    Q --> M0
    M5 --> OUT
    SRC -.->|"无密钥 · 超时降级 · 失败留白"| P

    classDef input fill:#e8f4ff,stroke:#2b7de9,color:#0b3d91
    classDef output fill:#eaf9ee,stroke:#1a9e4b,color:#0b5c2b
    classDef source fill:#f4f1ff,stroke:#6f42c1,color:#3d1f7a
    classDef m0 fill:#fff7e6,stroke:#e08a00,color:#7a4b00
    classDef m1 fill:#f0f9ff,stroke:#1b8fd6,color:#084c7a
    classDef m2 fill:#f2fff7,stroke:#19a35b,color:#0b5a30
    classDef m3 fill:#fff3f3,stroke:#e05a5a,color:#7a1f1f
    classDef m4 fill:#f6f0ff,stroke:#7d4dd8,color:#40207a
    classDef m5 fill:#eef2ff,stroke:#4b62d8,color:#1e2a78
```

| 步骤 | 图标 | 做什么 | 主要数据源 |
|---|---|---|---|
| ① `input` | 🔎 | 解析成唯一规范分子，补全交叉引用 | PubChem · ChEMBL · RxNorm |
| ② `functional` | 🧬 | 官能团 · 物化 · 类药性 · 本体 · 结构警报 | RDKit · PubChem · ChEBI · ClassyFire · MeSH · RxClass |
| ③ `structure3d` | 🧊 | 三维构象、几何分析、3D 可视化载荷 | PubChem 3D · RDKit |
| ④ `labels` | 📋 | 说明书结构化、类似药物、ATC | DailyMed · PubChem · ChEMBL |
| ⑤ `kg` | 🕸️ | 靶点、机理链、三类副作用 | ChEMBL · OpenTargets · openFDA · ARAX |
| ⑥ `report` | 📄 | HTML 控制台 + PDF 报告 | 本地渲染 |

```mermaid
flowchart LR
    subgraph L["输入"]
        A["🧪 药物"]:::input
    end

    subgraph C["本地计算"]
        R["⚗️ RDKit<br/>Crippen · Ertl TPSA<br/>ETKDG · MMFF94s"]:::local
    end

    subgraph X["外部 API（超时降级 · 失败留白）"]
        D1["🔬 PubChem"]:::ext
        D2["🧪 ChEMBL"]:::ext
        D3["📋 DailyMed"]:::ext
        D4["🕸️ OpenTargets"]:::ext
        D5["🧾 openFDA"]:::ext
        D6["🧬 本体<br/>ChEBI · ClassyFire · MeSH"]:::ext
    end

    subgraph O["产物"]
        O1["🖥️ report.html"]:::out
        O2["📄 report.pdf"]:::out
        O3["🗂️ run.json"]:::out
    end

    A --> R
    A --> X
    R --> O
    X --> O

    classDef input fill:#e8f4ff,stroke:#2b7de9,color:#0b3d91
    classDef local fill:#eaf9ee,stroke:#1a9e4b,color:#0b5c2b
    classDef ext fill:#fff7e6,stroke:#e08a00,color:#7a4b00
    classDef out fill:#f4f1ff,stroke:#6f42c1,color:#3d1f7a
```

每段的产物同时落盘为 `artifacts/<药名>/0N_<stage>.json`，聚合在 `run.json`。控制台里每一步都能看到耗时、状态、证据条数——出问题时你知道是哪一段、为什么。

## 为什么这样拆

> 🧠 **一句话**：药物分析最容易出的问题不是算不出来，而是**算错了却看不出来**。

药物分析最容易出的问题不是算不出来，而是**算错了却看不出来**：一个编造的 IC50、一个把预测当实测的 logP、一个把 FAERS 报告数说成发生率的副作用列表。所以：

- 🧩 **每段只读写 JSON，互不导入**。M1 的官能团识别写错了，不影响 M2 的构象生成；改完重跑 `--step functional` 即可。
- 🏷️ **每个值带来源**。`{value, unit, basis, method, source_url}`，`basis` 只能是 `measured` / `predicted` / `heuristic` / `unavailable`。控制台据此上色，读者一眼分清哪是实验值、哪是算法猜的。
- 🗂️ **副作用强制三类分开**：说明书列明 / 不良事件计数 / 机制延伸候选。合并成一个列表是这类工具最常见的误导。
- 🕳️ **失败留白，不留假数**。数据源没给就是 `unavailable`，配上警告和尝试记录。空白是有信息量的，编造没有。
- 🧬 **本体信息按源独立呈现**：ChEBI 结构核验后的父类与作用注释、ClassyFire 层级、MeSH 树号与药理作用、ATC，各带来源；一个源失败不会拿另一个本体代填。

## 数据源

全部为公开 API，无需密钥：

| 图标 | 用途 | 来源 |
|---|---|---|
| 🔬 | 分子标识、属性、3D 构象、相似性 | PubChem PUG-REST / PUG-View |
| 🧪 | 生物活性、机制、靶点 | ChEMBL |
| 📋 | 说明书（SPL） | DailyMed |
| 🧾 | 不良事件、标签 | openFDA |
| 💊 | 药物分类、ATC | RxNorm / RxClass |
| 🧬 | 本体分类 | ChEBI backend、ClassyFire、MeSH |
| 🔗 | 蛋白注释、通路 | UniProt、KEGG |
| 🕸️ | 疾病-靶点证据、显著性不良事件 | OpenTargets |
| 🕸️ | 知识图谱查询 | ARAX（RTX-KG2 公开入口） |
| ⚗️ | 本地化学计算 | RDKit（Crippen logP、Ertl TPSA、ETKDG 构象、MMFF94s 优化、PAINS/Brenk 过滤） |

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

# 回归测试（纯标准库 unittest，不联网）
$env:PYTHONPATH="$PWD\python"
.venv\Scripts\python.exe -m unittest discover -s tests -v

# 完整自检（联网实跑各阶段）
.venv\Scripts\python.exe -m biopredict.selfcheck --run-dir artifacts/aspirin
```

检查的是契约与诚实性，不是科学正确性：证据链接是否真实、副作用是否三类分开、物化值是否都带 basis、3D 载荷索引是否自洽、PDF 是否真的生成、蛋白家族靶点是否被伪装成单一基因、ChEBI/ClassyFire/MeSH 来源是否如实标注。科学正确性靠控制台里逐条可点的来源，自己判断。

官能团库另有独立复查：12 个结构各异的真实药物回归，以及 92 条 SMARTS 逐条探针，全部通过。详见 [docs/REVIEW_LOG.md](docs/REVIEW_LOG.md)。

## 已知局限

- ⏱️ **整条流水线 3–6 分钟，且耗时波动大**（外部 API 抖动，ChEMBL 单次请求实测 2–20 s）。这是**有意的取舍**：不设步骤级超时，宁可慢也不返回「看起来完整、实际缺失」的报告。某次查询失败只会让对应数据项缺失并在控制台标黄警告，不会被静默填充。详见 [docs/ARCHITECTURE.md](docs/ARCHITECTURE.md) 的超时策略。
- ⚠️ **`pka_estimate()` 未区分酚与环烯醇**。华法林这类分子的启发式 pKa 区间会偏（实测 5.0，启发式给 8–10.5）。该值只在「无实测 pKa」时展示且明确标 `heuristic`；有 PubChem 实测值时以实测为准。
- 🧪 **类药性结论是规则性判断**，不代表实际可成药性。
- 🕸️ **ARAX/RTX-KG2 不可用时**，机理链降级为 ChEMBL + OpenTargets 的直接机制记录，不做多跳推断。
- 📊 **FAERS 数据口径**：副作用栏同时保留两个不良事件来源——OpenTargets 基于 FAERS 的统计学显著性筛选结果（`from_opentargets_filtered`）与 openFDA FAERS 的原始报告计数（`from_openfda_raw`），各自带独立免责声明；两组数据口径不同，不可互相比较。
- 🖥️ **控制台渲染有取舍**：`opentargets.indications`（关联证据，非批准适应症，取前 10 条渲染）、`pathways`（UniProt 通路注释）、`arax_diagnosis`（ARAX 降级诊断）已渲染进控制台；完整数据（如全部 20 条适应症）仍在 run.json，下游可直接消费。
- 🇨🇳 **中文名只认本地 275 条字典**，表外请给英文名或 SMILES。

## 环境要求

Python 3.10+、RDKit、reportlab、requests、portalocker、pypdf（自检另需 pymupdf）。Windows 下若要建 venv，注意沙箱可能拒绝写系统临时目录，把 `TEMP`/`TMP` 指到工作区内即可。

## License

[MIT](LICENSE)
