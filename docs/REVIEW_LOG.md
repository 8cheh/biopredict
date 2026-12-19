# 复查与验收记录

本项目每个模块都由独立复查者交叉验证，包括两个「专职挑错」的审稿人。这份记录保留了**发现的问题**与**修复的证据**，因为一个药物分析工具最危险的失败模式不是崩溃，而是「看起来合理但错误」的输出。

## 复查者与分工

| 复查者 | 范围 | 方式 |
|---|---|---|
| 模块负责人自审 | M0/M2/M3 | 各自模块的实跑自测 + 断言 |
| `reviewer-chem` | M1 官能团 SMARTS 库 | **先写预期再跑匹配**（`.tmp/m1_predictions.json` 带 sha256 存证），12 分子回归 + 92 条 SMARTS 逐条探针 |
| `reviewer-report` | M4 知识图谱 / M5 报告 | 独立复核数据源响应、PDF 抽文本、浏览器实测打印与渲染 |
| lead | M1 / M4 / M5 编写者 | 独立复核每条审稿意见的事实依据后才修 |

## 一、被独立复查抓出的问题

### 致命：会让用户得出具体错误结论

| # | 问题 | 证据 | 状态 |
|---|---|---|---|
| 1 | **蛋白家族伪装成单一基因** — 报告写「靶点：PTGS2」，实际 ChEMBL `CHEMBL2094253` 是 `PROTEIN FAMILY`，同时含 PTGS1(P23219)+PTGS2(P35354)。根因 `genes[0]` | 实测 target_components 两个成员 | 已修 |
| 2 | **跨 19 靶点跨物种的假 IC50** — 报告写「PTGS2 IC50 中位数 50000 nM (n=148)」，那 148 条含绵羊 PTGS1/PTGS2、NON-PROTEIN TARGET、物种级 ORGANISM；针对该机制靶点本身只有 **1** 条 | 500 条活性记录按 target 分组得 48 组 | 已修 |
| 3 | **FAERS 标签指向错误数据源** — 用户看到 OpenTargets **显著性筛选**结果，标签写「自发性上报计数/openFDA」。实测 openFDA 原始 top5 是 FATIGUE 39241，与报告内数据完全不同，证明回退分支从未生效 | 两数据源 top5 对比 | 已修 |
| 4 | **打印死代码** — `if (RESOURCES_TABLE) {}` 引用未定义变量，在 `host.appendChild(wrap)` **之前**抛 `ReferenceError`，六个面板建好后从未进 DOM | 浏览器派发 `beforeprint` 数 DOM：0 个 panel | 已修 |
| 5 | **`lactam` SMARTS 回归** — lead 修的版本强制羰基碳再连一个 N（那是环脲），青霉素G/阿莫西林/头孢氨苄/己内酰胺/β-丙内酰胺全部从 1 变 0 | 14 个内酰胺探针 | 已修 |

第 4 条最值得记：`buildPrintView`/`removePrintView`/`bindPrint`/`beforeprint` 监听/`boot()` 调用**代码上全都有**，diff 看起来完全正确。**只看代码会判它已修**——只有实际派发事件、数 DOM 节点才能发现。

### 官能团库：12 个真实药物只有 5 个全对

根因是两个系统性缺陷：

1. **环内羰基整族失效** — 香豆素内酯、尿嘧啶/咖啡因内酰胺、2-吡啶酮、4-喹诺酮全部 0 命中。真正的原因是 **SMARTS 原子符号默认限定脂肪族**：`[OX2H0]` 匹配不上芳香氧，必须写 `[#8;X2]`。
   > 注意：`[CX3]→[#6;X3]` 不是修复点（实测单改仍为 0），`~` 任意键也不是（加不加结果相同）。这是本轮唯一被两次误判的 bug：审稿人第一轮归因 `[CX3]`，lead 归因 `~`，逐因子拆解后才定位到原子符号。
2. **8 条唑类硬编码 `[nH]`** — N 被取代即失效。氟康唑漏掉定义性三唑、塞来昔布漏吡唑、阿托伐他汀漏吡咯。

修完 12/12 通过，含青霉素/阿莫西林/头孢氨苄（内酰胺）。

### 其他已修

| 问题 | 修复 |
|---|---|
| 醚把酯桥氧算成醚 | `[OD2;!$(O[CX3]=[OX1])]` |
| 胺在胍/脒/硫代酰胺/磺酰胺/N-氧化物上误报 | 扩排除子句 |
| 硫醚把亚砜硫算进来 | `[#16X2H0]` |
| 亚砜吞掉砜/磺酰胺/磺酸 | `[#16X3](=[OX1])([#6])[#6]` |
| 硝酸酯永不命中、硝基吃掉硝酸酯 | 互变异构兼容式 |
| 叠氮永不命中 | `[$([N-]=[N+]=[N-]),…]` |
| 硫脲与异硫脲 SMARTS 完全相同 → 后又改反 | 异硫脲改为 `C(=N)` 骨架 |
| `count` 系统性虚高（伊马替尼叔胺 6 vs 实际 2） | `_centre_atom()` 按中心原子计数 |
| `_centre_atom` 在笼状多环上欠计数（金刚烷胺 2 vs 4） | `PURE_CARBON_GROUPS` 白名单用 match_count |
| PDF 里 8 处字面 `<b>` 标签 | `para()` 拆为转义版与 `rich()` 标记版 |
| PDF 封面无 2D 结构（算了 SVG 却从不画） | 改用 RDKit PNG + `RLImage` |
| PDF/HTML 靶点表未跟进 M4 修复 | 家族列 + 活性 + 样本不足提示 |
| `_confidence` 用永不成立的条件（`len(faers) > 20`） | 按 `from_faers_kind` 分支 |
| `maxPhaseForIndication` 字段不存在（全 null） | 改 `maxClinicalStage` |
| ARAX 服务端 traceback 被 `net.py` 吞掉 | 新增 `post_json_ex` 保留错误体 |
| `skip_targets` 拿 `CHEMBLxxxxx` 比对 `"ORGANISM"`，永不命中 | 改按 `target_type` + 机制靶点白名单 |

### 共享层 bug（由 M2 发现）

| 问题 | 证据 | 影响 |
|---|---|---|
| `_eigenvalues_sym` 三处变量用反 | `diag(3,2,1)` 特征值之和 = 5 而非 6（必须等于迹） | 所有形状描述符错 |
| `MMFFGetMoleculeForceField` 缺 `props` | 抛 TypeError 被吞 → 静默降级 UFF | 构象能量错 |
| `_shape_name` 单比值不可分 | 棒状与盘状都判成棒状 | 苯环被判成棒状 |

第一项 lead 曾修错一次（只改公式方向、没查变量绑定，数值「不再是负数」但仍错），由 M2 给出精确根因后才修对。教训：**修 bug 要验证不变量**（特征值和 = 迹）。

## 二、明确「不改」的取舍

| 项 | 理由 |
|---|---|
| M-12 华法林 phenol 归类（环烯醇 pKa 5.0 vs 酚 8–10.5） | 改 `pka_estimate` 归类表是新设计；且仅在无实测 pKa 时生效，已标 `heuristic` |
| S-3 酰肼上 hydrazine 误报 | 影响面窄 |
| S-4 稠环重复触发 | 化学上不算错（每个组成环确实存在） |
| 中文摘要不意译 | 意译必然掺入原文没有的信息，违反「不许编造」铁律。宁可不好读，不可不忠实 |

## 三、最终验收（逐项实测）

| 维度 | 结果 |
|---|---|
| M1 官能团 | 12/12 分子符合预期；青霉素内酰胺命中；`count_basis` 显式标注 |
| 靶点身份 | `gene:""`、`target_type:"PROTEIN FAMILY"`、`is_family:true`、`genes:["PTGS2","PTGS1"]` |
| 活性口径 | 按靶点分组、n=1 带「样本不足」提示、无跨靶点中位数 |
| 机理链 | `Cyclooxygenase（PTGS2 / PTGS1）`，带 `is_family_edge` / `derived_from_model` |
| 副作用三桶 | 12/20/2，**两两交集为空**，`from_faers_kind:"opentargets_filtered"`，disclaimer 随数据切换 |
| ARAX 降级 | traceback 可见（`HTTP 400：…KeyError: 'infores:rtx-kg2'`），非「无数据」 |
| HTML 自包含 | 外部引用仅 3Dmol CDN 一条；断网六步可用、3D 正确降级 |
| PDF | 13 页 / 2192 CJK / **0 tofu** / `<b>` 0 处 / 结构图 1 张 / 无错误标签泄漏 |
| 打印 | **7 个 panel**（6 步 + 来源附录）/ 0 报错 / 无残留 / 对比度 21.0 |
| 反幻觉声明 | 顶部横幅、FAERS disclaimer、预测值算法标注均在 DOM 且可见 |

## 四、环境层面的既有事实

详见 `docs/DATASOURCE_NOTES.md`。关键几条：

- ARAX/RTX-KG2 服务端故障（400 + `KeyError: 'infores:rtx-kg2'`），非本工具缺陷
- wikidata / wikipedia / drugbank / reactome / mychem 在本机不可达
- 中文药名在 PubChem/Cactus 必然失败，靠本地 275 条字典
- DailyMed 的 LOINC 陷阱：`34067-9` 恒为 indications，机制是 `43679-0`

## 五、方法论上的收获

1. **自测会绕开自己的 bug**。lead 用阿司匹林/扑热息痛/布洛芬自测官能团「全对」，但它们的羰基恰好在环外，绕开了芳香环羰基的整族失效。12 个结构各异的分子才暴露问题。
2. **「改了代码」≠「修好了功能」**。打印功能的 diff 完全正确，但一行未定义变量让它整体失效。必须实测行为，不能只读 diff。
3. **修 bug 要验证不变量**。特征值之和必须等于矩阵迹，这条不成立就说明算法坏了，与公式怎么写无关。
4. **数据源的行为要实测，不能凭记忆**。本轮踩过的坑：PUG-View 的 `Value` 是 dict 不是 list、批量属性的 SMILES 键是 `ConnectivitySMILES`、OpenTargets 的字段是 `maximumClinicalStage`、fastsimilarity 阈值语义反直觉。
5. **审稿人会错，自己也会错**。本轮 `[CX3]` 根因被误判两次（审稿人归因 `[CX3]`，lead 归因 `~`），靠逐因子对照实验才定位到原子符号。审稿意见也要独立复核后才知道对不对。
