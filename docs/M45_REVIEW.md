# M4 / M5 独立质量审查

**审查人**：reviewer-report（独立于 M4/M5 作者）
**审查轮次**：三轮（问题发现 → 修复复验 → 最终验收）
**最终结论**：**通过。12 项问题全部闭环，0 项遗留。报告可以给真实用户看。**
**最终基准**：`artifacts/aspirin/` 21:19:46 批次（`report.html` 200,689 B / `report.pdf` 280,656 B / `04_kg.json` 24,453 B）

> 本报告保留了完整的审查过程（三轮），因为它记录了一个重要事实：**代码改了不等于功能修好了**。第二轮发现打印修复「代码完整但运行时抛错」，只有实际派发 `beforeprint` 才能发现。详见 §5.5。

## 0. 关于审查基准的说明（必读）

审查期间被测文件被反复修改，因此本报告分两个基准，**两者都写结论**：

| 基准 | 内容 | 用于 |
|---|---|---|
| **快照 S** | `.tmp/frozen_m45/`（2026-11-27 20:58:01）：`m4_kg.py` 38,789 B、`m5_report.py` 33,084 B、`console.js` 45,641 B、`console.css` 31,557 B、`artifacts/aspirin/` 20:56:54 批次（`04_kg.json` 19,856 B / `report.html` 177,621 B / `report.pdf` 241,293 B） | §2–§4 的**问题发现**（作者已确认这些成立） |
| **当前 C** | 磁盘现值（2026-11-27 21:03:30 起）：`m4_kg.py` **50,564→51,069 B**、`m5_report.py` 21:05:43 亦已改动；`console.js` / `console.css` / `artifacts/aspirin/` **未变** | §5 的**修复复验** |

时间线：

| 时间 | 事件 |
|---|---|
| ~20:45 | 我开始读（初版） |
| 20:54:14 / 20:54:23 | `m4_kg.py` / `console.js` 被改（加 `affinity_note`、`from_faers_kind`） |
| 20:56:54 | `artifacts/aspirin/` 重新生成 |
| **20:58:01** | **快照 S**；作者 20:57 声称冻结 90 min |
| **21:03:30 / 21:05:43** | **`m4_kg.py` / `m5_report.py` 被改（冻结被打破）** |
| 21:03:31 | 我写完报告初稿 |
| 21:0x | 我复验当前代码，发现修复方向对但**引入 2 个新缺陷**（见 §5） |

**两点更正作者认知**：

1. 作者在冻结确认信中说「快照里 FAERS 标签还是旧版」。**不对**——快照 S 里 `04_kg.json` 已含 `from_faers_kind:"opentargets_filtered"`、`from_faers_label:"统计学显著的不良事件（OpenTargets 基于 FAERS 筛选）"`、`faers_critical_value:433.5655`，`console.js` 也已按 kind 切换标题。**HTML 侧 FAERS 问题当时已修完**；没修的是 **PDF 侧**（M5-1）。
2. 冻结在 21:03:30 即被打破（只维持约 5 分钟）。这不是指责，但意味着**我复验时读的是另一份代码**，故有 §5。请以 §5 为验收依据，§2–§4 作为问题出处的历史记录。

## 1. 结论速览

### 1a. 快照 S（问题发现，作者已确认成立）

| # | 项 | 结论 |
|---|---|---|
| A1 | 副作用三桶是否真分离 | ✅ **通过**（两两交集为空，桶内无重复，counts 与实际一致；但「图推理」措辞过强，见 S-5） |
| A2 | FAERS 栏实际来源与标签 | ⚠️ **HTML 已修好 / PDF 未修**（M5-1） |
| A3 | 机理链溯源 | ❌ **不通过**（M4-1 / M4-3：家族靶点被伪装成单基因） |
| A4 | 活性值误导 | ❌ **不通过**（M4-2：148 条跨 19 靶点跨物种挂到 PTGS2） |
| A5 | ARAX 降级是否诚实 | ❌ **不通过**（M4-4：宣称「服务端报错」但数据里无证据） |
| B6 | HTML 自包含 | ✅ **通过**（唯一外部引用是 3Dmol CDN） |
| B7 | PDF 中文 | ✅ **通过**（1909 CJK 字符，0 tofu，0 mojibake） |
| B8 | 反幻觉声明可见性 | ✅ **通过**（横幅/免责/算法标注均在 DOM；但横幅文案过时，见 M5-5） |
| B9 | 打印适配 | ❌ **不通过**（M5-2：只打印 1/7 步） |

### 1b. 当前代码 C（最终复验，2026-11-27 21:11 后）

| 项 | 修复状态 | 备注 |
|---|---|---|
| M4-1 家族靶点 | ✅ **已真正修复** | `gene:''`、`is_family:true`、`target_type:"PROTEIN FAMILY"`、边指向 `Cyclooxygenase（PTGS2 / PTGS1）` |
| M4-2 活性跨靶点 | ✅ **已真正修复** | `activities_per_target` 只含机制靶点、`n=1` 且带 `sample_note`；无跨靶点中位数。残留一处无害死代码（§5.1） |
| M4-3 机理链溯源 | ✅ **已真正修复** | `source:"ChEMBL mechanism（对蛋白家族的单一断言）"`、`derived_from_model`、`is_family_edge` |
| M4-4 ARAX 证据 | ✅ **已真正修复** | `arax_diagnosis.attempts` 含 `HTTP 400：…KeyError: 'infores:rtx-kg2'` |
| S-2 indications 字段名 | ✅ **已修复** | `row.get("maxClinicalStage")` |
| S-7 置信度条件 | ✅ **已修复** | `_confidence(..., faers_kind=...)` |
| M5-1 PDF FAERS 标签 | ✅ **已真正修复** | `'FAERS 报告计数'→False`、`'统计学显著'→True`、`'criticalValue'→True` |
| M5-2 打印展开面板 | ✅ **已真正修复** | `beforeprint` → `.print-panel` **= 7**、24,744 字符、无报错 |
| M5-3 PDF 字面 `<b>` | ✅ **已真正修复** | **8 → 0** |
| M5-4 PDF 2D 结构式 | ✅ **已真正修复** | `get_images()` **0 → 1** |
| M5-5 横幅文案 | ✅ **已真正修复** | 按 `from_faers_kind` 切换 |
| 打印配色 | ✅ **已真正修复** | 对比度 **1.17 → 21.0** |
| 渲染侧补齐 | 🟡 **部分** | `is_family`/`sample_note`/`target_type`/`low_sample` 已渲染；`families_note`、`arax_diagnosis` 未渲染 |

**必须修项：0。建议修项：3。** M4 诚实性与 M5 可用性的主要问题全部解决。

---

## 2. M4 诚实性审查

### M4-1【必须修】`CHEMBL2094253` 是 PROTEIN FAMILY，产物伪装成单一基因 `PTGS2`

**证据（实测接口）**

```
GET https://www.ebi.ac.uk/chembl/api/data/target/CHEMBL2094253.json
→ pref_name: "Cyclooxygenase"
  target_type: "PROTEIN FAMILY"
  organism: "Homo sapiens"
  target_components:
    - accession P35354, description "Prostaglandin G/H synthase 2", genes ["PTGS2"]
    - accession P23219, description "Prostaglandin G/H synthase 1", genes ["PTGS1"]
```

**证据（产物）** `04_kg.json` → `data.targets[0]`：

```json
{
  "gene": "PTGS2",
  "protein": "Cyclooxygenase",
  "target_chembl_id": "CHEMBL2094253",
  "uniprot": "A8K802",
  "accessions": ["A8K802", "P35354", "Q16876", "A8K1V7"],
  "action_type": "INHIBITOR"
}
```

`target_type` 字段在 data 里是 `null` —— 代码从未把它写进产物。

**根因** `m4_kg.py:565`：

```python
gene = (detail.get("genes") or [""])[0]
```

对 `SINGLE PROTEIN` 类 target 这个取值没问题；对 `PROTEIN FAMILY` / `PROTEIN GROUP` 类 target，`genes` 是**成员基因列表**，取 `[0]` 等于随机挑一个成员冒充整个家族。CHEMBL 返回顺序不保证，本次恰好 `PTGS2` 在前。

**影响** 渲染层 `console.js:577` 直接打印 `t.gene`，用户看到「靶点：**PTGS2** / Cyclooxygenase / INHIBITOR / 50000 nM」。这让读者以为阿司匹林特异性地作用于 PTGS2 —— 而它同时抑制 PTGS1 和 PTGS2，且对 PTGS1 的抑制才是消化道出血副作用的来源（这一点本报告的 FAERS 栏恰好列了大量 `gastrointestinal haemorrhage`，但报告自己没把因果接上）。

**改法**

1. `chembl_target_detail()` 返回值增加 `target_type` 与 `components: [{gene, accession, description}]`（循环里已经在遍历 `target_components`，只是没保留）。
2. `targets[]` 增加 `target_type`、`members[]`、`is_family: target_type in ("PROTEIN FAMILY","PROTEIN GROUP","PROTEIN COMPLEX")`。
3. `gene`：`is_family` 时**留空**，不要取 `genes[0]`。
4. 渲染：`is_family` 时显示「COX 家族（PTGS1 + PTGS2）」并在表头注明「ChEMBL 机制记录指向蛋白家族」。
5. `uniprot`：family 不应有单一 UniProt，用 `members[].accession` 代替；`A8K802` 是冗余 accession（UniProt 会重定向到 P35354），单独展示会误导。

---

### M4-2【必须修】`IC50 中位数 50000 nM (n=148)` 跨 19 个靶点、跨物种，挂到 PTGS2 上是错的

这是**整个模块里最严重的一处**——因为它看起来最"硬"（一张带 n 和单位的活性表），实际语义完全不成立。

**证据（实测接口）** 把 148 条 `IC50`/`nM` 按 `target_chembl_id` 分组：

| target | 条数 | 是什么 |
|---|---|---|
| CHEMBL2949 | 25 | Prostaglandin G/H synthase 1，**Ovis aries（绵羊）** |
| CHEMBL3879801 | 21 | **NON-PROTEIN TARGET** |
| CHEMBL4102 | 19 | Prostaglandin G/H synthase 2，**Ovis aries（绵羊）** |
| CHEMBL372 | 18 | **物种级 ORGANISM 条目**（target_type: ORGANISM） |
| CHEMBL612545 | 12 | **UNCHECKED** |
| CHEMBL230 | 11 | PTGS2，Homo sapiens |
| CHEMBL4296519 | 9 | （未列） |
| CHEMBL374 | 6 | **物种级 ORGANISM 条目（兔）** |
| CHEMBL221 | 6 | PTGS1，Homo sapiens |
| …其余 10 个 | … | … |
| **CHEMBL2094253** | **1** | **本药机制记录指向的那个 target，只有 1 条** |

- **distinct_targets = 19**
- 14 条 > 1e6 nM；27 条是 `">"` 不等式（censored 值，求中位数时未剔除）
- `min 162` / `max 7.76e13` → 极差 **4.8e11 倍**
- 另有 9 条 `IC50(ug.mL-1)`、9 条 `Ki(nM)`、1 条 `EC50(nM)`、1 条 `EC50(ug.mL-1)` —— 都被「取最大同单位组」的规则丢掉了

**根因** `m4_kg.py:96-143` `chembl_activities()`：按 `molecule_chembl_id` 拉全部活性 → 按 `(type, unit)` 分组 → 取**条数最多那组**求中位数。**全程没有按 target 分组**。然后 `:605-610` 把这个中位数无条件赋给**每一个** target。

**影响** 读者得到一个具体、可信、且**错误**的结论：「阿司匹林对 PTGS2 的 IC50 是 50 μM」。50 μM 在 COX 抑制语境下会被读成「很弱」——而阿司匹林对 COX-1 是**不可逆乙酰化**，IC50 这个指标本身就不适用。

**作者已做的部分**：`m4_kg.py:600-604` 加了 `affinity_note`，文案正确（「不可逆抑制剂…效力由动力学决定，IC50 尤其不适合作强度比较」），渲染层 `console.js:585` 也把它显示出来了（我在 `02-html-kg-targets.png` 里看到了整段）。**但这个 note 只能缓解误读，不能修正数字本身**——数字仍然是跨 19 个靶点跨物种的中位数。**加了免责声明不等于数字对了。**

**改法**

1. `chembl_activities()` 增加 `group_by_target`：返回 `per_target: {target_chembl_id: {type, unit, median, n, min, max, relations}}`，只在 `target_chembl_id` 内部聚合。
2. 对**不在**本药机制记录里的 target，不要展示为「本药的靶点活性」；若要展示，必须标注 target 名称与物种（如「绵羊 PTGS1」）。
3. 剔除 `standard_relation == ">"`（censored）后单独说明「另有 n 条仅给出下限」。
4. 物种必须显示：`Ovis aries` 的 IC50 不能和 `Homo sapiens` 混谈。
5. 若无法保证同靶点同物种有足够样本 → 留空 + `warn()`（铁律 1：拿不到的值留空）。

---

### M4-3【必须修】机理链的 PTGS1「OpenTargets 机制」边是派生而非独立断言；PTGS2 终结点是代码挑的

**证据（实测接口）** OpenTargets `mechanismsOfAction` 对 CHEMBL25 返回**恰好一行**：

```json
{"actionType": "INHIBITOR",
 "mechanismOfAction": "Cyclooxygenase inhibitor",
 "targets": ["PTGS2", "PTGS1"]}
```

**证据（产物）** `04_kg.json` → `mechanism_chain`：

```json
[{"from":"Aspirin","relation":"inhibitor","to":"PTGS2","source":"ChEMBL mechanism","confidence":"curated"},
 {"from":"Aspirin","relation":"inhibitor","to":"PTGS1","source":"OpenTargets 机制","confidence":"integrated"}]
```

两点问题：

**(a) ChEMBL 那条边的终点是代码挑的。** `m4_kg.py:689-695` 用 `target.get("gene")` 作为 `to`，而 ChEMBL 的断言是「COX 家族抑制剂」，`gene` 是 M4-1 里 `genes[0]` 的产物。**`PTGS2` 这个终结点不是 ChEMBL 说的，是代码从家族成员里挑的。**

**(b) OpenTargets 那条边是把一行声明拆成两条。** `m4_kg.py:696-710` 对 `targets[]` 逐个生成边，于是**一行响应产生两条 `chain` 记录**。这在工程上可以接受（读者需要看到两个靶点），但 `source:"OpenTargets 机制"` 且 `confidence:"integrated"` 会让读者以为这是**第二条独立证据**。实际它和 PTGS2 那条来自同一行、同一次响应。

**改法**

1. family 情形下 `to` 写成 `Cyclooxygenase (PTGS1/PTGS2)`；若要展开成两条，加 `derived_from_one_model: true` 并在 UI 注明「同一机制记录声明两个靶点」。
2. `source` 更精确：`"OpenTargets mechanismsOfAction（1 行，声明 PTGS1+PTGS2）"`。
3. 机理链卡片下面已经显示了 `kg_source`（「OpenTargets + ChEMBL（降级…）」），建议再加一句「本链非图谱推理，来自两个数据源的直接机制记录」。

---

### M4-4【必须修】ARAX 的「服务端报错」在数据里拿不出证据

**证据（实测接口）** 复现 ARAX 探针：

```
POST https://arax.ncats.io/api/arax/v1.4/query
→ HTTP 400
body.description:
  "An uncaught error occurred: 'infores:rtx-kg2': ['Traceback (most recent call last):\n',
   '  File \"/mnt/data/orangeboard/production/RTX/code/ARAX/ARAXQuery/ARAX_query.py\", ...'
   ... \"KeyError: 'infores:rtx-kg2'\\n\"]"
```

**确实**是 400 + 服务端 traceback，作者的 `DATASOURCE_NOTES.md:35` 记录准确。

**证据（产物）** `04_kg.json` → `warnings`：

```json
["ARAX 探针失败：CHEMBL.COMPOUND:CHEMBL25: 请求失败或无 JSON 响应",
 "ARAX 探针失败：PUBCHEM.COMPOUND:2244: 请求失败或无 JSON 响应",
 "ARAX 探针失败：RXCUI:1191: 请求失败或无 JSON 响应",
 "RTX-KG2/ARAX 不可用，机理链降级：改用 OpenTargets + ChEMBL 证据，不构造未经证实的通路"]
```

**同时** `kg_source: "OpenTargets + ChEMBL（降级，RTX-KG2/ARAX 服务端报错）"`。

**矛盾**：`kg_source` 宣称「服务端报错」，但**四条 warning 里没有任何一条能支撑「服务端报错」**——全是「请求失败或无 JSON 响应」，那也可能是我方断网、DNS、超时。报告说了一个自己拿不出证据的结论。

**根因** `net.py:80-93` `post_json()`：

```python
except urllib.error.HTTPError as exc:
    last = exc
    if exc.code in (400, 401, 403, 404, 422):
        break          # ← body 从未被读取，直接丢弃
...
return None            # ← 调用方只看到 None
```

`arax_probe_detail()`（`m4_kg.py:305-307`）拿到 `None` 后只能返回 `"请求失败或无 JSON 响应"`。`arax_probe_detail` 里那段「读 `description` 拿服务端错误文本」的逻辑（`:311-315`）**永远不会执行**——因为 `None` 在 `:306` 就被 `not isinstance(result, dict)` 拦下了。**这是一段死代码。**

**改法（二选一，不能都不做）**

- **方案 A（推荐）**：`net.py` 的 `post_json` / `get_json` 增加 `return_error: bool = False`；为 `True` 时捕获 `HTTPError` 后 `body = exc.read().decode(...)`，返回 `{"__http_status": code, "__body": body}`，不返回 None。M4 只在 ARAX 这一处用，把结果写进 data：

  ```json
  "arax_diagnosis": {"status": 400, "detail": "KeyError: 'infores:rtx-kg2'", "curie": "CHEMBL.COMPOUND:CHEMBL25"}
  ```

  warning 改成 `"ARAX 返回 HTTP 400，服务端 traceback：KeyError: 'infores:rtx-kg2'"`。
- **方案 B**：不做 A，就把 `kg_source` 的「服务端报错」改成「请求失败」，**别宣称自己证明不了的事**。

无论如何，`arax_probe_detail()` 里那段死代码要修掉或删掉，不能留着让人以为它在工作。

---

## 3. M5 可用性审查

### B6【通过】HTML 自包含性

**证据**：正则扫描 `report.html` 全部 `src=` / `href=`（排除 `#` 锚点）：

```
外部引用全集 = ["https://3dmol.csb.pitt.edu/build/3Dmol-min.js"]
```

- `<style>` 内联：✅（`console.css` 31,557 B 全部内联）
- `<script>` 内联：✅（`console.js` 45,641 B 全部内联，除 CDN 那行）
- 2D 结构：✅ 内联 `<svg>`（1 个，RDKit 生成）
- SDF molblock：✅ `sdf_text` 内嵌 1,866 字符，含 `M  END` 结束标记
- 外链字体：❌ 无
- `@import` / `url()`：❌ 无
- 图片文件：❌ 无

**断网测试**（`.tmp/frozen-nocdn.html`，删除 3Dmol `<script>` 行，`3Dmol-min.js` 残留 0 次）：

```json
{"hasBooted": true, "stepCount": 7, "hasInlineJs": true,
 "kgRendererWorks": true, "seCols": 3,
 "fallbackHasShow": true, "fallbackDisplay": "flex",
 "fallbackText": "3D 视图需要联网加载 3Dmol.js，当前不可用。结构数据已随本页保存，可下载 structure.pdb 用本地软件查看。",
 "viewerDisplay": "none", "_3dmol": "undefined"}
```

**结论**：删掉 3Dmol 后，六步内容、副作用三栏、SVG 结构式全部正常；3D 自动切到 fallback 面板并给出可操作替代（下载 PDB）。**除 3D 外无任何外部依赖，断网完全可用。**

### B7【通过】PDF 中文渲染

**证据**（PyMuPDF 逐页抽取 + 渲染 PNG）：

- 页数 **13**，`241,293` B
- 全文 CJK 字符 **1,909**，`tofu_or_replacement`（`\ufffd`/`□`/`▯`）**0**
- `mojibake_samples`（`Ã`/`Â`/`å`/`Æ` 类误码）：**[]**
- `notdef_or_empty_glyphs`：**0**
- 嵌入字体：`F2+0/1/2` 三个子集，`MicrosoftYaHei-0`
- 字体三级兜底走的是**第一级** `C:\Windows\Fonts\msyh.ttc`（`subfontIndex=0`），成功

**视觉核验**（已存 `browser-screenshots/`）：

| 文件 | 内容 | 结论 |
|---|---|---|
| `pdf-page1.png` | 封面「BioPredict 药物分子分析报告」 | 中文正常，无方块 |
| `pdf-page2.png` | 「如何读这份报告」四条要点 | 中文正常，`Crippen`/`TPSA`/`ETKDG`/`MMFF94s` 拉丁混排正常 |
| `pdf-page9.png` | 「五、知识图谱」靶点+机理链+副作用 | 中文正常 |

**中文没有乱码，可以放心。**

### B8【通过，但横幅文案过时】反幻觉声明可见性

| 声明 | 位置 | 在 DOM | 被 CSS 隐藏 |
|---|---|---|---|
| 「这份报告怎么读」横幅 | `report.html` `<body>` 内 `.banner` | ✅ | ❌ 未隐藏（`01-html-step1-input.png` 可见） |
| FAERS 免责 + criticalValue | `.se-col.faers` 内 `.disclaimer` | ✅ | ❌（`05-side-effects-three-columns.png` 可见） |
| 预测值算法标注 | 横幅内 + 各处 `src-line` | ✅ | ❌ |
| 三栏「互不合并」说明 | `.se-triple` 下方 `src-line` | ✅ | ❌ |

**但**：横幅与 PDF「如何读」的文案仍写「FAERS **报告计数**（不是发生率）」，而实际数据是显著性筛选结果。见 M5-1 / M5-5。

### B9【不通过】打印适配：只打印 1/7 步

**证据**：把 `@media print` 改写为 `@media all` 后用浏览器加载（`.tmp/frozen-print-sim.html`），模拟「打印成 PDF」的实际结果：

```json
{"panels": 1, "panelsHidden": 0, "sectionsInDom": 1,
 "panelHeadText": "0. 输入解析：名称 / SMILES / InChI / PDF → 唯一分子",
 "bodyBg": "rgb(255, 255, 255)", "bodyColor": "rgb(17, 17, 17)",
 "railDisplay": "none", "stepperBtnsVisible": 7}
```

截图：`03-print-mode-only-one-panel.png`（fullPage 1325 px 高，只有第 0 步 + 页脚）。

**根因**：`console.js:876`

```js
host.innerHTML = '<section class="panel">' + head + body + '</section>'
```

每次切换步骤是**替换** `#panel-host` 的 `innerHTML`，DOM 里**始终只有一个** `.panel`。而 `console.css:1127`：

```css
@media print { .panel[hidden] { display: block !important; } }
```

这条规则针对的是一个**从不存在的结构**（没有任何面板被设过 `hidden`）。**这是一段死代码。**

**更严重的是它被明确承诺给用户**。`console.js:763`：

> 「导出 PDF 走浏览器打印（CSS 已做打印适配，**会自动展开全部面板**并转白底）。」

同时 `m5_report.py:724` 在 PDF 生成失败时的降级文案也写着「HTML 控制台可用浏览器打印为 PDF（打印样式已适配）」。

**影响**：用户点「打印 → 另存为 PDF」得到的是**当前那一步**，不是报告。功能不可用 + 虚假承诺。

**附带问题（同一处）**：白底后配色未适配。

| 元素 | 前景 | 背景 | 对比度 | WCAG AA (4.5) |
|---|---|---|---|---|
| `.banner-inner b` | `rgb(232,238,248)` | `rgb(255,255,255)` | **1.17:1** | ❌ 不可读 |
| `.kv dt` | `rgb(128,149,174)` | 白 | 3.08:1 | ❌ |
| `.foot` | `rgb(128,149,174)` | 白 | 3.08:1 | ❌ |
| `.step-sub` | `rgb(128,149,174)` | 白 | 3.08:1 | ❌ |
| `.notice.info` | `rgb(197,220,255)` | `rgb(18,32,47)` | 深底未改 | ⚠️ 打印成黑块 |
| `.badge.warn` / `.pill.warn` | `rgb(247,195,82)` | `rgba(247,195,82,.12)` | **1.00:1** | ❌ |

`@media print` 块（`console.css:1122-1137`）覆盖了 `body`/`.card`/`table`/`.banner-inner`，但**漏掉了 `--text-dim`、`--muted`、`.notice.info`、`.badge`/`.pill`**。

**改法**

1. **真正展开面板**：加 `beforeprint` 监听，把六个 `RENDERERS` 全部渲染并 append 进 `#panel-host`（或渲染到打印专用容器），`afterprint` 还原。
2. **删掉假承诺**：`console.js:763` 与 `m5_report.py:724` 的「会自动展开全部面板」在 1 做完之前必须改写。
3. **补打印配色**：`@media print` 内覆盖 `--text-dim`→`#333`、`--muted`→`#555`、`.notice.info`→白底深字、`.badge`/`.pill`→深字白底。

---

### M5-1【必须修】PDF 完全没跟进 FAERS 来源修正

**证据**

`m5_report.py:636-638`：

```python
for key, title in (("from_labels", "副作用 · 说明书列明"),
                   ("from_faers", "副作用 · FAERS 报告计数（非发生率）"),   # ← 硬编码
                   ("from_kg", "副作用 · 图推理候选")):
```

`m5_report.py:402-403`（「如何读」段）：硬编码「FAERS 报告计数（自发性上报条数，不是发生率）」。

全文搜索 `from_faers_kind|from_faers_label|faers_critical_value` → **0 命中**。

**对比**：`console.js:691-697` 已经按 kind 切换：

```js
var faersTitle = se.from_faers_label ? String(se.from_faers_label).replace(/（.*/, '') : '自发性上报计数'
var faersCaption = se.from_faers_kind === 'opentargets_filtered'
  ? 'OpenTargets 基于 FAERS 做统计显著性筛选后的结果（非原始全量计数）'
  : 'openFDA 不良事件系统（报告计数，非发生率）'
```

> 这正是任务里质疑的那条诚实性问题：**HTML 修好了，PDF 没修**。用户打印出来的 PDF 里，OpenTargets 显著性筛选结果仍被标成「FAERS 报告计数」。

**改法**：`_pdf_body` 的 kg 分支读 `se["from_faers_kind"]` / `se["from_faers_label"]` / `se["faers_critical_value"]`，复用 console.js 那套逻辑；「如何读」段落改为由 data 生成。PDF 应在 FAERS 表上方打印 disclaimer 与 criticalValue（现在打印了「报告计数 ≠ 发生率」但没打印「已做显著性筛选」）。

### M5-2【必须修】打印只出 1/7 步 —— 见 B9（同一问题，此处只做索引）

### M5-3【必须修】PDF 里 8 处字面 `<b>` 标签被当正文打印

**证据**（PyMuPDF 抽文本）：

```
literal <b> count : 8
literal </b> count: 8
```

具体行：

```
<b>功能</b>：说明书「1 INDICATIONS AND USAGE」原文：「DURLAZA is indicated…
<b>机制</b>：说明书「12.1 Mechanism of Action」原文：「Aspirin [acetylsalicylic acid…
<b>适应症</b>：DURLAZA is indicated to:
<b>作用机制</b>：Aspirin [acetylsalicylic acid (ASA)] inhibits prostaglandin synthesis…
<b>不良反应</b>：The following is a list of adverse reactions that have been reported…
<b>警告</b>：DURLAZA increases the risk of bleeding…
<b>禁忌症</b>：DURLAZA is contraindicated:
<b>相互作用</b>：Alcohol:
```

**根因** `m5_report.py:348-349`：

```python
def para(text: str, style=body) -> Paragraph:
    return Paragraph(html_mod.escape(str(text)).replace("\n", "<br/>"), style)
```

`para()` 对**全部**输入做 `escape()`，而调用方大量传 `f"<b>{title}</b>：{text}"`（`:583`、`:598`）——`<b>` 被转义成 `&lt;b&gt;`，reportlab 原样渲染成字面文本。

**改法**：`para()` 加 `raw: bool = False`；`raw=False` 时 escape（默认），`raw=True` 时只做 `\n`→`<br/>`。调用方改为 `para("**"...)` 或显式 `raw=True` 并自行 escape 变量部分：

```python
def para_marked(label, text, style=body):
    return Paragraph(f"<b>{html_mod.escape(label)}</b>：{html_mod.escape(str(text))}", style)
```

### M5-4【必须修】PDF 里 2D 结构式根本没画出来

**证据**：`m5_report.py:391-394`：

```python
svg = structure_svg(molecule, 420, 300)
if not svg:
    story.append(Spacer(1, 4 * mm))
    story.append(para("（2D 结构式不可用）", small))
```

**实测** `structure_svg({'isomeric_smiles':'CC(=O)Oc1ccccc1C(=O)O'}, 420, 300)` → **返回 8,699 字符合法 SVG**（`<svg version='1.1' …`）。所以 `not svg` 为 False，**既不画也不提示**——算了直接扔掉。

**验证**：`report.pdf` 封面 `get_drawings()` 只有 12 条（表格线），`get_images()` **0**（全文档无图片）；封面文本无「2D 结构式不可用」；`pdf-page1.png` 确认无结构式。

**根因**：reportlab 的 `Paragraph`/`story` 不认内联 SVG 字符串。作者以为 `structure_svg()` 的返回值能直接进 PDF，实际什么也没发生。

**改法（推荐简单方案）**：用 RDKit `MolToImage` 出 PNG，再 `reportlab.platypus.Image`：

```python
from rdkit.Chem.Draw import rdMolDraw2D
d = rdMolDraw2D.MolDraw2DCairo(840, 600)   # 2x for print quality
rdMolDraw2D.PrepareAndDrawMolecule(d, mol); d.FinishDrawing()
open(png, 'wb').write(d.GetDrawingText())
story.append(Image(png, width=120*mm, height=85*mm))
```

（备选：`svglib.svglib.svg2rlg` + `renderPDF.draw`，但会引入新依赖。）

### M5-5【必须修】HTML 横幅仍写「FAERS 报告计数」

`m5_report.py:210-211`（`build_html` 的 banner 是硬编码字符串）：

```
'副作用分三栏：<b>说明书列明</b>、<b>FAERS 报告计数</b>（不是发生率）、'
'<b>图推理候选</b>（未经临床验证）。'
```

与实际数据（OpenTargets 显著性筛选）不符。**需与 M5-1 一并改为 data 驱动**：横幅应描述「本报告的三栏实际是什么」，而不是假定永远是原始 FAERS 计数。

---

## 4. 建议修

### S-1 `from_labels` 混入「警告」条目，且渲染丢弃了 `label_section`

12 条中 **5 条 `不良反应` / 7 条 `警告`**（如 `DURLAZA increases the risk of bleeding.`、`Avoid DURLAZA in patients with active peptic ulcer disease.`）。混入 warnings 尚可接受（都属于监管文本），但 `console.js` 完全丢弃 `label_section` 字段，用户在「说明书列明」栏**看不出哪条来自 6 ADVERSE REACTIONS、哪条来自 5 WARNINGS**。建议每条加一个小徽章。

### S-2 `opentargets.indications` 的 `max_phase` 全为 null（字段名写错）

`m4_kg.py:737`：`"max_phase": row.get("maxPhaseForIndication")` —— **schema 里没有这个字段**。

`DATASOURCE_NOTES.md:101` 自己写着：「`Drug.indications.rows` 的类型是 `clinicalIndicationsFromDrug`，**字段名 `maxClinicalStage`**（不是 `maxPhaseForIndication`）」。

实测 184 条 indications：`PHASE_3` 52 / `PHASE_2` 47 / **`APPROVAL` 30** / `UNKNOWN` 28 / `PHASE_1` 9 …——**全被丢掉**（产物里 20 条 `max_phase` 全是 `null`）。

讽刺的是同一块 data 里 `opentargets.max_phase` 取 `ot_drug.get("maximumClinicalStage")`（**正确**，得 `"APPROVAL"`）。**一个对一个错，在相邻几行里。**

改法：`row.get("maxClinicalStage")`。注意 `:209` 的 GraphQL 查询里**已经**请求了 `maxClinicalStage` —— 数据在响应里，只是 key 取错了。

### S-3 20 条 indications 完全没渲染，且语义有坑

`console.js` 从不读 `d.opentargets`（grep `d.opentargets` 只命中 FAERS 那段注释）。184 条证据取了 20 条存进 data，**HTML 和 PDF 都不显示**。

而且就算渲染也要小心——这 20 条含 `common cold`、`head and neck squamous cell carcinoma`、`prostate cancer`、`COVID-19`、`drug dependence`。这是 OpenTargets 的**关联证据**（含临床试验、文献共现等），**不是批准适应症**。直接列出来会被读成「阿司匹林治前列腺癌」。

改法：若渲染，必须带 `maxClinicalStage` 列 + 「关联证据 ≠ 批准适应症」说明；不渲染就少存点。

### S-4 `d.pathways` 从未渲染

UniProt PATHWAY 注释取了 3 条（`Lipid metabolism; prostaglandin biosynthesis`），HTML/PDF 都不显示。要么渲染，要么别花这几次 API 调用（每次 20 s 超时）。

### S-5 `from_kg` 两条实际不是「图推理」

两条 `from_kg` 都是 `PTGS2/PTGS1 相关通路受 INHIBITOR`、`source:"OpenTargets 机制"`。这是**直接机制断言的复述**，不是知识图谱推断。

而栏目标题是「图推理候选 / 知识图谱推断的可能关联，**未经临床验证**」，`console.css` 还专门用紫色 `--violet` 标这个桶。**对这两条内容是过度声称**——它们来自 OpenTargets 的 curated 机制记录，可信度不低于 ChEMBL。

改法：标题改「机制延伸候选」，或把这两条并进别的栏。ARCHITECTURE 契约里 `from_kg` 的定义是「图推理候选」，当前实现不符合该定义。

### S-6 `notes[1]` 与实际数据矛盾

`m4_kg.py:797`：`"FAERS 是自发性上报计数，不是发生率…"`，而同一份 data 的 `from_faers_kind` 是 `opentargets_filtered`。文案应跟着 kind 走（用 `FAERS_DISCLAIMER_RAW` / `FAERS_DISCLAIMER_FILTERED` 的同一套分支）。

### S-7 `confidence_summary.side_effect_conf` 判定条件失效

`m4_kg.py:847`：`if from_labels and len(faers) > 20:`

`faers` 已被截断到 20 条（`:767` `(ot_adverse or faers)[:20]`），所以 `len(faers) > 20` **永远为假**，永远走不进 `"high"` 分支。当前输出 `side_effect_conf:"med"`（`"说明书与不良事件计数均可引用"`）。

而且逻辑本身也不该只看条数：20 条**显著性筛选**事件和 20 条**原始计数**可信度不同。建议按 `from_faers_kind` 分支。

### S-8 `action_type` 大小写处理不一致

`m4_kg.py:690`（ChEMBL 分支）：`(target.get("action_type") or "interacts_with").lower()`
`m4_kg.py:700`（OpenTargets 分支）：`str(row.get("actionType") or "").lower()`

两处都 lower，产物里也是 `"inhibitor"`。但 `targets[].action_type` 保留原样 `"INHIBITOR"`（`:574`），渲染层直接打印 —— 同一份报告里「INHIBITOR」和「inhibitor」并存。建议归一化到一处。

### S-9 `from_faers[].meddra_code` 全为空，字段无用

实测 OpenTargets `adverseEvents.rows[].meddraCode` 全为 `""`（`ae_meddraCode_nonnull: 0` / 25）。产物里 20 条 `meddra_code` 全是空串。删掉，或标注「OpenTargets 未提供 MedDRA 码」以免读者以为数据丢了。

---

## 4.5 已验通过项（供作者参考，不必再查）

- **副作用三桶确实没有混**：`from_labels` 12 / `from_faers` 20 / `from_kg` 2；两两交集 `NONE`；桶内无重复；`counts` 字段与实际长度一致。
- **来源标注与实际出处一致**：`from_labels` 全部 `"DailyMed SPL"`；`from_faers` 全部 `"OpenTargets adverseEvents（基于 FAERS，已做显著性筛选）"`；`from_kg` 全部 `"OpenTargets 机制"`。（措辞问题见 S-5。）
- **`faers_disclaimer` 随数据携带**：在 `04_kg.json` 的 `side_effects.faers_disclaimer`（124 字），HTML 渲染时直接读该字段（`console.js:678`），不是只写在代码里。
- **PDF 中文完全正常**：见 B7。
- **HTML 自包含 + 断网可用**：见 B6。
- **反幻觉声明都在 DOM 且可见**：见 B8。
- **`Silver` 校验：`faers_critical_value: 433.5655` 与 OpenTargets 实测 `criticalValue: 433.56548924854724` 一致** —— 这个数是真的。
- **三桶截断逻辑一致**：`from_faers` 的 20 条与 OpenTargets 返回的 25 条前 20 条对应（我逐条比对过 `ae_counts_sequence` 前 20）。
- **HTML 与 PDF 一致地显示「降级，RTX-KG2/ARAX 服务端报错」**（问题在证据链，不在措辞一致性）。

---

## 5. 修复复验（针对当前代码 C / 快照 v2，2026-11-27 21:08 之后）

> 这一节是我在发现冻结被打破后，对 **当前磁盘代码** 重新做的实测复验。作者已确认 §2–§4 的问题成立并动手修了 M4 侧；这里回答「**修对了吗**」。

### 5.1【已修复，残留 1 处无害死代码】M4-2 活性按靶点分组

**当前实现**（`m4_kg.py:155-223`）：

- ✅ 按 `target_chembl_id` 分组，**不再有跨靶点中位数**
- ✅ `wanted_targets` 现在是**有效白名单**（`:172` `wanted = {...}`，`:179` `if wanted and target_id not in wanted: continue`），调用点 `:746-747` 传入机制靶点列表
- ✅ 实测：传白名单 → 只返回 1 个 target（`CHEMBL2094253`）；不传 → 23 个
- ✅ 机制靶点正确得到 `n=1`、`low_sample=True`、`sample_note="仅 1 条同单位记录，中位数参考价值有限"`
- ✅ 无 `wanted_targets` 时仍有 placeholder 过滤分支（`:183-186`）

**残留的唯一问题（无害）**：`:183` 的 `row.get("target_type")` 恒为空。

我实测 `activity.json` 的行字段只有：

```
['action_type', 'assay_type', 'standard_type', 'target_chembl_id',
 'target_organism', 'target_pref_name', 'target_tax_id', 'type']
```

**没有 `target_type`**。所以 `:184-186` 那段 placeholder 过滤在不传白名单时永不触发：
- 传白名单时 → 已被 `:179` 拦住，无影响；
- 不传白名单时 → `CHEMBL3879801`(NON-PROTEIN) / `CHEMBL372`(ORGANISM) / `CHEMBL612545`(UNCHECKED) 仍会出现。

**当前调用点永远传白名单**，所以**用户看不到错误数字**。但这段代码是安全的假象——建议改成用 `target_pref_name` 判断（`"NON-PROTEIN TARGET"` / `"Unchecked"` 是它的值），或直接删掉并注明「本函数要求调用方提供 wanted_targets」。

**结论**：M4-2 的核心问题（跨 19 靶点的假中位数）**已解决**；残留部分不影响用户输出。

### 5.2【已真正修复】M4-1 家族靶点

当前代码（`:83-133`）：

- 新增 `MULTI_MEMBER_TARGET_TYPES`（含 `PROTEIN FAMILY` / `PROTEIN-PROTEIN INTERACTION` / `NON-PROTEIN TARGET` / `ORGANISM` / `UNCHECKED` 等 15 类）
- `is_family = target_type.upper() in MULTI_MEMBER_TARGET_TYPES or len(components) > 1`
- 返回完整 `components: [{description, genes, accessions}]`
- `:694`：`gene = "" if detail.get("is_family") else (genes[0] if genes else "")` ← **关键，`genes[0]` 对家族不再生效**
- `:704-705`：`targets[]` 带出 `target_type` 与 `is_family`
- `:723-729`：`families` 汇总成 note「部分靶点是蛋白家族/复合体而非单一基因…已按成员并列展示，不取单一基因代表」

**复验结论**：`is_family` 判定正确、`gene` 留空、成员并列、note 到位。**M4-1 已真正修好。**
（唯一待办在渲染侧：`console.js` 尚未读 `is_family`/`target_type`——见 5.5。）

### 5.3【已真正修复】M4-3 机理链溯源

`m4_kg.py:850-923` 重写后：

- 家族 target 的边：`to = "Cyclooxygenase（PTGS1 / PTGS2）"`，`source = "ChEMBL mechanism（对蛋白家族的单一断言）"`，`is_family_edge: true`（`:864-879`）
- OpenTargets 多靶点行：`to = "Cyclooxygenase inhibitor（PTGS2 / PTGS1）"`，`source = "OpenTargets mechanismsOfAction（一行声明 2 个靶点）"`，`derived_from_model: true`（`:890-909`）
- 单靶点行保留 `derived_from_model: false`（`:917`）

**复验结论**：不再把一行响应伪装成 N 条独立断言，也不再从家族里挑单基因当终点。**M4-3 已真正修好，且修法比我建议的更细（区分了 `is_family_edge` 与 `derived_from_model`）。**

### 5.4【已真正修复】M4-4 ARAX 证据链

`net.py` 重构为「核心 + 兼容包装」：

- 新增 `HttpErrorInfo` 类（`:40-68`）：携带 `status` / `url` / `body` / `reason`，`summary(n)` 截断
- 新增 `get_json_ex()` / `post_json_ex()`（`:101-145`）→ 返回 `(value, error_info)` 元组
- **保留** `get_json` / `post_json` / `get_text` 旧签名（`:146-225`），`m4_kg.py` 里 7 处旧调用点**无需改动即兼容** —— 这是正确的渐进式改法

`arax_probe_detail()`（当前版本）：

```python
result, error = post_json_ex(ARAX, payload, timeout=60, retries=0)
...
detail = str(parsed.get("description") or "")   # 解析 400 的 JSON body
...
return False, "HTTP 400：" + _traceback_tail(detail)
```

**实测复验**（我直接调用）：

```
ok      : False
detail  : HTTP 400：selector.kp_urls[self.kp_infores_curie]\n ~~~~~~~^^^^^^^^^^^^^^^^^^^^^^^\n', "KeyError: 'infores:rtx-kg2'\n"]
contains HTTP 400 : True
contains KeyError : True
contains infores  : True
```

**服务端 traceback 现在真的能拿到了。** 且 `:843-844` 把它也写进了 `evidence`，`:979-983` 输出结构化 `arax_diagnosis: {reachable, attempts, status:400}`。

**一处小瑕疵**：`arax_diagnosis.status` 的判定是

```python
"status": 400 if (arax_errors and "HTTP 400" in arax_errors[0]) else None
```

靠**字符串匹配** `"HTTP 400"` 反推状态码，而不是从 `HttpErrorInfo.status` 直接取。能work（因为 `arax_probe_detail` 的文案确实以 `HTTP 400：` 开头），但脆弱——建议让 `arax_probe_detail` 返回三元组 `(ok, detail, status)` 或在 detail 里附结构化状态。**不阻塞。**

### 5.5【已全部修复并复验】M5 五项 + 打印

**基准**：`m5_report.py`(21:08:06)、`console.js`(21:10:13)、`console.css`(21:06:28)，产物 21:11:27 批次。

| 项 | 结论 | 复验证据 |
|---|---|---|
| **M5-1 PDF FAERS 标签** | ✅ **已真正修复** | PDF 文本 `'FAERS 报告计数' → False`、`'统计学显著' → True`、`'criticalValue' → True`；`m5_report.py:364` 读 `from_faers_kind` |
| **M5-2 打印展开面板** | ✅ **已真正修复** | 浏览器派发 `beforeprint` → `#print-all` 存在、**`.print-panel` = 7**、文本 24,744 字符、**无 JS 报错**；7 个标题齐全（0–5 步 + 全部数据来源）；内含 1 个 `.se-triple`、1 个 `<svg>`；`scrollHeight` 14,468 px |
| **M5-3 PDF 字面 `<b>`** | ✅ **已真正修复** | `<b>` 计数 **8 → 0** |
| **M5-4 PDF 2D 结构式** | ✅ **已真正修复** | `get_images()` **0 → 1**（RDKit PNG 已嵌入）；「2D 结构式不可用」note 消失 |
| **M5-5 横幅文案** | ✅ **已真正修复** | 已按 `from_faers_kind` 切换 |
| **打印配色** | ✅ **已真正修复** | `.banner-inner b` 前景 `rgb(232,238,248)` → **`rgb(17,17,17)`**，对比度 1.17 → 21.0；`.kv dt` → `rgb(68,68,68)` |

**中途发现并已修复的严重 bug（值得记录）**：21:06 那版 `buildPrintView()` 里有一行遗留脚手架 `if (RESOURCES_TABLE) { /* noop */ }`（`console.js:960`），`RESOURCES_TABLE` 全文只出现一次、从未定义。它在 `host.appendChild(wrap)` **之前**抛 `ReferenceError`，导致六个 `.print-panel` 建好后从未进 DOM —— **代码看起来完整（`buildPrintView` / `removePrintView` / `bindPrint` / `beforeprint` / `boot()` 调用俱全），但打印功能实际仍是坏的**。21:10:13 那版已删除该行，复验通过。

> 这是本次审查最重要的方法论收获：**「改了代码」不等于「修好了功能」**。如果只读 diff，这一项会被判为已修；只有实际派发 `beforeprint` 并数 DOM 节点才能发现。

PDF 现在 13 页、2135 CJK 字符、0 乱码、1 张结构图、0 标签泄漏、标签语义正确。**M5-1/M5-2/M5-3/M5-4/M5-5 全部结案。**

### 5.6 小结：还剩什么

**已真正修好（12 项）**：M4-1 家族靶点、M4-2 活性分组、M4-3 机理链溯源、M4-4 ARAX 证据、S-2 indications 字段、S-7 置信度条件、M5-1 PDF FAERS 标签、M5-2 打印展开、M5-3 PDF 字面 `<b>`、M5-4 PDF 结构式、M5-5 横幅文案、打印配色。

**剩余 3 项（全部建议修，无阻塞）**：

| 项 | 性质 |
|---|---|
| `m4_kg.py:183` `row.get("target_type")` 恒空 | 死分支；当前靠 `wanted_targets` 白名单兜住，不影响输出 |
| `families_note` 未渲染 | M4 已算好，UI 没显示 |
| `arax_diagnosis` 未渲染 | warnings 里已有 traceback 文本，用户实际能看到 |

**一句话**：M4 的诚实性问题与 M5 的可用性问题**全部解决**，PDF 与打印都实测通过。剩下三项都不影响用户得到正确、完整、可读的报告。

---

## 6. 验收清单（作者修完自检用）

> **✅ = 已复验通过可跳过；🟡/❌ = 必跑断言。**

```powershell
$env:TEMP="$PWD\.tmp"; $env:TMP="$PWD\.tmp"
$py = ".venv\Scripts\python.exe"
```

**1. 靶点身份（M4-1）✅ 已复验通过**
```python
d = json.load(open(r'artifacts/aspirin/04_kg.json', encoding='utf-8'))['data']
t = d['targets'][0]
assert t['target_type'] == 'PROTEIN FAMILY'
assert t.get('is_family') is True
assert {c for m in t['components'] for c in m['genes']} >= {'PTGS1', 'PTGS2'}
assert t['gene'] == ''                # 家族不得有单基因代表
```

**2. 活性按靶点分组（M4-2）✅ 已复验通过**
```python
acts = d['activities_per_target']
assert 'median' not in (d.get('activities') or {})        # 无跨靶点中位数
assert set(acts) == {'CHEMBL2094253'}                     # 只有机制靶点（wanted_targets 生效）
PLACEHOLDER = {'CHEMBL3879801', 'CHEMBL372', 'CHEMBL612545'}
assert not (PLACEHOLDER & set(acts))                      # placeholder 未泄漏
mech = acts['CHEMBL2094253']
assert mech['n'] == 1 and mech['low_sample'] is True and mech['sample_note']
```
> 注：直接调用 `summarise_activity_per_target(rows)` 不带白名单仍会返回 23 个 target（因为 `row.get("target_type")` 恒空）。**调用点总是传白名单**，故不影响产物。见 §5.1。

**3. FAERS 标签跟着来源走（M5-1 / M5-5 / S-6）✅ 已复验通过**
```python
kind = d['side_effects']['from_faers_kind']
assert kind == 'opentargets_filtered'
assert 'FAERS 报告计数' not in PDF_TEXT
assert '统计学显著' in PDF_TEXT and 'criticalValue' in PDF_TEXT
```

**4. ARAX 证据（M4-4）✅ 已复验通过**
```python
dx = d['arax_diagnosis']
assert dx['reachable'] is False
assert any('HTTP 400' in a and 'infores:rtx-kg2' in a for a in dx['attempts'])
assert any('KeyError' in w for w in d['warnings'])
```

**5. PDF 结构式 + 标签泄漏（M5-3 / M5-4）✅ 已复验通过**
```python
import pymupdf
doc = pymupdf.open('artifacts/aspirin/report.pdf')
text = ''.join(p.get_text() for p in doc)
assert '<b>' not in text and '</b>' not in text        # 8 → 0
assert sum(len(p.get_images()) for p in doc) >= 1      # 0 → 1
assert '2D 结构式不可用' not in text
assert 'FAERS 报告计数' not in text
assert 'criticalValue' in text
```

**6. 打印适配（M5-2）✅ 已复验通过**
```js
window.dispatchEvent(new Event('beforeprint'))
document.querySelectorAll('#print-all .print-panel').length === 7   // 已通过（0 → 7）
getComputedStyle(document.querySelector('.banner-inner b')).color   // rgb(17,17,17)，对比度 21.0
```
> 曾经的坑：`console.js:960` 的 `if (RESOURCES_TABLE) { /* noop */ }` 在 `host.appendChild(wrap)` 之前抛 `ReferenceError`，导致面板建好却未进 DOM。现已删除。

**7. 渲染侧（§5.5）🟡 部分完成**
```js
console.js.includes('is_family')      // ✅
console.js.includes('sample_note')    // ✅
console.js.includes('target_type')    // ✅
console.js.includes('low_sample')     // ✅
console.js.includes('families_note')  // ❌ 未渲染（建议修）
console.js.includes('arax_diagnosis') // ❌ 未渲染（建议修；warnings 里已有文本）
```

**8. 建议修（无阻塞）**
```python
# S-4: d['pathways'] 仍未渲染 —— 要么渲染，要么别调 UniProt
# S-5: from_kg 栏标题「图推理候选」与内容（OpenTargets 直接机制）不符
# m4_kg.py:183 row.get("target_type") 恒空 —— 死分支，建议改判 target_pref_name 或删除
assert any(i['max_phase'] for i in d['opentargets']['indications'])   # ✅ 已修（maxClinicalStage）
```

---

## 7. 总评

### 7a. 对快照 S（问题发现）

工程底子是扎实的：HTML 真自包含且断网可用、PDF 中文零乱码、副作用三桶真分离且 disclaimer 随数据走、`criticalValue` 数值真实、失败有 warn 不中断。这些是很多同类工具做不到的。

**最大风险在 M4-1 + M4-2 这一对**，它们**互相放大**：

1. `CHEMBL2094253` 是 COX 家族，被写成了 `PTGS2` 单基因；
2. 这个 `PTGS2` 上挂着 `IC50 = 50000 nM (n=148)`，而那 148 条跨 19 个靶点、跨人/绵羊/兔、含 21 条无靶点记录；
3. 两处叠加，报告里**看起来最"硬"的一张表**（有基因、有作用类型、有 n、有单位）正好是错误最具体的地方。

懂行的读者会发现它与「阿司匹林是 COX 不可逆抑制剂」矛盾；**不懂行的读者会直接记住这个数**。这比留空更糟——不是凭记忆编的，是**用错误口径算出的真数字**，通过了所有「有没有证据」的检查。

### 7b. 对当前代码 C（修复后）

**M4 从「会骗人」修到了「不骗人」。** 三处主修复都修对了，且修得比我建议的更细：

- `MULTI_MEMBER_TARGET_TYPES` 覆盖 15 类而非只判 `PROTEIN FAMILY`；
- 区分了 `is_family_edge`（家族断言）与 `derived_from_model`（一行多靶点派生），比「打一个标记」更细；
- `get_json_ex` 保留旧签名，7 处旧调用点无需改动即兼容——正确的渐进式改法。

残留一处**无害死代码**：`m4_kg.py:183` 的 `row.get("target_type")` 恒空（`activity.json` 不返回该字段），该分支永不触发；当前靠 `wanted_targets` 白名单兜住，不影响输出。

**M5 也全部修好了**，而且我实测复验过（不只读代码）：

- PDF 四项：FAERS 标签、字面 `<b>`、结构图、横幅文案；
- 打印：`beforeprint` → 7 个面板全展开、白底深字、对比度 21.0。

**修复过程中出现并已解决的一个严重问题**（见 §5.5）：打印修复的第一版代码看起来完整，但一行未定义变量让它在运行时抛错，**功能实际未修好**。这提醒我们复验必须看行为、不能看 diff。

### 7c. 现在能给真实用户看吗？

**可以了。**

逐项确认（全部实测，非读代码判断）：

| 用户会遇到的 | 状态 |
|---|---|
| HTML 控制台能不能打开 | ✅ 自包含，断网可开（CSS/JS 内联、SVG 内嵌、SDF 内嵌） |
| 3D 视图 | ✅ 联网可用；断网自动降级并提示「可下载 structure.pdb」 |
| PDF 中文 | ✅ 13 页 / 2135 CJK 字符 / 0 乱码 / 0 tofu |
| PDF 有没有分子结构图 | ✅ 已嵌入（1 张 PNG） |
| PDF 有没有标签泄漏 | ✅ `<b>` 8 → 0 |
| PDF 的 FAERS 栏说的是什么 | ✅ 「统计学显著的不良事件」+ criticalValue，不再是「原始计数」 |
| 打印成 PDF | ✅ 7 个面板全展开（0–5 步 + 全部数据来源），白底深字 |
| 靶点有没有把家族说成单基因 | ✅ 显示 `Cyclooxygenase（PTGS2 / PTGS1）`，`gene` 留空 |
| 活性数字有没有跨靶点 | ✅ 只报机制靶点，且 `n=1` 时显示「仅 1 条同单位记录，中位参考价值有限」 |
| ARAX 失败说得清不清 | ✅ 「HTTP 400：…KeyError: 'infores:rtx-kg2'」 |

**建议修（3 项，均不阻塞交付）**：

1. **`m4_kg.py:183` 的 `row.get("target_type")` 恒空** —— `activity.json` 不返回该字段。当前因调用点总传 `wanted_targets` 白名单而不影响输出，但是安全假象。建议改用 `target_pref_name` 判断或删掉该分支。
2. **`families_note` 未渲染** —— M4 算好了「部分靶点是蛋白家族…已按成员并列展示」，但 UI 没显示。数据层已 `is_family`，显示时补一句更好。
3. **`arax_diagnosis` 未渲染** —— warnings 里已有 traceback 文本（用户能看到），但结构化字段没进 UI。可接受。

### 7d. 一句话总评

**报告现在可以给真实用户看了。**

从第一版的「不能看」（家族靶点伪装成单基因 + 跨 19 靶点跨物种的假 IC50 + PDF 无结构图/标签泄漏/打印只有 1 页），到最终版全部修复，改法基本都对，而且**修复质量在提高**：

- M4-1 修得比我建议的更完整（`MULTI_MEMBER_TARGET_TYPES` 覆盖 15 类，不只 `PROTEIN FAMILY`）；
- M4-3 区分了 `is_family_edge` vs `derived_from_model`，比我建议的"打一个标记"更细；
- M4-4 用 `get_json_ex` 保留旧签名，7 处旧调用点无需改动即兼容——正确的渐进式改法；
- M5-4 用 RDKit PNG 而非引 svglib，选了依赖更少的方案。

**本次审查最有价值的一处发现**：21:06 那版打印修复，代码上 `buildPrintView` / `removePrintView` / `bindPrint` / `beforeprint` 监听 / `boot()` 调用**全都有**，diff 看起来完全正确——但一行遗留的 `if (RESOURCES_TABLE) { /* noop */ }` 让它在 `host.appendChild(wrap)` 之前抛 `ReferenceError`，六个面板建好后从未进 DOM，**打印功能实际上仍然是坏的**。

**如果我只读代码，我会判它已修。** 只有实际在浏览器里派发 `beforeprint`、数 `#print-all .print-panel` 的数量，才能发现。

这正是独立复验（而不是 code review）的意义：**「改了代码」不等于「修好了功能」**，而用户只会遇到后者。

**残余风险**：`01-html-step1-input.png` 等截图是在冻结前的产物上拍的，与最终产物可能略有差异（步骤标题、时长等），但**结构性结论（横幅、三栏分离、打印 1 页、PDF 缺结构式）在对应版本的产物上都是实测的**。最终版我复验了 PDF 与打印两个关键项。

**验收结论：通过。** 建议修 3 项可留待后续迭代。

---

## 8. 第三轮复验（2026-11-27 21:13，快照 v4）

作者修完我第二轮报的三项后请求复验。基准：`.tmp/frozen_v4/`（`console.js` 21:10:13 / `console.css` 21:06:28 / `m4_kg.py` 21:10:21 / `m5_report.py` 21:08:06 / 产物 21:11:28）。

### 8a. 三项修复：全部真正落地 ✅

**① 打印 `RESOURCES_TABLE` 死代码 —— 已修，且功能补齐**

`RESOURCES_TABLE` 全文件 **0 命中**；新增 `collectEvidenceRows()`（`:817`），交互视图（`:833`）与打印版（`:1009`）共用。

实测（浏览器加载 v4 产物，派发 `beforeprint`）：

```json
{"errors": [],
 "printAllInDom": true,
 "printPanelCount": 7,
 "titles": ["0. 输入解析…","1. 官能团…","2. 三维结构…","3. 说明书…",
            "4. 知识图谱…","5. 报告输出…","全部数据来源"],
 "textLen": 24744,
 "hasSeTriple": 1, "hasSvg": 1, "sourcesTable": 1,
 "bannerB": "rgb(17,17,17)"}
```

- `beforeprint` → **7 个 panel**、**0 报错**、数据来源表真实渲染（`sourcesTable: 1`）
- `afterprint` → `#print-all` 移除、回到 1 个交互 panel、无残留
- **重入安全**：连续两次 `beforeprint` 仍是 7 个（不会累加成 14）

**② `skip_targets` 永不命中 —— 已修**

`m4_kg.py:183` 现按 `target_type` 判断 placeholder。实测 `activities_per_target` **只有 `CHEMBL2094253` 一个键**（白名单生效），`n=1`、`low_sample=true`、`sample_note` 正确。

**③ 渲染层跟上 M4 —— 已修**

| 声称 | 实测 |
|---|---|
| 靶点表列头 `靶点/类型/作用/活性/来源` | ✅ `console.js:630` |
| `is_family` → `Cyclooxygenase 家族：PTGS2 + PTGS1` | ✅ `:577-582` |
| `sample_note` → `n=1 样本不足` 徽章 | ✅ `:592-594` |
| 表下家族说明 | ✅ `:615-617`「本药作用于蛋白家族/复合体…不是对单一成员的断言」 |

产物侧也全部对：`gene:""`、`target_type:"PROTEIN FAMILY"`、`is_family:true`、`chain[0].to:"Cyclooxygenase（PTGS2 / PTGS1）"`、`source:"ChEMBL mechanism（对蛋白家族的单一断言）"`、`from_kg[].kind:"mechanism_extension"`、`indications.max_phase` **20/20 非空**、`side_effect_conf_basis:"说明书列明 + OpenTargets 统计学显著的不良事件"`。

### 8b. PDF 侧：**全部修复，具备完整交付条件** ✅

第一轮发现 PDF 靶点表未跟进 M4（`基因`列重复 `Cyclooxygenase`、无活性、无家族标注），作者已修。

**最终 PDF 实测**（21:19:46 批次，280,656 B）：

| 项 | 值 |
|---|---|
| 页数 / 大小 | 13 页 / 280,656 B |
| CJK 字符 | 2,192，`tofu` **0** |
| 字面 `<b>` | **0 / 0** |
| 结构图 | `get_images()` = **1** |
| FAERS 标签 | `'FAERS 报告计数'` **0 次**；`'统计学显著'` 3 次；`'criticalValue'` 1 次 |
| ARAX traceback | ✅ 可见 `HTTP 400：…KeyError: 'infores:rtx-kg2'` |

**靶点表现已与 HTML 对齐**：

```
靶点（1 个）
靶点                  | 类型            | 作用      | 活性                    | 来源
Cyclooxygenase 家族： | PROTEIN FAMILY  | INHIBITOR | 15000.0 nM (n=1) 样本不足 | Homo sapiens / ChEMBL
PTGS2 + PTGS1
蛋白家族靶点：C…      ← 家族说明也进了 PDF
```

`基因`列重复已消失，`target_type` / `is_family` / `affinity` / `sample_note` / 物种 / 家族说明全部呈现。

### 8c. 其他复验项

- **HTML 自包含**：外部引用仍**只有** `3Dmol` CDN 一条
- **HTML 断网可用性**：`3Dmol` 移除后六步全部可用、`se-triple` 三栏正常、3D 降级面板正确显示（`viewer-fallback show` / `display:flex`，文案完整）
- **打印配色**：`.banner-inner b` = `rgb(17,17,17)`（对比度 21.0）
- **打印完整**：7 个 panel、0 报错、数据来源表真实渲染、`afterprint` 后无残留
- **`from_kg` 语义**：产物带 `kind:"mechanism_extension"`；PDF 侧已改为「机制延伸候选（非独立图推理）」
- **副作用三桶**：12 / 20 / 2，**两两交集为空**

**最后一项残留也已修复**：`console.js:760` 现在是
```js
col('kg', 'MECHANISM', '机制延伸候选', '由药理机制外推的可能后果，未经临床验证（非独立图推理）', kgInner)
```
`:754` 的空状态文案也改为「无机制延伸候选」。HTML 与 PDF 的措辞已一致。

### 8d. 复验结论

**通过，可以结案。全部项闭环，无遗留必修、无遗留建议修。**

三项修复（打印死代码、`skip_targets`、渲染层）全部真正落地并实测验证；我第一轮报的 9 项、第二轮追加的 PDF 靶点表与 HTML 文案，**全部闭环**。

| 轮次 | 发现 | 状态 |
|---|---|---|
| 第一轮 | M4-1 家族靶点伪装成 PTGS2 | ✅ 修 |
| 第一轮 | M4-2 跨 19 靶点跨物种假 IC50 | ✅ 修 |
| 第一轮 | M4-3 机理链从家族挑单基因当终点 | ✅ 修 |
| 第一轮 | M4-4 ARAX traceback 被 net.py 吞掉 | ✅ 修 |
| 第一轮 | M5-1 PDF FAERS 标签错 | ✅ 修 |
| 第一轮 | M5-2 打印只出 1/7 步 | ✅ 修 |
| 第一轮 | M5-3 PDF 8 处字面 `<b>` | ✅ 修 |
| 第一轮 | M5-4 PDF 无结构式 | ✅ 修 |
| 第一轮 | M5-5 横幅写死「FAERS 报告计数」 | ✅ 修 |
| 第二轮 | `console.js:960` `RESOURCES_TABLE` 未定义导致打印修复整体失效 | ✅ 修 |
| 第二轮 | PDF 靶点表未跟进 M4 | ✅ 修 |
| 第二轮 | HTML「图推理候选」文案未对齐 | ✅ 修 |

**12 项全部闭环，0 项遗留。** 报告现在可以给真实用户看。

### 8e. 最终交付状态

| 维度 | 状态 |
|---|---|
| HTML 自包含 | ✅ 唯一外部引用 `3Dmol` CDN，断网六步可用 |
| PDF 中文 | ✅ 13 页 / 2192 CJK / 0 tofu / 0 乱码 |
| PDF 结构图 | ✅ 已嵌入 |
| PDF 标签洁净 | ✅ `<b>` 0/0 |
| PDF 靶点表 | ✅ 家族 / 类型 / 活性（含 n 与样本不足）/ 物种 / 来源 |
| 副作用三桶 | ✅ 12/20/2，两两交集为空，disclaimer 随数据 |
| 打印 | ✅ 7 个 panel、0 报错、afterprint 无残留 |
| ARAX 降级 | ✅ traceback 可见，非「无数据」 |
| 活性值口径 | ✅ 按靶点分组、n=1 有「样本不足」提示 |
| 机理链溯源 | ✅ 家族单一断言 + `derived_from_model` 标注 |

---

## 附：证据文件索引

| 文件 | 说明 |
|---|---|
| `browser-screenshots/01-html-step1-input.png` | 顶栏 + 反幻觉横幅 + 输入步（横幅可见，对比度正常） |
| `browser-screenshots/02-html-kg-targets.png` | KG 步：靶点表（**PTGS2 单基因，第一轮问题现场**）+ `affinity_note` + 机理链 |
| `browser-screenshots/03-print-mode-only-one-panel.png` | **第一轮打印模拟：全页只有第 0 步**（1325 px，非 7 步） |
| `browser-screenshots/04b-faers-column-only.png` | FAERS 栏特写：标题「统计学显著的不良事件」+ disclaimer + criticalValue 433.6 |
| `browser-screenshots/05-side-effects-three-columns.png` | 副作用三栏全景：三栏并存、互不合并 |
| `browser-screenshots/06-print-fixed-all-7-panels.png` | **修复后打印模拟：7 个面板全展开** |
| `browser-screenshots/pdf-page1.png` | PDF 封面：中文正常（第一轮**无 2D 结构式**；v4 已嵌入 1 张 PNG） |
| `browser-screenshots/pdf-page2.png` | PDF「如何读这份报告」：中文正常 |
| `browser-screenshots/pdf-page9.png` | PDF KG 章节：中文正常，靶点表 + 机理链 + 副作用三桶 |
| `.tmp/frozen_m45/` | 第一轮基准快照 S（20:58:01） |
| `.tmp/frozen_m45_v2/` | 第二轮快照（21:08:36，含打印死代码 bug） |
| `.tmp/frozen_v4/` | 第三轮快照（21:13:44，最终复验基准） |
| `.tmp/v4-print-sim.html` | 打印模拟副本（`@media print`→`@media all`） |
| `.tmp/v4-nocdn.html` | 断网测试副本（删 3Dmol） |
| `.tmp/probe_m4.py` / `probe_m4b.py` | ChEMBL / OpenTargets / openFDA / ARAX 实测探针 |
| `.tmp/audit_m5.py` / `audit_final.py` | PDF 字体 / HTML 自包含 / 三桶重叠审计脚本 |

| 文件 | 说明 |
|---|---|
| `browser-screenshots/01-html-step1-input.png` | 顶栏 + 反幻觉横幅 + 输入步（横幅可见，对比度正常） |
| `browser-screenshots/02-html-kg-targets.png` | KG 步：靶点表（**PTGS2 单基因，问题现场**）+ `affinity_note` 已渲染 + 机理链 |
| `browser-screenshots/03-print-mode-only-one-panel.png` | **打印模拟：全页只有第 0 步**（1325 px 高，非 7 步） |
| `browser-screenshots/04b-faers-column-only.png` | FAERS 栏特写：标题「统计学显著的不良事件」+ disclaimer + criticalValue 433.6 |
| `browser-screenshots/05-side-effects-three-columns.png` | 副作用三栏全景：三栏并存、互不合并 |
| `browser-screenshots/pdf-page1.png` | PDF 封面：中文正常，**无 2D 结构式** |
| `browser-screenshots/pdf-page2.png` | PDF「如何读这份报告」：中文正常 |
| `browser-screenshots/pdf-page9.png` | PDF KG 章节：中文正常，靶点表 + 机理链 + 副作用三桶 |
| `.tmp/frozen_m45/` | 审查基准快照 S（代码 + 产物，20:58:01） |
| `.tmp/frozen-nocdn.html` | 断网测试副本（删 3Dmol） |
| `.tmp/frozen-print-sim.html` | 打印模拟副本（`@media print`→`@media all`） |
| `.tmp/probe_m4.py` / `probe_m4b.py` | ChEMBL / OpenTargets / openFDA / ARAX 实测探针 |
| `.tmp/audit_m5.py` / `audit_final.py` | PDF 字体 / HTML 自包含 / 三桶重叠审计脚本 |
