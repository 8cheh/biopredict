# M4 数据层缺陷与修复方案

由独立审稿人 reviewer-report（task-11）在审查 `04_kg.json` 时发现。三条均已由 lead 独立复核，**全部成立**。

## 缺陷 1：PROTEIN FAMILY 被伪装成单一基因

**现象**：报告中「靶点」表显示 `PTGS2 / Cyclooxygenase / INHIBITOR`。

**事实**（ChEMBL `target/CHEMBL2094253.json` 实测）：

```
pref_name   : Cyclooxygenase
target_type : PROTEIN FAMILY        ← 关键
organism    : Homo sapiens
target_components:
  - Prostaglandin G/H synthase 2    genes=['PTGS2']  uniprot=['A8K802','P35354','Q16876']
  - Prostaglandin G/H synthase 1    genes=['PTGS1']  uniprot=['A8K1V7',...,'P23219',...]
```

**根因**：`m4_kg.py` 的 `chembl_target_detail()` 用 `genes[0]` 取代表基因。对单一蛋白 target 没问题；对 protein family / group，这只是拿到「第一个成员」，产品上表现为把一个家族说成了 PTGS2。

**修复要求**：
1. `target_type` 必须带出来并在数据里保留。
2. 当 `target_type` 属于 family/group/chimeric（`PROTEIN FAMILY` / `PROTEIN-PROTEIN INTERACTION` / `CHIMERIC PROTEIN` / `NON-PROTEIN TARGET` / `ORGANISM` 等）时，**不得只写一个基因**：
   - `genes` 列出全部成员基因
   - `uniprot` 列出全部成员 accession
   - 增加 `is_family: true`，渲染层显示为「药物靶点家族：PTGS1 + PTGS2」而非单一基因
3. 单一蛋白 target 保持现在的单基因行为。

## 缺陷 2：活性值跨靶点跨物种求中位数

**现象**：`PTGS2` 靶点显示 `IC50 中位数 50000 nM (n=148)`。

**事实**（实测 CHEMBL25 的 500 条活性记录，按 target+type+unit 分组）：

```
共 48 个不同分组。n 最大的几组：
  CHEMBL3879801  IC50 nM  n=35  median=54000
  CHEMBL2949     IC50 nM  n=28  median=350
  CHEMBL4102     IC50 nM  n=19  median=2400
  CHEMBL372      IC50 nM  n=18  median=89000
  CHEMBL230      IC50 nM  n=16  median=62500
```

**根因**：`chembl_activities()` 按 `(type, unit)` 分组后取**最大集合**求中位数，完全没有按 target 分组。148 条里混着绵羊 PTGS1、绵羊 PTGS2、多个非蛋白 target、物种级 ORGANISM 条目、UNCHECKED 条目。把这个中位数挂在 PTGS2 上语义完全错误。

**修复要求**：
1. 活性必须**按 `target_chembl_id` 分组**。
2. 每个靶点只汇总**它自己**的活性，且区分 `standard_type` 与 `standard_units`（不同单位不可混算）。
3. 明确标注 `organism` 与 `assay_organism`：种属不同的数据不得合并成一个数。
4. `target_chembl_id` 为 `NON-PROTEIN TARGET` / `ORGANISM` / `UNCHECKED` 类的记录**直接排除**，不当亲和力用。
5. 若某靶点样本量过小（如 n<3），标注 `n` 并明示「样本不足，中位数参考价值有限」。
6. **不再产出一个全局 `activities` 中位数**挂到所有靶点上。

## 缺陷 3：`from_faers` 来源与 UI 标签不符

**现象**：数据来自 OpenTargets 的统计学筛选结果，但 UI 写「自发性上报计数 / openFDA 不良事件系统」。

**事实**：openFDA 原始计数 top5 实测为 FATIGUE 39241 / DYSPNOEA 32823 / NAUSEA 32302 / DIARRHOEA 32272 / DRUG INEFFECTIVE 27642；而报告中是 gastrointestinal haemorrhage 3187 / melaena 1171。两者完全不同，证明用户看到的是 OpenTargets 分支，openFDA 回退从未生效。

**已修复**（20:54，审稿人快照之后）：
- 新增 `from_faers_kind`（`opentargets_filtered` / `openfda_raw` / `none`）
- 新增 `from_faers_label`、`faers_critical_value`
- `faers_disclaimer` 按来源切换文案（`FAERS_DISCLAIMER_FILTERED` vs `FAERS_DISCLAIMER_RAW`）
- 渲染层标题/caption/disclaimer 都跟随 `from_faers_kind`

**仍需确认**：openFDA 原始计数与 OpenTargets 筛选结果应当**都保留**还是二选一？当前是「优先 OpenTargets，无则回退」，导致用户永远看不到原始 FAERS 全量。建议改成同时给出两者，或至少让 `from_faers_raw` 与 `from_faers_filtered` 并存，由渲染层决定展示哪个。

## 缺陷 4：ARAX 服务端错误被网层吞掉

**现象**：`kg_source` 写「降级，RTX-KG2/ARAX 服务端报错」，但拿不出证据。

**根因**：`net.py` 的 `post_json()` 捕获 `urllib.error.HTTPError` 后直接返回 `None`（对 400/401/403/404/422 还 `break`），HTTP 400 的响应体——也就是服务端那段 `KeyError: 'infores:rtx-kg2'` traceback——被丢弃。`arax_probe_detail()` 因此永远只能报告「请求失败或无 JSON 响应」。

**修复要求**：
1. `net.py` 增加可选参数 `return_error=True`，返回 `(data, error_info)` 或在失败时返回错误体而不只是 None。
2. `arax_probe_detail()` 用该参数拿到 400 响应体，把服务端 traceback 摘一句放进 warning 与 `Evidence.note`。
3. 这样报告里「服务端报错」才有证据链。

## 验收清单（修完自检）

1. `targets[0].target_type == "PROTEIN FAMILY"`，`genes` 含 PTGS1 与 PTGS2，`is_family == True`
2. `targets[*].affinity` 按靶点分组，且**每个靶点的 n 之和 ≤ 总记录数**；任意靶点单位一致
3. `side_effects.from_faers_kind` 存在且与 `faers_disclaimer` 文案一致
4. `side_effects.from_faers_raw`（或等价字段）能给出 openFDA 原始 top5 = FATIGUE/DYSPNOEA/NAUSEA
5. ARAX 失败时 `warnings` 里能看到服务端 error 片段，而不只是「请求失败」
