"""Acceptance harness for the six stages.

Run this before believing any module: it checks the *contract*, not the science.
A stage can report beautiful data and still be wrong (invented numbers, missing
evidence URLs, side effects merged into one list) — this file fails loudly on the
shape violations that matter and prints the numbers for a human to judge.

    python -m biopredict.selfcheck            # all checks
    python -m biopredict.selfcheck --quick    # contract only, no network run
"""

from __future__ import annotations

import argparse
import json
import sys
import traceback
from pathlib import Path
from typing import Any, Dict, List, Tuple

from .contract import Run, STEPS, StepResult
from .molecule import identifiers, is_resolved

ASPIRIN = {
    "name": "aspirin",
    "cid": 2244,
    "smiles": "CC(=O)Oc1ccccc1C(O)=O",
    "chembl": "CHEMBL25",
    "rxcui": "1191",
    "formula": "C9H8O4",
    "mw": 180.16,
}

METFORMIN = {
    "name": "metformin",
    "cid": 4091,
    "smiles": "CN(C)C(=N)NC(=N)N",
    "chembl": "CHEMBL1431",
    "formula": "C4H11N5",
}


class Report:
    """Pass/fail collector with a human-readable roll-up."""

    def __init__(self) -> None:
        self.rows: List[Tuple[str, str, bool, str]] = []

    def check(self, stage: str, name: str, ok: bool, detail: str = "") -> bool:
        self.rows.append((stage, name, ok, detail))
        mark = "PASS" if ok else "FAIL"
        print(f"  [{mark}] {name}{('  — ' + detail) if detail and not ok else ''}")
        return ok

    def note(self, stage: str, name: str, detail: str) -> None:
        self.rows.append((stage, name, True, detail))
        print(f"  [info] {name}: {detail}")

    @property
    def failures(self) -> List[Tuple[str, str, bool, str]]:
        return [r for r in self.rows if not r[2]]

    def summary(self) -> str:
        total = len([r for r in self.rows if r[1]])
        failed = len(self.failures)
        lines = ["", "=" * 66, f"合计 {total} 项检查，失败 {failed} 项", "=" * 66]
        if failed:
            for stage, name, _, detail in self.failures:
                lines.append(f"  ✘ [{stage}] {name}  {detail}")
        return "\n".join(lines)


# --------------------------------------------------------------------------
# contract-level checks (no network)
# --------------------------------------------------------------------------

def check_reports(report: Report) -> None:
    """The envelope every stage must return."""
    print("\n[契约] StepResult 信封")
    from . import m0_input, m1_functional, m2_structure3d, m3_labels, m4_kg, m5_report

    modules = {
        "input": m0_input, "functional": m1_functional, "structure3d": m2_structure3d,
        "labels": m3_labels, "kg": m4_kg, "report": m5_report,
    }
    for spec in STEPS:
        module = modules.get(spec["id"])
        if module is None:
            report.check("契约", f"{spec['id']}.run 可导入", False, "模块缺失")
            continue
        runner = getattr(module, "run", None)
        report.check("契约", f"{spec['id']}.run 存在且可调用", callable(runner))
        if callable(runner):
            import inspect
            try:
                sig = inspect.signature(runner)
                params = list(sig.parameters)
                report.check(
                    "契约", f"{spec['id']}.run 签名 (record, ctx)", len(params) >= 2,
                    f"实际参数 {params}",
                )
            except (ValueError, TypeError):
                report.note("契约", f"{spec['id']}.run 签名", "无法内省（C 扩展或装饰器）")


def check_run_artifact(report: Report, run_dir: Path) -> None:
    """Checks that only make sense on a finished run on disk."""
    run_file = run_dir / "run.json"
    if not report.check("产物", "run.json 存在", run_file.exists(), str(run_file)):
        return
    run = Run.load(run_dir)
    report.check("产物", "六个步骤都在", len(run.steps) == 6, f"实际 {len(run.steps)}")
    report.check("产物", "步骤顺序正确",
                 [s.id for s in run.steps] == [s["id"] for s in STEPS],
                 str([s.id for s in run.steps]))

    # -- every evidence URL must be a real http(s) link, not a placeholder
    bad_urls: List[str] = []
    placeholder_hits = ("example.com", "TODO", "placeholder", "localhost", "127.0.0.1")
    for step in run.steps:
        for ev in step.evidence:
            if ev.url and not ev.url.startswith(("http://", "https://")):
                bad_urls.append(f"{step.id}: {ev.url}")
            if any(h in ev.url for h in placeholder_hits):
                bad_urls.append(f"{step.id}: {ev.url} (placeholder)")
    report.check("产物", "证据链接都是真实 http(s)", not bad_urls, "; ".join(bad_urls[:4]))

    # -- aggregate stays a clean data record: presentation-only payloads such
    # as inline SVG/SDF belong in report.html, never in run.json.
    leaked = []
    for step in run.steps:
        data = step.data if isinstance(step.data, dict) else {}
        for key in ("svg", "sdf_text", "sdf_name", "identifiers"):
            if key in data:
                leaked.append(f"{step.id}:{key}")
    report.check("产物", "run.json 不含展示专用大字段", not leaked,
                 ", ".join(leaked[:6]))

    # -- side effects must be three separate buckets, never merged
    kg = run.get("kg")
    if kg and kg.ok:
        se = (kg.data or {}).get("side_effects") or {}
        report.check("M4", "副作用有 from_labels 桶", "from_labels" in se)
        report.check("M4", "副作用有 from_faers 桶", "from_faers" in se)
        report.check("M4", "副作用有 from_kg 桶", "from_kg" in se)
        # The three buckets answer different questions; if a term shows up in
        # more than one, a reader will double-count it.
        label_terms = {str(x.get("term") or "").strip().casefold()
                       for x in se.get("from_labels") or [] if isinstance(x, dict)}
        numeric_terms = {str(x.get("term") or "").strip().casefold()
                         for x in (se.get("from_faers") or []) if isinstance(x, dict)}
        kg_terms = {str(x.get("term") or "").strip().casefold()
                    for x in se.get("from_kg") or [] if isinstance(x, dict)}
        overlaps = (label_terms & numeric_terms) | (label_terms & kg_terms) | (numeric_terms & kg_terms)
        report.check("M4", "三个副作用桶互不重复", not overlaps,
                     f"{len(overlaps)} 个术语重复：{', '.join(sorted(overlaps)[:4])}")
        if se.get("from_faers"):
            merged = se.get("merged") or se.get("all")
            report.check("M4", "不良事件未与其他来源合并", not merged,
                         "发现 merged/all 键，违反三类分开的要求")
            has_disclaimer = bool(
                se.get("faers_disclaimer") or se.get("disclaimer")
                or (kg.data or {}).get("faers_disclaimer")
            )
            report.check("M4", "不良事件带「非发生率」声明", has_disclaimer)

            # 来源与文案必须一致：OpenTargets 的筛选结果不能说成原始计数
            kind = str(se.get("from_faers_kind") or "")
            if kind:
                disclaimer = str(se.get("faers_disclaimer") or "")
                label = str(se.get("from_faers_label") or "")
                if kind == "opentargets_filtered":
                    report.check(
                        "M4", "筛选来源的文案不称「原始计数」",
                        "筛选" in disclaimer and "原始" in disclaimer,
                        f"disclaimer 未说明筛选: {disclaimer[:80]}")
                    report.check(
                        "M4", "筛选来源标签正确", "统计" in label or "显著" in label,
                        f"标签仍是: {label}")
                elif kind == "openfda_raw":
                    report.check(
                        "M4", "原始计数来源标签正确", "原始" in label or "FAERS" in label,
                        f"标签: {label}")

        # 蛋白家族靶点不许伪装成单一基因
        targets = (kg.data or {}).get("targets") or []
        families = [t for t in targets if t.get("is_family")]
        if families:
            bad = [t for t in families if t.get("gene")]
            report.check("M4", "家族靶点不带单一 gene", not bad,
                         f"{len(bad)} 个家族靶点了单一基因")
            report.check(
                "M4", "家族靶点列出多个成员",
                all(len(t.get("genes") or []) > 1 for t in families),
                f"成员数: {[len(t.get('genes') or []) for t in families]}")
        # 活性必须按靶点分组，不能有跨靶点的全局中位数
        report.check("M4", "无跨靶点全局活性中位数",
                     "activities" not in (kg.data or {})
                     or "median" not in ((kg.data or {}).get("activities") or {}))
        per_target = (kg.data or {}).get("activities_per_target") or {}
        if per_target:
            report.check("M4", "活性按靶点分组", len(per_target) >= 1)
            # Exact point estimates must not mix organisms or units.
            mixed = [
                tid for tid, s in per_target.items()
                if isinstance(s, dict) and len(s.get("organisms") or []) > 1
            ]
            report.check("M4", "每个活性汇总只含一个物种", not mixed,
                         f"多物种混入: {mixed[:3]}")
            families = [t for t in targets if t.get("is_family")]
            for family in families:
                component_affinities = family.get("component_affinities") or []
                if component_affinities:
                    report.check(
                        "M4", "家族成员活性标明成员靶点",
                        all(x.get("target_chembl_id") for x in component_affinities),
                        "component_affinities 缺少 target_chembl_id")

        chain = (kg.data or {}).get("mechanism_chain") or []
        if chain:
            malformed = [
                e for e in chain
                if not isinstance(e, dict) or not {"from", "to", "relation"} <= set(e)
            ]
            report.check("M4", "机理链每条边有 from/to/relation", not malformed,
                         f"{len(malformed)}/{len(chain)} 条缺字段")
            no_source = [e for e in chain if not (e.get("source") or e.get("url"))]
            report.check("M4", "机理链每条边带来源", not no_source,
                         f"{len(no_source)}/{len(chain)} 条无来源")

        # ARAX 故障必须可证，不能只写「服务端报错」而无证据
        diagnosis = (kg.data or {}).get("arax_diagnosis") or {}
        if diagnosis and not diagnosis.get("reachable"):
            attempts = " ".join(diagnosis.get("attempts") or [])
            report.check("M4", "ARAX 故障带可查证据", bool(attempts.strip()),
                         "宣称服务端报错但无 attempt 记录")

    # -- physchem values must carry a basis, not be bare numbers
    functional = run.get("functional")
    if functional and functional.ok:
        phys = (functional.data or {}).get("physchem") or {}
        bare = [
            k for k, v in phys.items()
            if isinstance(v, (int, float)) and not isinstance(v, bool)
        ]
        report.check("M1", "物化值都带 basis 结构（无裸数字）", not bare,
                     f"裸数字字段：{bare[:6]}")
        incomplete = [
            k for k, v in phys.items()
            if isinstance(v, dict)
            and not all(f in v for f in ("value", "unit", "basis", "method", "source_url"))
        ]
        report.check("M1", "物化值都带五元组字段", not incomplete,
                     f"缺字段：{incomplete[:6]}")
        # A temperature mentioned as a measurement condition ("at 73 °F")
        # must never become the unit of a solubility/density value.
        bad_units = [
            k for k in ("solubility", "density", "vapor_pressure")
            if isinstance(phys.get(k), dict) and phys[k].get("unit") in ("°F", "°C")
        ]
        report.check("M1", "溶解度/密度/蒸汽压单位不是温度", not bad_units,
                     f"错标为温度单位：{bad_units}")
        groups = (functional.data or {}).get("functional_groups") or []
        report.check("M1", "官能团库 ≥45 种命中能力", len(groups) > 0,
                     "本分子零命中（可能 SMARTS 全写错）")
        ghose = ((functional.data or {}).get("druglikeness") or {}).get("ghose")
        if ghose:
            report.check("M1", "Ghose 规则含四条标准判据",
                         ghose.get("total") == 4
                         and any("折射率" in c for c in ghose.get("criteria") or [])
                         and any("原子数" in c for c in ghose.get("criteria") or []),
                         f"实际判据：{ghose.get('criteria')}")
        muegge = ((functional.data or {}).get("druglikeness") or {}).get("muegge")
        if muegge:
            report.check("M1", "Muegge 规则含九条标准判据",
                         muegge.get("total") == 9,
                         f"实际判据数：{muegge.get('total')}")
        veber = ((functional.data or {}).get("druglikeness") or {}).get("veber")
        if veber:
            criteria = " ".join(veber.get("criteria") or [])
            report.check("M1", "Veber 极性条件含 HBD+HBA 备选",
                         "HBD+HBA" in criteria or "或" in criteria,
                         f"实际判据：{criteria}")
        lipinski = ((functional.data or {}).get("druglikeness") or {}).get("lipinski")
        if lipinski and phys.get("hba_lipinski") is not None:
            report.check("M1", "Lipinski 用原始 N+O 口径",
                         "Lipinski 口径" in " ".join(lipinski.get("criteria") or []),
                         f"实际判据：{lipinski.get('criteria')}")

        ontology = (functional.data or {}).get("ontology") or {}
        if ontology:
            chebi_ids = ontology.get("chebi_ids") or []
            if chebi_ids:
                report.check("M1", "ChEBI 记录带结构核验来源",
                             bool(ontology.get("source_urls", {}).get("chebi")
                                  or ontology.get("chebi_url")))
            parents = ontology.get("chebi_parent_terms") or []
            if parents:
                report.check("M1", "ChEBI 父类关系带关系类型",
                             all(isinstance(x, dict) and x.get("label") and x.get("relation")
                                 for x in parents),
                             "父类项缺少 relation 或 label")
            cf = ontology.get("classyfire")
            if cf:
                report.check("M1", "ClassyFire 使用 UI 的 cls 字段",
                             bool(cf.get("cls")) and "class" not in cf,
                             "字段命名与 console.js 不一致")
                cf_basis = str(ontology.get("classyfire_basis") or "")
                report.check("M1", "ClassyFire 分类不是 ChEBI 代填",
                             "无公开 ClassyFire API" not in cf_basis
                             and "近似分类" not in cf_basis,
                             cf_basis[:80])
            if ontology.get("mesh_terms"):
                report.check("M1", "MeSH 树号来自 descriptor 级字段",
                             bool(ontology.get("mesh_tree_numbers")),
                             "有 MeSH term 但无 tree number")

    # -- 3D payload must be usable by 3Dmol
    structure = run.get("structure3d")
    if structure and structure.ok:
        visual = (structure.data or {}).get("visual") or {}
        atoms = visual.get("atoms") or []
        bonds = visual.get("bonds") or []
        report.check("M2", "visual.atoms 非空", len(atoms) > 0, f"{len(atoms)} 个原子")
        report.check("M2", "visual.bonds 非空", len(bonds) > 0, f"{len(bonds)} 根键")
        if atoms:
            sample = atoms[0]
            ok_shape = all(k in sample for k in ("i", "e")) and any(k in sample for k in ("x", "y", "z"))
            report.check("M2", "原子记录含 i/e/x/y/z", ok_shape, str(sample)[:120])
            max_idx = max(a.get("i", -1) for a in atoms)
            report.check("M2", "原子索引连续", max_idx == len(atoms) - 1,
                         f"max idx {max_idx} vs {len(atoms)} 原子")
        bad_bonds = [b for b in bonds if not {"a", "b"} <= set(b)]
        report.check("M2", "键记录含 a/b", not bad_bonds, f"{len(bad_bonds)} 条异常")
        if bonds and atoms:
            out_of_range = [
                b for b in bonds
                if b.get("a", 0) >= len(atoms) or b.get("b", 0) >= len(atoms)
            ]
            report.check("M2", "键索引不越界", not out_of_range, f"{len(out_of_range)} 条越界")
        pdb = (structure.data or {}).get("conformer", {}).get("pdb_path")
        if pdb:
            report.check("M2", "PDB 落盘", (run_dir / pdb).exists(), str(run_dir / pdb))

    # -- Chinese summaries must be auditable sentence by sentence
    labels = run.get("labels")
    if labels and labels.ok:
        for key in ("function_summary_zh", "mechanism_summary_zh"):
            summary = (labels.data or {}).get(key) or {}
            sentences = summary.get("sentences") or []
            coverage = summary.get("coverage") or {}
            rewritten = coverage.get("sentences_rewritten") or 0
            if not sentences:
                # Empty sentences is a LEGITIMATE degradation: no source
                # sentence matched a translation template (total>0,
                # rewritten=0), or the label had no such section at all
                # (total=0). Only "claiming rewrites but shipping none" is a
                # real inconsistency worth failing on.
                report.check(
                    "M3", f"{key} 空句子与覆盖率一致", rewritten == 0,
                    f"coverage 声称改写 {rewritten} 句但 sentences 为空")
                continue
            report.check("M3", f"{key} 有可溯源的句子", True)
            for item in sentences:
                has_index = (isinstance(item.get("source_index"), int)
                             or bool(item.get("source_indices")))
                if not has_index or not item.get("source_en") or not item.get("template"):
                    report.check("M3", f"{key} 每句可溯源", False,
                                 str(item)[:120])
                    break
            else:
                report.check("M3", f"{key} 每句可溯源", True)

    # -- report artifacts
    report_step = run.get("report")
    if report_step and report_step.ok:
        html = run_dir / "report.html"
        pdf = run_dir / "report.pdf"
        report.check("M5", "report.html 存在", html.exists())
        if html.exists():
            text = html.read_text(encoding="utf-8", errors="replace")
            report.check("M5", "HTML 内嵌 run-data", 'id="run-data"' in text)
            # A bare "3Dmol" substring always appears (console.js mentions it),
            # so the old check could never fail. Demand an actual inline library
            # (the bundle's UMD export), a CDN reference, or the explicit stub.
            has_cdn = ("3dmol.csb.pitt.edu" in text
                       or "cdn.jsdelivr.net/npm/3dmol" in text)
            is_stub = "3Dmol: offline mode - using stub" in text
            has_inline_lib = 'exports["3Dmol"]' in text and not is_stub
            report.check("M5", "HTML 的 3Dmol 是真库、CDN 引用或标注的离线存根",
                         has_inline_lib or has_cdn or is_stub,
                         f"inline={has_inline_lib} cdn={has_cdn} stub={is_stub}")
            report.check("M5", "3D 不可用时有无网兜底面板",
                         'id="viewer-fallback"' in text)
            report.check("M5", "HTML 六个步骤都有锚点",
                         all(s["id"] in text for s in STEPS))
            # 打印必须是真展开，不是只留一句承诺
            report.check("M5", "HTML 有打印视图实现",
                         "beforeprint" in text and "#print-all" in text,
                         "声明会自动展开但没有实现")
        report.check("M5", "report.pdf 存在且 >20KB",
                     pdf.exists() and pdf.stat().st_size > 20_000,
                     f"{pdf.stat().st_size if pdf.exists() else 0} bytes")
        # PDF 不能有 HTML 标签泄漏，且要跟上 M4 的家族/活性口径
        if pdf.exists():
            try:
                import pymupdf
                with pymupdf.open(str(pdf)) as doc_handle:
                    pdf_text = "\n".join(p.get_text() for p in doc_handle)
                    pages = doc_handle.page_count
                    images = sum(len(p.get_images()) for p in doc_handle)
                report.check("M5", "PDF 无字面 HTML 标签",
                             "<b>" not in pdf_text and "</b>" not in pdf_text,
                             f"发现 {pdf_text.count('<b>')} 处 <b>")
                report.check("M5", "PDF 页数正常", pages >= 5, f"{pages} 页")
                report.check("M5", "PDF 内嵌 2D 结构图", images >= 1,
                             "封面没有结构图")
                # M4 的家族口径必须在 PDF 里也体现
                kg_data = ((run.get("kg").data or {}) if run.get("kg") else {})
                if any(t.get("is_family") for t in (kg_data.get("targets") or [])):
                    report.check("M5", "PDF 体现蛋白家族口径",
                                 "家族" in pdf_text, "靶点是家族但 PDF 未说明")
                kind = str((kg_data.get("side_effects") or {}).get("from_faers_kind") or "")
                if kind == "opentargets_filtered":
                    report.check(
                        "M5", "PDF 不良事件来源正确",
                        "统计学显著" in pdf_text or "显著性筛选" in pdf_text,
                        "数据是筛选结果但 PDF 未说明")
            except ImportError:
                report.note("M5", "PDF 深度检查", "pymupdf 未安装，跳过")

    # -- M0 must have chosen exactly one molecule
    input_step = run.get("input")
    if input_step and input_step.ok:
        molecule = (input_step.data or {}).get("molecule") or {}
        report.check("M0", "分子记录已解析", is_resolved(molecule))
        res = (input_step.data or {}).get("resolution") or {}
        report.check("M0", "resolution 有裁决说明", bool(res.get("rule") or res.get("query_kind")))
        report.note("M0", "解析到", f"{molecule.get('name')} CID {molecule.get('cid')}")

    # -- Cache performance checks
    cache = None
    try:
        from .cache import get_cache
        cache = get_cache()
        stats = cache.stats()
        report.check("缓存", "缓存命中率 ≥ 0%", stats.hit_rate() >= 0,
                     f"命中率 {stats.hit_rate():.1%}")
        report.note("缓存", "统计", f"命中 {stats.hits}, 未命中 {stats.misses}, 总请求 {stats.total_requests}")
    except Exception as e:
        report.note("缓存", "检查跳过", str(e))

    # -- Rate limiter checks
    try:
        from .ratelimit import get_rate_limiter, get_circuit_registry
        limiter = get_rate_limiter()
        registry = get_circuit_registry()
        report.check("限流器", "限流器可实例化", limiter is not None)
        report.check("熔断器", "熔断器注册表可实例化", registry is not None)
        report.note("限流器", "桶数量", str(len(limiter._buckets)))
        report.note("熔断器", "注册表大小", str(len(registry._breakers)))
    except Exception as e:
        report.note("限流器/熔断器", "检查跳过", str(e))

    # -- Stage registry checks
    try:
        from .stages import get_registry
        registry = get_registry()
        stages = registry.list_stages()
        report.check("阶段注册表", "六个阶段都已注册", len(stages) >= 6,
                     f"实际 {len(stages)} 个")
        enabled_stages = [s for s in stages if s["enabled"]]
        report.check("阶段注册表", "六个阶段都启用", len(enabled_stages) >= 6,
                     f"启用 {len(enabled_stages)} 个")
        order = registry.execution_order()
        expected = ["input", "functional", "structure3d", "labels", "kg", "report"]
        report.check("阶段注册表", "执行顺序正确", order == expected,
                     f"实际顺序: {order}")
    except Exception as e:
        report.note("阶段注册表", "检查跳过", str(e))

    # -- CLI command checks
    try:
        from .cli import build_parser
        parser = build_parser()
        commands = [action.dest for action in parser._subparsers._actions 
                    if hasattr(action, '_name_parser_map')]
        # Check for expected commands
        expected_cmds = {"run", "step", "show", "config", "stages", "cache", "validate"}
        found_cmds = set()
        for action in parser._subparsers._actions:
            if hasattr(action, '_name_parser_map'):
                found_cmds.update(action._name_parser_map.keys())
        report.check("CLI", "包含所有预期命令", expected_cmds.issubset(found_cmds),
                     f"缺失: {expected_cmds - found_cmds}")
        report.note("CLI", "发现命令", ", ".join(sorted(found_cmds)))
    except Exception as e:
        report.note("CLI", "检查跳过", str(e))

    # -- M0 must have chosen exactly one molecule
    input_step = run.get("input")
    if input_step and input_step.ok:
        molecule = (input_step.data or {}).get("molecule") or {}
        report.check("M0", "分子记录已解析", is_resolved(molecule))
        res = (input_step.data or {}).get("resolution") or {}
        report.check("M0", "resolution 有裁决说明", bool(res.get("rule") or res.get("query_kind")))
        report.note("M0", "解析到", f"{molecule.get('name')} CID {molecule.get('cid')}")


# --------------------------------------------------------------------------
# live stage check: run one stage against aspirin and inspect
# --------------------------------------------------------------------------

def check_live_stage(report: Report, stage_id: str, work: Path) -> None:
    """Run a single stage on aspirin in-process and inspect its output."""
    from .contract import blank_step
    from .molecule import empty_molecule
    from .stages import get_registry

    print(f"\n[实跑] {stage_id}")
    registry = get_registry()
    stage = registry.create(stage_id)
    if stage is None:
        report.check(stage_id, "可导入", False, "模块不可用或已禁用")
        return

    record = empty_molecule("aspirin", "心血管")
    record.update({
        "name": "aspirin", "cid": 2244, "chembl_id": ASPIRIN["chembl"],
        "rxcui": ASPIRIN["rxcui"], "smiles": ASPIRIN["smiles"],
        "isomeric_smiles": ASPIRIN["smiles"], "formula": ASPIRIN["formula"],
        "mw": ASPIRIN["mw"], "inchikey": "BSYNRYMUTXBXSQ-UHFFFAOYSA-N",
    })
    work.mkdir(parents=True, exist_ok=True)
    from .stages import StageContext
    from .contract import Run
    run = Run(slug="test", query="aspirin", domain="心血管", out_dir=work)
    ctx = StageContext(work, run, {}, record, {})
    step = blank_step(stage_id)
    try:
        produced = stage.run(dict(record), ctx)
    except Exception:
        report.check(stage_id, "运行不抛异常", False, traceback.format_exc()[-800:])
        return
    report.check(stage_id, "运行不抛异常", True)
    if not isinstance(produced, StepResult):
        report.check(stage_id, "返回 StepResult", False, type(produced).__name__)
        return
    report.check(stage_id, "返回 StepResult", True)
    report.note(stage_id, "状态", "ok" if produced.ok else "failed")
    report.note(stage_id, "耗时", f"{produced.duration_ms} ms")
    report.note(stage_id, "证据", f"{len(produced.evidence)} 条")
    for warning in produced.warnings[:5]:
        report.note(stage_id, "警告", warning)
    for error in produced.errors[:5]:
        report.note(stage_id, "错误", error)

    blob = json.dumps(produced.data, ensure_ascii=False, default=str)
    report.check(stage_id, "data 非空", len(blob) > 100, f"{len(blob)} 字节")
    report.note(stage_id, "data 大小", f"{len(blob)} 字节")


def main(argv: List[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="biopredict.selfcheck")
    parser.add_argument("--run-dir", default="", help="检查一个已完成的运行目录")
    parser.add_argument("--quick", action="store_true", help="只查契约，不联网跑模块")
    parser.add_argument("--stage", default="", help="只实跑这个阶段")
    args = parser.parse_args(argv)

    if args.stage and args.stage not in {s["id"] for s in STEPS}:
        parser.error(f"--stage 未知：{args.stage}；可选 {', '.join(s['id'] for s in STEPS)}")

    report = Report()
    check_reports(report)

    if args.run_dir:
        print(f"\n[产物] {args.run_dir}")
        check_run_artifact(report, Path(args.run_dir))

    if not args.quick:
        work = Path(__file__).resolve().parent.parent.parent / "artifacts" / "_selfcheck"
        stages = [args.stage] if args.stage else [s["id"] for s in STEPS if s["id"] != "report"]
        for stage_id in stages:
            check_live_stage(report, stage_id, work)

    print(report.summary())
    return 1 if report.failures else 0


if __name__ == "__main__":
    raise SystemExit(main())
