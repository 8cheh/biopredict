"""Stage 5 — the report: a self-contained HTML console plus a PDF.

Two deliverables from one data source:

* ``report.html`` — the thing the user actually looks at. Six-step console with
  a 3D viewer, three separated side-effect columns, and every fact clickable
  back to its source. Fully self-contained: CSS and JS are inlined, the 2D
  structure is an embedded SVG, and the 3D viewer loads only the pinned 3Dmol
  bundle (inlined instead when offline mode finds a local copy).
* ``report.pdf`` — the printable version, built with reportlab.

Both read only ``Run``: nothing here knows how a stage computed anything.
"""

from __future__ import annotations

import html as html_mod
import json
import os
from pathlib import Path
from typing import Any, Dict, List, Optional

from .contract import Evidence, Run, StepResult, blank_step, StepClock
from .molecule import display_name, identifiers

HERE = Path(__file__).resolve().parent
WEB_DIR = HERE.parent.parent / "web"

# 3Dmol is the only network dependency. Pinned so a CDN change cannot silently
# alter rendering, and paired with a local copy check for offline use. The
# version below is the one the local bundle in .tmp/ reports in its header.
THREEDMOL_VERSION = "3.0.0"
THREEDMOL_CDN = (
    f"https://cdn.jsdelivr.net/npm/3dmol@{THREEDMOL_VERSION}/build/3Dmol-min.js"
)
THREEDMOL_LOCAL = HERE.parent.parent / ".tmp" / "3Dmol-min.js"
THREEDMOL_MIN_BYTES = 100_000


# --------------------------------------------------------------------------
# 2D structure
# --------------------------------------------------------------------------

def structure_svg(record: Dict[str, Any], width: int = 340, height: int = 260) -> str:
    """Render the molecule as an SVG string via RDKit, or '' when unavailable.

    Inlined into the HTML so the console still shows a structure with no
    network and no JavaScript.
    """
    smiles = record.get("isomeric_smiles") or record.get("smiles")
    if not smiles:
        return ""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except Exception:
        return ""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return ""
        try:
            AllChem.Compute2DCoords(mol)
        except Exception:
            pass
        drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
        opts = drawer.drawOptions()
        opts.clearBackground = True
        opts.bondLineWidth = 2
        opts.padding = 0.06
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        svg = drawer.GetDrawingText()
        # strip the XML prolog so it can sit inline in HTML
        if svg.startswith("<?xml"):
            svg = svg[svg.find("?>") + 2:]
        return svg.strip()
    except Exception:
        return ""


# --------------------------------------------------------------------------
# HTML
# --------------------------------------------------------------------------

def _read_web(name: str) -> str:
    path = WEB_DIR / name
    if not path.exists():
        return ""
    return path.read_text(encoding="utf-8")


def _safe_json(payload: Any) -> str:
    """JSON for embedding in a <script> tag: '</' must not close the tag."""
    text = json.dumps(payload, ensure_ascii=False, default=str)
    return text.replace("</", "<\\/")


# Presentation-only fields injected by _docs_payload in older versions. They
# belong in report.html, never in the persisted run.json.
_PRESENTATION_ONLY = {"svg", "sdf_text", "sdf_name", "identifiers"}


def _strip_presentation_fields(run: Run) -> int:
    """Remove presentation-only keys from the live steps before persisting.

    Older runs were written with inline SVG/SDF inside step.data, inflating
    run.json by hundreds of KB. Keep the aggregate a clean data record: the
    HTML is generated from a detached payload and keeps everything it needs.
    """
    removed = 0
    for step in run.steps:
        data = step.data if isinstance(step.data, dict) else None
        if not data:
            continue
        for key in _PRESENTATION_ONLY:
            if key in data:
                del data[key]
                removed += 1
    return removed


def _docs_payload(run: Run) -> Dict[str, Any]:
    """What the console's JS reads: the steps plus the run-level facts.

    This MUST NOT mutate ``run.steps``. The report stage calls this before
    ``write_run()``; if presentation-only fields (inline SVG, SDF molblock)
    were injected into the live steps they would be persisted into run.json,
    bloating it with megabytes of duplicated payload. Everything here works
    on copies of each step's data.
    """
    steps: List[Dict[str, Any]] = []
    for step in run.steps:
        raw = step.to_dict()
        # Keep each step's data, but never ship a traceback or a raw file body.
        data = raw.get("data") or {}
        if isinstance(data, dict):
            data = {k: v for k, v in data.items() if not k.startswith("_traceback")}
            raw["data"] = data
        steps.append(raw)

    # Decorate the input step's COPY with things only the report layer can
    # compute. ``steps[0]`` is already a detached dict from step.to_dict().
    for raw in steps:
        if raw.get("id") != "input" or not raw.get("ok"):
            continue
        data = raw.get("data") or {}
        molecule = data.get("molecule") or {}
        if molecule:
            data.setdefault("identifiers", identifiers(molecule))
            svg = structure_svg(molecule)
            if svg:
                data["svg"] = svg
        break

    # The 3D viewer wants a molblock, not a coordinate list: SDF carries the
    # bond orders (4 = aromatic) that 3Dmol parses natively. Embedding it means
    # the data is in the page; only the 3Dmol library comes from elsewhere.
    for raw in steps:
        if raw.get("id") != "structure3d" or not raw.get("ok"):
            continue
        data = raw.get("data") or {}
        sdf_path = (data.get("conformer") or {}).get("sdf_path")
        if not sdf_path:
            for candidate in ("structure.sdf", "structure.pdb"):
                if (run.out_dir / candidate).exists():
                    sdf_path = candidate
                    break
        if sdf_path:
            path = run.out_dir / sdf_path
            if path.exists() and path.suffix.lower() == ".sdf":
                try:
                    text = path.read_text(encoding="utf-8", errors="replace")
                except OSError:
                    text = ""
                if text.strip():
                    data["sdf_text"] = text
                    data["sdf_name"] = path.name
        break

    return {
        "slug": run.slug,
        "query": run.query,
        "domain": run.domain,
        "created_at": run.created_at,
        "steps": steps,
    }


def _evidence_by_step(run: Run) -> List[Dict[str, str]]:
    rows: List[Dict[str, str]] = []
    seen = set()
    for step in run.steps:
        for ev in step.evidence:
            key = (step.id, ev.source, ev.url, ev.note)
            if key in seen:
                continue
            seen.add(key)
            rows.append({
                "step": step.id, "source": ev.source, "url": ev.url,
                "note": ev.note, "retrieved": ev.retrieved,
            })
    return rows


def _local_threedmol() -> Optional[str]:
    """The local 3Dmol bundle, when it is a real one (not a failed download)."""
    try:
        if not THREEDMOL_LOCAL.exists():
            return None
        if THREEDMOL_LOCAL.stat().st_size < THREEDMOL_MIN_BYTES:
            return None
        text = THREEDMOL_LOCAL.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    # A bundle containing '</script' or '<!--' cannot sit inline in HTML: the
    # browser would close the tag (or start a comment) in the middle of it.
    lowered = text.lower()
    if "</script" in lowered or "<!--" in lowered:
        return None
    return text


def _threedmol_mode(offline: bool = False) -> str:
    """How the 3Dmol library will be delivered: inline, stub or cdn.

    Offline mode is the only place a local bundle is inlined: a normal report
    keeps the pinned CDN tag, so the checked-in example artifact does not
    redistribute a third-party bundle.
    """
    if offline:
        return "inline" if _local_threedmol() is not None else "stub"
    return "cdn"


def _threedmol_tag(offline: bool = False) -> str:
    """The 3Dmol script tag: pinned CDN, inline bundle or offline stub.

    The viewer shows its own fallback panel when ``$3Dmol`` is undefined, so
    the CDN tag is safe even when it cannot load.
    """
    mode = _threedmol_mode(offline)
    if mode == "inline":
        return f"<script>\n{_local_threedmol()}\n</script>"
    if mode == "stub":
        # Minimal stub: enough of the API for console.js not to throw.
        return """
<script>
window.$3Dmol = {
  createViewer: function() {
    return {
      addModel: function() { return this; },
      setStyle: function() { return this; },
      addStyle: function() { return this; },
      zoomTo: function() { return this; },
      render: function() { return this; },
      spin: function() { return this; },
    };
  }
};
console.log("3Dmol: offline mode - using stub");
</script>"""
    return f'<script src="{THREEDMOL_CDN}" onerror="window.__3dmolFailed=1"></script>'


def build_html(run: Run, *, inline_assets: bool = True, offline: bool = False) -> str:
    """Assemble report.html from the run plus the web/ assets.
    
    Args:
        run: The Run object to render
        inline_assets: Whether to inline CSS/JS or reference external files
        offline: Whether to generate offline-capable HTML (local 3Dmol
            bundle or stub, no external deps)
    """
    css = _read_web("console.css") if inline_assets else ""
    js = _read_web("console.js") if inline_assets else ""
    payload = _docs_payload(run)
    molecule = {}
    input_step = run.get("input")
    if input_step and input_step.ok:
        molecule = (input_step.data or {}).get("molecule") or {}
    title = display_name(molecule) if molecule else run.query
    evidence = _evidence_by_step(run)

    css_tag = f"<style>\n{css}\n</style>" if css else \
        '<link rel="stylesheet" href="console.css">'
    js_tag = f"<script>\n{js}\n</script>" if js else '<script src="console.js"></script>'

    total_ms = sum(s.duration_ms for s in run.steps)
    ok_count = sum(1 for s in run.steps if s.ok and not s.skipped)
    warn_count = sum(1 for s in run.steps if s.ok and s.warnings)
    fail_count = sum(1 for s in run.steps if not s.ok and not s.skipped)

    # The banner must agree with whatever the numeric side-effect data actually
    # is — hard-coding "FAERS report counts" contradicted the OpenTargets-filtered
    # data this pipeline usually gets.
    kg_step = run.get("kg")
    se_block = ((kg_step.data or {}).get("side_effects") or {}) if kg_step and kg_step.ok else {}
    se_labels = _side_effect_labels(se_block)
    dual_faers = bool(se_block.get("from_opentargets_filtered")
                      or se_block.get("from_openfda_raw"))
    se_reading = (
        "不良事件数据（同时列出 OpenTargets 显著性筛选与 openFDA 原始报告，两者不可互比）"
        if dual_faers else se_labels["how_to_read"]
    )
    banner = (
        '<div class="banner"><div class="banner-inner">'
        '<span>⚖</span><div>'
        '<b>这份报告怎么读</b> —— 预测值都标注了算法（Crippen / Ertl TPSA / ETKDG / MMFF94s），'
        '不要当成实测值。副作用分三栏：<b>说明书列明</b>、'
        f'<b>{html_mod.escape(se_reading)}</b>、'
        '<b>机制延伸候选</b>（药理作用的延伸，未经临床验证）。'
        '蛋白家族靶点（如 COX = PTGS1 + PTGS2）并列展示全部成员，不取单一基因代表；'
        '亲和力按靶点分组统计，不跨靶点求中位数。'
        '<b>空白表示数据源没有提供，不是「没有这种性质」</b>，本工具不会用记忆填补。'
        '每条事实都能点回原始来源。'
        '</div></div></div>'
    )

    parts = [
        '<!DOCTYPE html>',
        '<html lang="zh-CN">',
        '<head>',
        '<meta charset="utf-8">',
        '<meta name="viewport" content="width=device-width, initial-scale=1">',
        f'<title>BioPredict · {html_mod.escape(str(title))}</title>',
        css_tag,
        '</head>',
        '<body>',
        '<header class="topbar"><div class="topbar-inner">',
        '<div class="brand"><div class="brand-mark"></div>',
        '<div class="brand-text"><div class="brand-name">BioPredict</div>',
        '<div class="brand-sub">药物分子六段分析</div></div></div>',
        '<div style="flex:1 1 260px;min-width:0">',
        '<div class="mol-name" style="font-size:21px" id="top-mol-name">',
        html_mod.escape(str(title)), '</div>',
        '<div class="query-strip" id="query-strip"></div>',
        '</div>',
        '<div class="topbar-meta">',
        f'<span class="pill ok">{ok_count} 步成功</span>',
        (f'<span class="pill warn">{warn_count} 步警告</span>' if warn_count else ''),
        (f'<span class="pill fail">{fail_count} 步失败</span>' if fail_count else ''),
        f'<span class="pill info">{total_ms} ms</span>',
        '</div></div></header>',
        banner,
        '<div class="layout">',
        '<aside class="rail"><div class="rail-card">',
        '<div class="rail-head"><h2>分析步骤</h2></div>',
        '<div class="stepper" id="stepper" role="tablist"></div>',
        '<div class="rail-foot"><span>↑ ↓ 方向键切换步骤</span>',
        f'<span>{len(evidence)} 条数据来源</span></div>',
        '</div></aside>',
        '<main class="stage" id="panel-host"></main>',
        '</div>',
        '<footer class="foot">',
        'BioPredict · 数据来自 PubChem / ChEMBL / DailyMed / openFDA / RxNorm / ChEBI / '
        'OpenTargets / ARAX，本地化学计算由 RDKit 完成。',
        '仅供研究与学习，不构成医疗建议。',
        '</footer>',
        f'<script id="run-data" type="application/json">{_safe_json(payload)}</script>',
        _threedmol_tag(offline),
        js_tag,
        '</body></html>',
    ]
    return "\n".join(parts)


# --------------------------------------------------------------------------
# PDF
# --------------------------------------------------------------------------

def structure_png(record: Dict[str, Any], width: int = 480, height: int = 340) -> bytes:
    """Render the molecule to PNG bytes for the PDF.

    reportlab cannot consume an inline SVG, and shipping the SVG and then
    dropping it (which is what the first version did — it computed the SVG, found
    it non-empty, and never drew it) leaves a cover page with no structure at all.
    RDKit writes PNG directly, so no new dependency is needed.
    """
    smiles = record.get("isomeric_smiles") or record.get("smiles")
    if not smiles:
        return b""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except Exception:
        return b""
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is None:
            return b""
        try:
            AllChem.Compute2DCoords(mol)
        except Exception:
            pass
        drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
        opts = drawer.drawOptions()
        opts.clearBackground = True
        opts.bondLineWidth = 2
        opts.padding = 0.06
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        return drawer.GetDrawingText() or b""
    except Exception:
        return b""


def _register_cjk_font() -> Optional[str]:
    """Register a CJK-capable font; returns the registered name or None.

    Four levels of fallback, because a PDF with boxes instead of Chinese is useless:
    1. Windows system fonts (Microsoft YaHei, SimHei, SimSun)
    2. macOS system fonts (PingFang)
    3. Linux Noto fonts (Noto Sans CJK)
    4. reportlab's built-in STSong-Light CID font (no file needed)
    5. DejaVu Sans (last resort, may not have full CJK coverage)
    """
    try:
        from reportlab.pdfbase import pdfmetrics
        from reportlab.pdfbase.ttfonts import TTFont
    except Exception:
        return None

    # Extended font candidates with more paths
    candidates = [
        # Windows
        ("BioCJK", r"C:\Windows\Fonts\msyh.ttc"),
        ("BioCJK", r"C:\Windows\Fonts\msyh.ttf"),
        ("BioCJK", r"C:\Windows\Fonts\msyhbd.ttc"),
        ("BioCJK", r"C:\Windows\Fonts\simhei.ttf"),
        ("BioCJK", r"C:\Windows\Fonts\simhei.ttc"),
        ("BioCJK", r"C:\Windows\Fonts\simsun.ttc"),
        ("BioCJK", r"C:\Windows\Fonts\simsun.ttf"),
        ("BioCJK", r"C:\Windows\Fonts\msjh.ttc"),
        ("BioCJK", r"C:\Windows\Fonts\msjhbd.ttc"),
        # macOS
        ("BioCJK", "/System/Library/Fonts/PingFang.ttc"),
        ("BioCJK", "/System/Library/Fonts/STHeiti Light.ttc"),
        ("BioCJK", "/System/Library/Fonts/Hiragino Sans GB.ttc"),
        ("BioCJK", "/Library/Fonts/Arial Unicode.ttf"),
        # Linux - Noto fonts
        ("BioCJK", "/usr/share/fonts/truetype/noto/NotoSansCJK-Regular.ttc"),
        ("BioCJK", "/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc"),
        ("BioCJK", "/usr/share/fonts/truetype/noto/NotoSansSC-Regular.otf"),
        ("BioCJK", "/usr/share/fonts/truetype/noto/NotoSansTC-Regular.otf"),
        ("BioCJK", "/usr/share/fonts/opentype/noto/NotoSansSC-Regular.otf"),
        ("BioCJK", "/usr/share/fonts/truetype/dejavu/DejaVuSans.ttf"),
    ]
    for name, path in candidates:
        if not os.path.exists(path):
            continue
        try:
            if path.lower().endswith(".ttc") or path.lower().endswith(".otf"):
                pdfmetrics.registerFont(TTFont(name, path, subfontIndex=0))
            else:
                pdfmetrics.registerFont(TTFont(name, path))
            return name
        except Exception:
            continue

    # CID fallback (built into reportlab)
    try:
        from reportlab.pdfbase.cidfonts import UnicodeCIDFont
        pdfmetrics.registerFont(UnicodeCIDFont("STSong-Light"))
        return "STSong-Light"
    except Exception:
        pass

    # Last resort: try DejaVu Sans which reportlab includes
    try:
        from reportlab.pdfbase.pdfmetrics import getFont
        getFont("DejaVuSans")
        return "DejaVuSans"
    except Exception:
        pass

    return None


def _side_effect_labels(se: Dict[str, Any]) -> Dict[str, str]:
    """Titles and notes for the numeric side-effect column, driven by its source.

    Hard-coding "FAERS report counts" was wrong once the data became
    OpenTargets' statistically filtered set. Both the HTML banner and the PDF
    read from here now.
    """
    kind = str(se.get("from_faers_kind") or "none")
    if kind == "opentargets_filtered":
        return {
            "title": "统计学显著的不良事件",
            "kicker": "ADVERSE EVENTS",
            "caption": "OpenTargets 基于 FAERS 做统计显著性筛选后的结果（非原始全量计数）",
            "pdf_title": "副作用 · 统计学显著的不良事件（OpenTargets 基于 FAERS 筛选）",
            "disclaimer": (
                "本栏来自 OpenTargets 基于 FAERS 做统计学显著性筛选后的结果："
                "只有报告数超过其临界值的事件才被保留，因此这是「有统计学信号的报告计数」，"
                "既不是原始全量计数，也不是发生率，仍不能用于比较不同药物的风险。"),
            "how_to_read": "统计学显著的不良事件（OpenTargets 对 FAERS 筛选后的结果，不是原始计数）",
        }
    if kind == "openfda_raw":
        return {
            "title": "FAERS 报告计数",
            "kicker": "FAERS",
            "caption": "openFDA 不良事件系统（自发性上报的原始计数，非发生率）",
            "pdf_title": "副作用 · FAERS 报告计数（原始计数，非发生率）",
            "disclaimer": (
                "FAERS 报告计数是自发性不良事件上报的原始条数，不是发生率，"
                "受上报偏倚、用药人数与上市时间影响，不能用于比较不同药物的风险。"),
            "how_to_read": "FAERS 报告计数（自发性上报的原始条数，不是发生率）",
        }
    return {
        "title": "不良事件计数",
        "kicker": "ADVERSE EVENTS",
        "caption": "未取得不良事件数据",
        "pdf_title": "副作用 · 不良事件（未取得）",
        "disclaimer": "数据源未提供不良事件计数。",
        "how_to_read": "不良事件计数（本药未取得）",
    }


def build_pdf(run: Run, out_path: Path) -> bool:
    """Write a printable report. Returns True when the PDF was produced."""
    try:
        from reportlab.lib import colors
        from reportlab.lib.enums import TA_LEFT
        from reportlab.lib.pagesizes import A4
        from reportlab.lib.styles import ParagraphStyle, getSampleStyleSheet
        from reportlab.lib.units import mm
        from reportlab.platypus import (
            KeepTogether, PageBreak, Paragraph, SimpleDocTemplate, Spacer, Table, TableStyle,
        )
    except Exception:
        return False

    font = _register_cjk_font()
    if not font:
        return False

    styles = getSampleStyleSheet()
    h1 = ParagraphStyle("h1", parent=styles["Heading1"], fontName=font, fontSize=20,
                        leading=26, spaceAfter=6, textColor=colors.HexColor("#12233b"))
    h2 = ParagraphStyle("h2", parent=styles["Heading2"], fontName=font, fontSize=13.5,
                        leading=18, spaceBefore=14, spaceAfter=6,
                        textColor=colors.HexColor("#1c3a5e"))
    body = ParagraphStyle("body", parent=styles["BodyText"], fontName=font, fontSize=9.2,
                          leading=14, alignment=TA_LEFT, textColor=colors.HexColor("#182430"))
    small = ParagraphStyle("small", parent=body, fontSize=7.8, leading=11,
                           textColor=colors.HexColor("#5a6b7d"))
    mono = ParagraphStyle("mono", parent=body, fontSize=7.6, leading=10.5,
                          textColor=colors.HexColor("#33475c"))

    story: List[Any] = []
    molecule: Dict[str, Any] = {}
    input_step = run.get("input")
    if input_step and input_step.ok:
        molecule = (input_step.data or {}).get("molecule") or {}

    def para(text: str, style=body) -> Paragraph:
        """A paragraph of plain text: everything is escaped, no markup allowed."""
        return Paragraph(html_mod.escape(str(text)).replace("\n", "<br/>"), style)

    def rich(label: str, text: str, style=body) -> Paragraph:
        """A bold label followed by escaped text.

        Splitting them is what fixes the ``<b>`` tags appearing literally in the
        PDF: previously the whole string went through escape(), tags included.
        """
        return Paragraph(
            f"<b>{html_mod.escape(str(label))}</b>："
            + html_mod.escape(str(text)).replace("\n", "<br/>"),
            style,
        )

    def table(rows: List[List[str]], widths: Optional[List[float]] = None,
              header: bool = False) -> Table:
        data = [[Paragraph(html_mod.escape(str(c)), small) for c in row] for row in rows]
        tbl = Table(data, colWidths=widths, repeatRows=1 if header else 0)
        cmds = [
            ("GRID", (0, 0), (-1, -1), 0.35, colors.HexColor("#c8d2de")),
            ("VALIGN", (0, 0), (-1, -1), "TOP"),
            ("LEFTPADDING", (0, 0), (-1, -1), 4),
            ("RIGHTPADDING", (0, 0), (-1, -1), 4),
            ("TOPPADDING", (0, 0), (-1, -1), 3),
            ("BOTTOMPADDING", (0, 0), (-1, -1), 3),
        ]
        if header:
            cmds += [
                ("BACKGROUND", (0, 0), (-1, 0), colors.HexColor("#e8eef6")),
                ("FONTNAME", (0, 0), (-1, 0), font),
            ]
        tbl.setStyle(TableStyle(cmds))
        return tbl

    # ---- cover
    story.append(Spacer(1, 26 * mm))
    story.append(Paragraph("BioPredict 药物分子分析报告", h1))
    story.append(Spacer(1, 4 * mm))
    story.append(Paragraph(f"<b>{html_mod.escape(display_name(molecule) or run.query)}</b>", h2))
    story.append(Spacer(1, 2 * mm))
    cover_rows = [
        ["查询输入", run.query],
        ["治疗领域", run.domain or "未指定"],
        ["分子式", molecule.get("formula") or "—"],
        ["分子量", f"{molecule.get('mw')} g/mol" if molecule.get("mw") else "—"],
        ["生成时间", run.created_at.replace("T", " ")[:19]],
        ["产物目录", str(run.out_dir)],
    ]
    if molecule.get("isomeric_smiles"):
        cover_rows.append(["SMILES", molecule["isomeric_smiles"]])
    if molecule.get("inchikey"):
        cover_rows.append(["InChIKey", molecule["inchikey"]])
    story.append(table(cover_rows, widths=[32 * mm, 130 * mm]))

    png_bytes = structure_png(molecule, 520, 360)
    if png_bytes:
        try:
            from reportlab.platypus import Image as RLImage
            png_path = Path(run.out_dir) / "_structure.png"
            try:
                png_path.write_bytes(png_bytes)
                story.append(Spacer(1, 3 * mm))
                story.append(RLImage(str(png_path), width=110 * mm, height=76 * mm))
                story.append(para("2D 结构式（RDKit 生成）", small))
            except OSError:
                story.append(para("（2D 结构式写入失败）", small))
        except Exception:
            story.append(para("（2D 结构式渲染失败）", small))
    else:
        story.append(Spacer(1, 4 * mm))
        story.append(para("（2D 结构式不可用）", small))

    # ---- how to read
    story.append(PageBreak())
    story.append(Paragraph("如何读这份报告", h2))
    for line in [
        "预测值都标注了产生它的算法（RDKit Crippen logP、Ertl TPSA、ETKDG 构象、MMFF94s 优化），"
        "不要当成实验实测值。",
        "副作用分三类，互不合并：说明书列明（监管文本）、不良事件计数（OpenTargets 显著性筛选"
        "结果与 openFDA 原始报告分别标注；都是报告计数，不是发生率，不可用于比较药物风险）、"
        "机制延伸候选（由已记录的药理机制外推，未经临床验证，不是独立图推理）。",
        "空白表示该数据源没有提供，不代表「没有这种性质」。本工具不用记忆填补缺失值。",
        "每条外部事实在附录里都有来源链接，那是本次真的请求成功的地址。",
    ]:
        story.append(para("• " + line))
        story.append(Spacer(1, 1.5 * mm))

    # ---- one section per stage
    SECTION_TITLES = {
        "input": "一、输入解析与分子标识",
        "functional": "二、官能团、物化性质与化学本体",
        "structure3d": "三、三维构象与几何",
        "labels": "四、说明书与类似药物",
        "kg": "五、知识图谱：靶点、机理与副作用",
        "report": "六、产物",
    }

    for step in run.steps:
        story.append(PageBreak())
        story.append(Paragraph(SECTION_TITLES.get(step.id, step.title), h2))
        state = "跳过" if step.skipped else ("成功" if step.ok else "失败")
        if step.ok and step.warnings:
            state = "成功（有警告）"
        story.append(para(f"状态 {state} · 耗时 {step.duration_ms} ms · 证据 {len(step.evidence)} 条", small))
        story.append(Spacer(1, 2 * mm))
        story.extend(_pdf_body(step.id, step, para, table, small,
                               font, colors, rich))

    # ---- evidence appendix
    evidence = _evidence_by_step(run)
    if evidence:
        story.append(PageBreak())
        story.append(Paragraph("附录：数据来源", h2))
        story.append(para("本报告引用到的全部外部来源。", small))
        story.append(Spacer(1, 2 * mm))
        rows = [["步骤", "来源", "说明", "链接"]]
        for ev in evidence:
            rows.append([ev["step"], ev["source"], ev["note"] or "",
                         ev["url"] or "本地计算"])
        story.append(table(rows, widths=[20 * mm, 34 * mm, 48 * mm, 60 * mm], header=True))

    try:
        doc = SimpleDocTemplate(
            str(out_path), pagesize=A4,
            leftMargin=16 * mm, rightMargin=16 * mm,
            topMargin=16 * mm, bottomMargin=16 * mm,
            title=f"BioPredict {display_name(molecule) or run.query}",
            author="BioPredict",
        )
        doc.build(story)
        return out_path.exists() and out_path.stat().st_size > 1000
    except Exception:
        return False


def _pdf_body(
    step_id: str, step: StepResult, para, table, small, font, colors, rich=None
) -> List[Any]:
    """Per-stage PDF body. Text and tables only: 3D interaction stays in HTML."""
    from reportlab.platypus import Spacer
    from reportlab.lib.units import mm

    out: List[Any] = []
    data = step.data or {}

    if rich is None:
        # standalone use (tests): fall back to a labelled paragraph
        def rich(label: str, text: str, style=None) -> Any:
            return para(f"{label}：{text}", style or small)

    def add_spacer(h: float = 1.5) -> None:
        out.append(Spacer(1, h * mm))

    if step.errors:
        for err in step.errors[:4]:
            out.append(para("✘ " + str(err), small))
        add_spacer()

    if step_id == "input":
        molecule = data.get("molecule") or {}
        res = data.get("resolution") or {}
        ids = identifiers(molecule)
        if ids:
            out.append(table([["数据库", "标识符"]] + [[i["label"], i["value"]] for i in ids],
                             widths=[30 * mm, 130 * mm], header=True))
            add_spacer()
        if res.get("rule"):
            out.append(para("裁决说明：" + str(res["rule"])))
            add_spacer()
        cands = res.get("candidates") or []
        if cands:
            out.append(table([["候选", "来源", "得分"]] +
                             [[str(c.get("name") or c.get("id") or "—"),
                               str(c.get("source") or ""), str(c.get("score") or "")]
                              for c in cands[:12]],
                             widths=[80 * mm, 40 * mm, 26 * mm], header=True))

    elif step_id == "functional":
        groups = data.get("functional_groups") or []
        if groups:
            out.append(para(f"官能团（{len(groups)} 类）"))
            add_spacer(1)
            out.append(table([["官能团", "数量", "类别", "极性", "意义"]] +
                             [[str(g.get("name") or ""),
                               str(g.get("count") or 1),
                               str(g.get("category") or ""),
                               str(g.get("polarity") or ""),
                               str(g.get("description") or "")[:90]]
                              for g in groups[:20]],
                             widths=[34 * mm, 12 * mm, 26 * mm, 22 * mm, 66 * mm], header=True))
            add_spacer()

        phys = data.get("physchem") or {}
        rows = [["性质", "值", "依据", "方法"]]
        for key, value in phys.items():
            if key.startswith("_"):
                continue
            if isinstance(value, dict):
                show = value.get("value")
                unit = value.get("unit") or ""
                rows.append([str(value.get("label") or key),
                             f"{show} {unit}".strip() if show is not None else "—",
                             {"measured": "实测", "predicted": "预测",
                              "heuristic": "启发式"}.get(str(value.get("basis")), "未获取"),
                             str(value.get("method") or "")[:46]])
            elif isinstance(value, (int, float)) and not isinstance(value, bool):
                rows.append([key, str(value), "预测", "RDKit"])
        if len(rows) > 1:
            out.append(para("物化性质"))
            add_spacer(1)
            out.append(table(rows, widths=[40 * mm, 32 * mm, 18 * mm, 70 * mm], header=True))
            add_spacer()

        dl = data.get("druglikeness") or {}
        drows = [["规则", "结果", "违反数"]]
        for key in ("lipinski", "veber", "egan", "ghose", "muegge"):
            rule = dl.get(key)
            if not rule:
                continue
            drows.append([str(rule.get("name") or key),
                          "通过" if rule.get("pass") else "未通过",
                          f"{rule.get('violations', 0)}/{rule.get('total', 0)}"])
        if dl.get("qed") is not None:
            drows.append(["QED", str(dl["qed"]), ""])
        if len(drows) > 1:
            out.append(table(drows, widths=[70 * mm, 40 * mm, 30 * mm], header=True))
            add_spacer()

        alerts = data.get("alerts") or []
        if alerts:
            out.append(table([["结构警报", "级别", "说明"]] +
                             [[str(a.get("name") or ""), str(a.get("level") or ""),
                               str(a.get("note") or "")[:80]] for a in alerts[:10]],
                             widths=[46 * mm, 22 * mm, 92 * mm], header=True))

        ontology = data.get("ontology") or {}
        if ontology:
            chebi_ids = ontology.get("chebi_ids") or []
            chebi_parents = ontology.get("chebi_parents") or []
            chebi_roles = ontology.get("chebi_roles") or []
            mesh_terms = ontology.get("mesh_terms") or []
            mesh_trees = ontology.get("mesh_tree_numbers") or []
            cf = ontology.get("classyfire") or {}
            atc = ontology.get("atc") or []
            rows = []
            if chebi_ids:
                rows.append(["ChEBI", str(ontology.get("chebi_label") or "") + " · " + ", ".join(chebi_ids)])
            if chebi_parents:
                rows.append(["ChEBI 直接父类", "；".join(chebi_parents)])
            if chebi_roles:
                rows.append(["ChEBI 作用注释", "；".join(
                    str(r.get("label") if isinstance(r, dict) else r) for r in chebi_roles[:12])
                    + ("（不等同于批准适应症）")])
            if cf:
                taxonomy = " / ".join(str(cf.get(k)) for k in ("kingdom", "superclass", "cls", "subclass", "direct_parent") if cf.get(k))
                if taxonomy:
                    rows.append(["ClassyFire 分类", taxonomy])
            if mesh_terms:
                rows.append(["MeSH", ", ".join(mesh_terms)])
            if mesh_trees:
                rows.append(["MeSH 树号", "；".join(mesh_trees)])
            for descriptor in (ontology.get("mesh_descriptors") or [])[:2]:
                broader = descriptor.get("broader_descriptors") or []
                actions = descriptor.get("pharmacological_actions") or []
                if broader:
                    rows.append(["MeSH 上位 descriptor", "；".join(
                        str(x.get("label") or x.get("id") or "") for x in broader)])
                if actions:
                    rows.append(["MeSH 药理作用标引", "；".join(
                        str(x.get("label") or x.get("id") or "") for x in actions)])
            if atc:
                rows.append(["ATC", "；".join(f"{x.get('code')} {x.get('meaning')}" for x in atc[:8])])
            if rows:
                out.append(para("化学本体分类"))
                add_spacer(1)
                out.append(table([["本体", "结果"]] + rows, widths=[38 * mm, 122 * mm], header=True))
                if ontology.get("classyfire_basis"):
                    add_spacer(1)
                    out.append(para(str(ontology["classyfire_basis"]), small))
                add_spacer()

    elif step_id == "structure3d":
        conf = data.get("conformer") or {}
        geo = data.get("geometry") or {}
        cv = data.get("cross_validation") or {}
        rows = [["项目", "值"]]
        for label, value in [
            ("构象来源", conf.get("source")),
            ("原子数", conf.get("total_atom_count") or conf.get("atom_count")),
            ("嵌入算法", conf.get("embed_method") or conf.get("method")),
            ("力场", conf.get("energy_ff") or conf.get("embed_ff")),
            ("构象能量", f"{conf.get('energy_kcal')} kcal/mol" if conf.get("energy_kcal") else None),
            ("回转半径 Rg", f"{geo.get('radius_of_gyration')} Å" if geo.get("radius_of_gyration") else None),
            ("非球度", geo.get("asphericity")),
            ("形状", geo.get("shape")),
            ("惯性分类", geo.get("inertia_class")),
            ("RMSD 交叉验证", f"{cv.get('rmsd_angstrom')} Å" if cv.get("rmsd_angstrom") else None),
            ("构象判定", cv.get("verdict")),
        ]:
            if value is not None and value != "":
                rows.append([label, str(value)])
        if len(rows) > 1:
            out.append(table(rows, widths=[46 * mm, 114 * mm], header=True))
            add_spacer()
        if conf.get("pdb_path"):
            out.append(para(f"三维结构文件：{conf['pdb_path']}（与 HTML 控制台同目录）", small))

    elif step_id == "labels":
        # 中文改写优先；两者都给出时以改写为正文、原文作对照
        zh_fn = data.get("function_summary_zh") or {}
        zh_mech = data.get("mechanism_summary_zh") or {}
        if zh_fn.get("text") or data.get("function_summary"):
            out.append(rich("功能", zh_fn.get("text") or data.get("function_summary") or ""))
            add_spacer(1)
            cov = zh_fn.get("coverage") or {}
            if cov.get("sentences_total"):
                out.append(para(
                    f"逐句改写覆盖 {cov.get('sentences_rewritten')}/"
                    f"{cov.get('sentences_total')} 句；未覆盖的句子不译，不做意译。", small))
                add_spacer(1)
        if zh_mech.get("text") or data.get("mechanism_summary"):
            out.append(rich("机制", zh_mech.get("text") or data.get("mechanism_summary") or ""))
            add_spacer(1)
            cov = zh_mech.get("coverage") or {}
            if cov.get("sentences_total"):
                out.append(para(
                    f"逐句改写覆盖 {cov.get('sentences_rewritten')}/"
                    f"{cov.get('sentences_total')} 句；未覆盖的句子不译，不做意译。", small))
                add_spacer(1)
        out.append(para(
            "以上文字只改写自本次真的抓到的说明书文本，每句可回溯到原文；"
            "未使用模型记忆补药理。", small))
        add_spacer()

        label = data.get("label") or {}
        sections = label.get("sections") or {}
        titles = {
            "indications": "适应症", "mechanism_of_action": "作用机制",
            "adverse_reactions": "不良反应", "warnings": "警告",
            "contraindications": "禁忌症", "drug_interactions": "相互作用",
        }
        for key, title in titles.items():
            text = sections.get(key)
            if not text:
                continue
            joined = " ".join(text) if isinstance(text, list) else str(text)
            out.append(rich(title, joined[:700]))
            add_spacer(1)

        # 缺失的节：区分「该标签本就没有」与「抓取失败」
        missing = label.get("missing_reasons") or {}
        doc_property = label.get("missing_is_document_property") is True
        missing_lines = []
        for key, info in missing.items():
            status = str((info or {}).get("status") or "")
            name = titles.get(key, key)
            if status == "not_in_label":
                missing_lines.append(
                    f"{name}：该说明书本身不含此节"
                    + ("（文档属性，非抓取失败）" if doc_property else ""))
            elif status == "fetch_failed":
                missing_lines.append(
                    f"{name}：抓取失败 —— {(info or {}).get('note') or ''}")
            elif status == "empty_section":
                missing_lines.append(f"{name}：节存在但无正文")
        if missing_lines:
            for line in missing_lines[:6]:
                out.append(para("· " + line, small))
            add_spacer()

        sims = data.get("similar_drugs") or []
        sim_meta = data.get("similar_drugs_meta") or {}
        if sims:
            counts = sim_meta.get("counts") or {}
            out.append(para(
                f"类似药物（{len(sims)} 个结构邻居）"
                + (f"：已上市 {counts.get('approved', 0)}、"
                   f"在研 {counts.get('investigational', 0)}、"
                   f"无药物记录 {counts.get('no_drug_record', 0)}"
                   if counts else "")))
            add_spacer(1)
            named = sim_meta.get("named_drugs") or []
            if named:
                out.append(para("已核实的同类药物：" + "、".join(
                    f"{x.get('name')}（{(x.get('drug_status') or '')}，"
                    f"{x.get('similarity')}）" for x in named[:8]), small))
                add_spacer(1)
            status_text = {"approved": "已上市", "investigational": "在研",
                           "no_drug_record": "无药物记录"}
            rows = []
            for s in sims[:16]:
                status = str(s.get("drug_status") or "no_drug_record")
                rows.append([
                    str(s.get("name") or "")[:38],
                    status_text.get(status, status),
                    str(s.get("similarity") or ""),
                    str(s.get("note") or (s.get("scaffold_shared") and "共享骨架" or ""))[:46],
                ])
            out.append(table([["药物", "状态", "相似度", "关系"]] + rows,
                             widths=[56 * mm, 24 * mm, 18 * mm, 62 * mm], header=True))
            add_spacer()
            out.append(para(
                "药物状态只用可核实记录判定（ChEMBL 有分子记录＝药物，"
                "max_phase 4 或有 ATC＝已上市），不靠名字猜；"
                "无药物记录者多为合成中间体或代谢物。", small))

    elif step_id == "kg":
        targets = data.get("targets") or []
        if targets:
            out.append(para(f"靶点（{len(targets)} 个）"))
            add_spacer(1)
            # Mirror the console's columns: a family target must not read as a
            # single gene, and a single-measurement affinity must not read as a
            # reliable number. Keeping the PDF and HTML in step matters because
            # readers treat the PDF as the citable artefact.
            rows = [["靶点", "类型", "作用", "活性", "来源"]]
            for t in targets[:14]:
                name = str(t.get("protein") or t.get("gene") or "")
                genes = [g for g in (t.get("genes") or []) if g]
                if t.get("is_family"):
                    name += " 家族：" + (" + ".join(genes[:4]) if genes else "—")
                elif t.get("gene"):
                    name = str(t["gene"])
                affinity = t.get("affinity") or {}
                if affinity:
                    act = (f"{affinity.get('median')} {affinity.get('unit')}"
                           f" (n={affinity.get('n')})")
                    if affinity.get("low_sample"):
                        act += " 样本不足"
                    organisms = affinity.get("organisms") or []
                    if organisms:
                        act += " " + "/".join(organisms[:2])
                else:
                    act = str(t.get("affinity_text") or "—")
                rows.append([
                    name[:46],
                    str(t.get("target_type") or "—")[:24],
                    str(t.get("action_type") or ""),
                    act[:52],
                    str(t.get("source") or ""),
                ])
            out.append(table(rows, widths=[52 * mm, 26 * mm, 24 * mm, 40 * mm, 18 * mm],
                             header=True))
            add_spacer()

            families = [t for t in targets if t.get("is_family")]
            if families:
                out.append(para(
                    "蛋白家族靶点：" + "、".join(
                        f"{t.get('protein') or ''}（{' + '.join(t.get('genes') or [])}）"
                        for t in families[:4])
                    + "。机制断言针对整个家族，不是对单一成员的断言。", small))
                add_spacer()
                component_rows = []
                for family in families:
                    for member in family.get("component_affinities") or []:
                        component_rows.append([
                            str(member.get("gene") or member.get("protein") or "—")[:16],
                            str(member.get("protein") or "")[:40],
                            str(member.get("type") or ""),
                            f"{member.get('median')} {member.get('unit') or ''} (n={member.get('n')})",
                        ])
                if component_rows:
                    out.append(para("家族成员各自的精确靶点活性", small))
                    add_spacer(1)
                    out.append(table(
                        [["基因", "蛋白", "类型", "中位数 (n)"]] + component_rows[:12],
                        widths=[22 * mm, 64 * mm, 22 * mm, 48 * mm], header=True))
                    add_spacer()

            low_samples = [
                (t.get("protein") or t.get("gene") or "?",
                 (t.get("affinity") or {}).get("sample_note"))
                for t in targets if (t.get("affinity") or {}).get("low_sample")
            ]
            for label, note in low_samples[:4]:
                if note:
                    out.append(para(f"{label}：{note}", small))
            if low_samples:
                add_spacer()
            out.append(para(
                "活性值按靶点分组，只汇总本靶点、同标准类型与同单位的记录；"
                "不同实验条件差异很大，不能直接当作临床效力或强度排序依据。", small))
            add_spacer()

        chain = data.get("mechanism_chain") or []
        if chain:
            out.append(para("作用机理链"))
            add_spacer(1)
            out.append(table([["起点", "关系", "终点", "来源"]] +
                             [[str(e.get("from") or ""), str(e.get("relation") or ""),
                               str(e.get("to") or ""), str(e.get("source") or "")[:30]]
                              for e in chain[:12]],
                             widths=[42 * mm, 40 * mm, 42 * mm, 36 * mm], header=True))
            add_spacer()

        se = data.get("side_effects") or {}
        labels = _side_effect_labels(se)
        bucket_titles = [
            ("from_labels", "副作用 · 说明书列明"),
        ]
        has_separate_faers = (
            "from_opentargets_filtered" in se or "from_openfda_raw" in se)
        if has_separate_faers:
            bucket_titles.extend([
                ("from_opentargets_filtered", "不良事件 · OpenTargets 显著性筛选"),
                ("from_openfda_raw", "不良事件 · openFDA FAERS 原始报告"),
            ])
        else:
            bucket_titles.append(("from_faers", labels["pdf_title"]))
        bucket_titles.append(("from_kg", "副作用 · 机制延伸候选（非独立图推理）"))
        for key, title in bucket_titles:
            items = se.get(key) or []
            if not items:
                continue
            out.append(para(title))
            add_spacer(1)
            if key in ("from_faers", "from_opentargets_filtered", "from_openfda_raw"):
                disclaimer = (
                    se.get("from_opentargets_disclaimer") if key == "from_opentargets_filtered"
                    else (se.get("from_openfda_disclaimer") if key == "from_openfda_raw"
                          else labels["disclaimer"])) or labels["disclaimer"]
                out.append(para(disclaimer, small))
                add_spacer(1)
                critical = (se.get("faers_critical_value")
                            if key in ("from_faers", "from_opentargets_filtered") else None)
                if critical is not None:
                    out.append(para(f"OpenTargets criticalValue = {critical}", small))
                    add_spacer(1)
                out.append(table([["反应", "报告数"]] +
                                 [[str(x.get("term") or ""), str(x.get("count") or "")]
                                  for x in items[:15]],
                                 widths=[110 * mm, 30 * mm], header=True))
            elif key == "from_kg":
                # The kg bucket mixes two kinds of claim: mechanism extensions
                # and literature co-occurrence. A co-occurrence edge is not a
                # causal claim, and the PDF must not present it as one.
                cooccur = [x for x in items if isinstance(x, dict)
                           and x.get("kind") == "graph_cooccurrence"]
                other = [x for x in items if not (isinstance(x, dict)
                                                 and x.get("kind") == "graph_cooccurrence")]
                for group, note in (
                    (other, "机制延伸：药理作用的延伸，未经临床验证"),
                    (cooccur, "文献共现：只说明两者在同一文献中出现，"
                              "不说明因果，也不说明药物导致该疾病"),
                ):
                    if not group:
                        continue
                    if note:
                        out.append(para(note, small))
                        add_spacer(1)
                    out.append(table(
                        [["反应/候选", "说明"]] +
                        [[str(x.get("term") or "")[:60],
                          str(x.get("relation") or x.get("note") or "")[:60]]
                         for x in group[:10] if isinstance(x, dict)],
                        widths=[70 * mm, 90 * mm], header=True))
                    add_spacer(1)
            else:
                rows = []
                for x in items[:15]:
                    if isinstance(x, str):
                        rows.append([x, ""])
                    else:
                        rows.append([str(x.get("term") or x.get("name") or ""),
                                     str(x.get("note") or x.get("relation") or "")[:60]])
                header = (["反应/候选", "说明"] if key != "from_labels"
                          else ["条目", "说明书节"])
                if key == "from_labels":
                    rows = [[str(x.get("term") or "")[:120],
                             str(x.get("label_section") or "")]
                            for x in items[:15] if isinstance(x, dict)]
                out.append(table([header] + rows, widths=[70 * mm, 90 * mm], header=True))
            add_spacer()

    elif step_id == "report":
        out.append(para(f"HTML 控制台：{data.get('html_path') or 'report.html'}"))
        out.append(para(f"PDF 报告：{data.get('pdf_path') or 'report.pdf'}"))
        out.append(para(f"运行记录：run.json（含每一步的完整 JSON）"))

    if step.warnings:
        add_spacer()
        for warning in step.warnings[:8]:
            out.append(para("! " + str(warning), small))

    return out


# --------------------------------------------------------------------------
# stage entry point
# --------------------------------------------------------------------------

def run(record: Dict[str, Any], ctx: Dict[str, Any]) -> StepResult:
    """Generate report.html + report.pdf from the finished run."""
    step = blank_step("report")
    run_dir: Path = ctx["run_dir"]
    parent_run: Optional[Run] = ctx.get("run")
    
    # Support offline mode from options
    options = ctx.get("options") or {}
    offline_mode = options.get("offline", False)

    with StepClock(step):
        if parent_run is None:
            step.skipped = True
            step.warn("没有可渲染的 Run；本步需要 ctx['run']，由编排器提供")
            return step

        # Older runs persisted presentation-only fields; strip them from the
        # live steps so the aggregate stays a clean, compact data record.
        # build_html() below recomputes SVG/SDF from the molecule and the SDF
        # file, so stripping here does not affect the HTML report.
        _strip_presentation_fields(parent_run)
        # Keep the run aggregate in the same shape as Run.write_run(): the
        # previous hand-written dict dropped `version` and `html_path`/`sizes`.
        parent_run.write_run()
        step.add_evidence("local:biopredict", "", "本步在本地汇总已有步骤，未请求外部数据")

        # ---- HTML
        html_path = run_dir / "report.html"
        try:
            html_text = build_html(parent_run, inline_assets=True, offline=offline_mode)
            html_path.write_text(html_text, encoding="utf-8")
            if html_path.stat().st_size < 4000:
                step.warn(f"report.html 只有 {html_path.stat().st_size} 字节，可能缺少样式或脚本")
        except Exception as exc:
            step.fail(f"HTML 生成失败：{exc}")

        # ---- PDF
        pdf_path = run_dir / "report.pdf"
        pdf_ok = False
        try:
            pdf_ok = build_pdf(parent_run, pdf_path)
        except Exception as exc:
            step.warn(f"PDF 生成失败：{exc}")
        if not pdf_ok:
            step.warn(
                "PDF 未能生成（通常是缺少中文字体或 reportlab）。"
                "HTML 控制台可用浏览器打印为 PDF（打印样式已适配）。"
            )

        sections = [
            {"title": s.title, "anchor": s.id, "ok": s.ok, "skipped": s.skipped}
            for s in parent_run.steps
        ]
        # One decision shared with _threedmol_tag, so the note cannot
        # disagree with what is actually in the page.
        threedmol_note = {
            "inline": "3D 视图所需的 3Dmol 库已内嵌",
            "stub": "3D 视图使用离线存根（无交互）",
            "cdn": "3D 视图需联网加载 3Dmol.js（CDN）",
        }[_threedmol_mode(offline_mode)]
        step.data = {
            "html_path": html_path.name if html_path.exists() else "",
            "pdf_path": pdf_path.name if pdf_ok else "",
            "sections": sections,
            "sizes": {
                "html": html_path.stat().st_size if html_path.exists() else 0,
                "pdf": pdf_path.stat().st_size if pdf_path.exists() else 0,
                "run_json": (run_dir / "run.json").stat().st_size
                if (run_dir / "run.json").exists() else 0,
            },
            "pdf_fallback": "browser-print" if not pdf_ok else "",
            "note": f"HTML 自包含；{threedmol_note}，其余全部内嵌",
        }
        step.add_evidence("local:biopredict.report", "", f"生成 {html_path.name}"
                          + (f" 与 {pdf_path.name}" if pdf_ok else "（PDF 降级为浏览器打印）"))

    return step


if __name__ == "__main__":  # pragma: no cover - manual smoke test
    import sys
    if len(sys.argv) > 1:
        run_dir = Path(sys.argv[1])
    else:
        run_dir = HERE.parent.parent / "artifacts" / "aspirin"
    loaded = Run.load(run_dir)
    result = run({}, {"run_dir": run_dir, "run": loaded})
    print(json.dumps(result.to_dict(), ensure_ascii=False, indent=2)[:3000])
    print("\nHTML:", run_dir / "report.html", (run_dir / "report.html").stat().st_size
          if (run_dir / "report.html").exists() else "missing")
    print("PDF :", run_dir / "report.pdf", (run_dir / "report.pdf").stat().st_size
          if (run_dir / "report.pdf").exists() else "missing")
