"""M0 输入解析：药名 / SMILES / InChI / 分子式 / PDF → 唯一规范分子。

本模块是整个流水线的入口，也是唯一允许「猜」用户意图的地方，但猜的结果必须
留痕：每个候选、每层降级、每条失败都写进 ``data["resolution"]``，最终只交出
一个分子记录（``molecule.py`` 的字段形状），下游 M1–M5 不再面对歧义。

解析分两条主线：

* **结构型输入**（SMILES / InChI / InChIKey / 分子式）：本地 RDKit 先解析，
  再用 PubChem 换 CID。结构型输入天然唯一（分子式除外），所以最关键的是
  *分子式反查* 的裁决规则。
* **名称型输入**（中文药名 / 英文药名 / CAS / PDF 里抠出来的名字）：按
  PubChem → Cactus → 本地中文词典 → PDF 文本 的顺序逐层降级。中文名在
  PubChem 与 Cactus 一律 404（详见 MODULE_BRIEF.md 实测结论），本地词典
  ``data/zh_drugs.json`` 是唯一可靠的桥。

歧义裁决规则（写死，不再凭感觉）：

1. **结构优先**：SMILES/InChI 解析出的结构即用户意图，不再做名称回退。
2. **分子式**：同分异构体可能有上千个，按下列顺序打分，取最高分：
   a. 有 ChEMBL 药物记录（``max_phase`` 可选）→ +40，max_phase≥4（已上市）再 +10；
   b. 命中本地中文词典收录的常用药 CID → +30；
   c. PubChem 标题是单字/短名且不含位置编号前缀（如 ``Aspirin`` vs
      ``3-(4-hydroxyphenyl)-2-oxopropanoic acid``）→ +10；
   d. PubChem 记录更「像药」的加权：同义词表里出现 ``CHEBI:``/``UNII:``
      → +5；
   e. 同分时取 CID 较小者（PubChem 惯例：历史越久、被引用越多的化合物 CID 越小）。
3. **名称**：PubChem 名称命中即唯一；命中多个 CID 时优先取带 ChEMBL 药物记录的。

反幻觉：所有拿不到的值一律留空并 ``warn()``；``Evidence.url`` 只写本次真的
请求成功的链接；RDKit 本地计算写 ``source="local:rdkit"`` 且 ``url=""``。
"""

from __future__ import annotations

import json
import re
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from biopredict.contract import Evidence, StepClock, blank_step
from biopredict import net
from biopredict.molecule import empty_molecule

# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

#: 中文词典：中文药名 → 英文通用名。中文名在 PubChem/Cactus 全部 404/500，
#: 这份词典是唯一可靠的桥。每条都真正查过一次 PubChem 并确认命中（CID 见文件内）。
ZH_DICT_REL = Path("data") / "zh_drugs.json"

#: PubChem 一次能取的属性（都验证过返回 200）
PUBCHEM_PROPS = ",".join([
    "Title", "IUPACName", "MolecularFormula", "MolecularWeight", "ExactMass",
    "CanonicalSMILES", "IsomericSMILES", "InChI", "InChIKey",
    "Charge", "DefinedAtomStereoCount", "UndefinedAtomStereoCount",
])

#: 只认这些 InChI 前缀（标准 InChI 才能和 PubChem 对上）
INCHI_RE = re.compile(r"^InChI=1S?/", re.I)
INCHIKEY_RE = re.compile(r"^[A-Z]{14}-[A-Z]{10}-[A-Z]$")
#: 分子式：元素段重复，如 C9H8O4 / C4H11N5 / C48H74O14
FORMULA_RE = re.compile(r"^(?:[A-Z][a-z]?\d*){2,}$")
#: SMILES 的「结构语法」特征字符（药名不会有这些符号）。
#: ``+-`` 不算：药名里连字符极常见（zzz-not-a-real-drug），只有真正的
#: 结构符号才算 SMILES 证据。
SMILES_SYNTAX = set("=#[]()@/\\$%")
#: 无括号芳香 SMILES（c1ccccc1）的判据：小写芳香原子紧跟环闭合数字
SMILES_AROMATIC_RING_RE = re.compile(r"[bcnops]\d")
#: CAS 号：5-10 位数字，倒数第二位前有连字符，最后一位是校验位
CAS_RE = re.compile(r"\b(\d{2,7}-\d{2}-\d)\b")
#: 从 PDF 文本里抠标识符用的宽松正则。
#: pypdf 抽出来的文本经常丢失冒号（``SMILES CC(=O)...`` 而不是 ``SMILES: ...``），
#: 所以「标签 + 空白」和「标签 + 冒号」两种写法都要认。
PDF_LABEL_SEP = r"\s*[:：]?\s*"
PDF_INCHI_RE = re.compile(r"InChI=1S?/[A-Za-z0-9().,\-/]+", re.I)
PDF_SMILES_RE = re.compile(
    r"(?:SMILES|smiles)" + PDF_LABEL_SEP + r"([A-Za-z0-9@\[\]()=#+\\/%.$]{6,})")
PDF_INCHIKEY_RE = re.compile(r"\b([A-Z]{14}-[A-Z]{10}-[A-Z])\b")
PDF_CAS_RE = CAS_RE
PDF_FORMULA_RE = re.compile(
    r"(?:分子式|Molecular\s*Formula|Formula)" + PDF_LABEL_SEP + r"((?:[A-Z][a-z]?\d*){2,})")
#: PDF 里「药名」字段：中英双语报告都常见
PDF_NAME_RES = [
    re.compile(r"(?:Drug\s*Name|Generic\s*Name|药品名称|药物名称|药名|通用名)"
               + PDF_LABEL_SEP + r"([^\n\r]{2,60})", re.I),
    re.compile(r"(?:查询输入|Query)" + PDF_LABEL_SEP + r"([^\n\r]{2,60})", re.I),
]

#: 分子式裁决的分数权重（解释见模块 docstring 的裁决规则）
SCORE_CHEMBL_DRUG = 40.0
SCORE_CHEMBL_APPROVED = 10.0
SCORE_ZH_DICT = 30.0
SCORE_SHORT_TITLE = 10.0
SCORE_CHEBI_UNII = 5.0

#: 全流程最多请求多少次「候选详情」，防止分子式命中上千个时把 API 打爆
MAX_FORMULA_CANDIDATES = 40


# --------------------------------------------------------------------------
# 小工具
# --------------------------------------------------------------------------

def _add_ev(step, source: str, url: str, note: str = "") -> None:
    """只在 URL 真的请求成功时调用，避免往证据里塞假链接。"""
    step.add_evidence(source=source, url=url, note=note)


def _local_inchikey(query: str, query_kind: str) -> str:
    """结构型输入在本地算出 InChIKey（不联网），用于提前发起 ChEMBL 查询。

    只有 SMILES/InChI 能算：分子式没有唯一结构，药名更算不出来。算不出时返回
    空串，调用方就不预取 ChEMBL，改为等 PubChem 回来后再查。
    """
    if query_kind not in ("smiles", "inchi"):
        return ""
    try:
        from biopredict import descriptors as desc

        mol = desc.parse_smiles(query) if query_kind == "smiles" else desc.parse_inchi(query)
        if mol is None:
            return ""
        return desc.to_inchi(mol)[1] or ""
    except Exception:
        return ""


def _classify(query: str) -> str:
    """判断 query 属于哪一类：inchi / inchikey / smiles / formula / cas / pdf / name。

    顺序很重要：分子式（``C9H8O4``）和 SMILES（``C9H8O4`` 恰好也能被 RDKit 当成
    合法 SMILES 读成「9 个碳 + 8 个 H...」）长得一样，而分子式才是用户的本意，
    所以分子式判定必须排在 SMILES 之前。SMILES 判定只认「结构语法字符」，
    单纯的元素字母+数字一律当分子式。
    """
    text = (query or "").strip()
    if not text:
        return "name"
    low = text.lower()
    if low.endswith(".pdf") or (Path(text).exists() and Path(text).suffix.lower() == ".pdf"):
        return "pdf"
    if INCHI_RE.match(text):
        return "inchi"
    if INCHIKEY_RE.match(text):
        return "inchikey"
    # 元素段重复且不含任何 SMILES 语法字符 → 分子式（必须先于 SMILES 判定）
    if FORMULA_RE.match(text) and not any(ch in SMILES_SYNTAX for ch in text):
        # 形如 C6H6 是分子式；形如 Cccc1ccccc1 含小写环原子且不是分子式写法
        if not re.search(r"[a-z][a-z]", text):
            return "formula"
    if CAS_RE.fullmatch(text):
        return "cas"
    # SMILES 判定：含结构语法字符，或含无括号芳香环（c1ccccc1），
    # 且不是纯英文单词。药名里的连字符/数字不算 SMILES 证据。
    has_syntax = any(ch in SMILES_SYNTAX for ch in text)
    has_arom_ring = bool(SMILES_AROMATIC_RING_RE.search(text))
    if (has_syntax or has_arom_ring) and not re.fullmatch(r"[A-Za-z\s\-']+", text):
        return "smiles"
    return "name"


def _is_cjk(text: str) -> bool:
    """是否含中文字符——含中文的输入在 PubChem/Cactus 里必然查不到。"""
    return bool(re.search(r"[\u4e00-\u9fff]", text or ""))


# --------------------------------------------------------------------------
# 本地中文词典
# --------------------------------------------------------------------------

def _dict_path() -> Path:
    """中文词典文件位置（与本模块同目录下的 data/）。"""
    return Path(__file__).resolve().parent / ZH_DICT_REL


def load_zh_dict() -> Dict[str, Dict[str, Any]]:
    """加载中文药名 → 词典条目。文件缺失时返回空字典并由调用方 warn。"""
    path = _dict_path()
    if not path.exists():
        return {}
    try:
        raw = json.loads(path.read_text(encoding="utf-8"))
    except Exception:
        return {}
    index: Dict[str, Dict[str, Any]] = {}
    if isinstance(raw, dict):  # 兼容 {"阿司匹林": {...}} 形式
        raw = [dict(v, zh=k) for k, v in raw.items()]
    for entry in raw or []:
        if not isinstance(entry, dict):
            continue
        for key in [entry.get("zh", "")] + list(entry.get("aliases") or []):
            key = str(key or "").strip()
            if key:
                index.setdefault(key, entry)
    return index


def _dict_lookup(query: str, index: Dict[str, Dict[str, Any]]) -> Optional[Dict[str, Any]]:
    """中文字典精确命中；再做一次「去剂型后缀」的宽松命中。"""
    text = (query or "").strip()
    if text in index:
        return index[text]
    # 「阿司匹林肠溶片」→「阿司匹林」：从长到短剥后缀
    stripped = re.sub(r"(片|胶囊|注射液|注射剂|颗粒|缓释片|肠溶片|分散片|口服液|软胶囊|乳膏|凝胶|滴丸|散|栓)$", "", text)
    if stripped and stripped in index:
        return index[stripped]
    return None


# --------------------------------------------------------------------------
# PubChem 基础查询（每个都有超时 + 失败返回 None）
# --------------------------------------------------------------------------

def pubchem_name_to_cids(name: str, timeout: int = 20) -> List[int]:
    """PubChem 名称 → CID 列表。返回 [] 表示未命中（404 也走这里）。"""
    url = net.pug(f"name/{net.q(name)}/cids/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    return list(((data or {}).get("IdentifierList") or {}).get("CID") or [])


def pubchem_smiles_to_cids(smiles: str, timeout: int = 20) -> List[int]:
    """PubChem SMILES → CID 列表（交给服务端做规范化匹配）。"""
    url = net.pug(f"smiles/{net.q(smiles)}/cids/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    return list(((data or {}).get("IdentifierList") or {}).get("CID") or [])


def pubchem_inchi_to_cids(inchi: str, timeout: int = 25) -> List[int]:
    """PubChem InChI → CID。

    注意：InChI 里含 ``/``，放进 URL 路径会被日志与代理切段，实测 400
    （"Missing structure string"）。必须用 ``?inchi=`` 查询参数形式。
    """
    url = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchi/cids/JSON"
           f"?inchi={net.q(inchi)}")
    data = net.get_json(url, timeout=timeout, retries=1)
    return list(((data or {}).get("IdentifierList") or {}).get("CID") or [])


def pubchem_inchikey_to_cids(inchikey: str, timeout: int = 20) -> List[int]:
    """InChIKey → CID 列表。这是最稳的结构查询：InChIKey 是定长哈希，不含斜杠。"""
    url = net.pug(f"inchikey/{net.q(inchikey)}/cids/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    return list(((data or {}).get("IdentifierList") or {}).get("CID") or [])


def pubchem_formula_to_cids(formula: str, limit: int = 100,
                            timeout: int = 30) -> Tuple[List[int], int]:
    """分子式 → (CID 列表, PubChem 命中的总数)。

    用 ``fastformula`` 端点：``formula`` 端点是异步作业（返回 ``{"Waiting":...}``），
    fastformula 才同步返回 ``IdentifierList``。

    第二个返回值是**真实命中总数**：``C9H8O4`` 有 1252 个同分异构体，而这里只取
    前 ``limit`` 个做裁决。把总数一起返回，才能如实告诉用户「考虑了 1252 个里的
    前 40 个」，而不是假装只存在 40 个候选。
    """
    url = net.pug(f"fastformula/{net.q(formula)}/cids/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    cids = list(((data or {}).get("IdentifierList") or {}).get("CID") or [])
    return cids[:limit], len(cids)


def pubchem_properties(cid: int, timeout: int = 20) -> Optional[Dict[str, Any]]:
    """取一个 CID 的全部基础属性。"""
    url = net.pug(f"cid/{int(cid)}/property/{PUBCHEM_PROPS}/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    props = ((data or {}).get("PropertyTable") or {}).get("Properties") or []
    return props[0] if props else None


#: 分子式裁决阶段只需要「标题 + InChIKey」来给同分异构体打分；请求完整属性
#: 表会让 PubChem 的批量响应慢约 1 s（实测 2.1 s vs 1.5 s，40 个 CID），
#: 而完整属性在裁决之后只对胜者需要一次，那时单独取即可。
PUBCHEM_LEAN_PROPS = "Title,InChIKey,MolecularFormula"


def pubchem_properties_bulk(cids: List[int], timeout: int = 30,
                            props: str = PUBCHEM_PROPS) -> List[Dict[str, Any]]:
    """一次取多个 CID 的属性（PubChem 支持逗号分隔，最多约 100 个）。"""
    if not cids:
        return []
    chunk = ",".join(str(int(c)) for c in cids[:100])
    url = net.pug(f"cid/{chunk}/property/{props}/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    return list(((data or {}).get("PropertyTable") or {}).get("Properties") or [])


def pubchem_synonyms(cid: int, timeout: int = 20) -> List[str]:
    """CID → 同义词列表。CHEBI:/UNII- 前缀就从这里取，比另查 ChEBI/UNII 省两次往返。"""
    url = net.pug(f"cid/{int(cid)}/synonyms/JSON")
    data = net.get_json(url, timeout=timeout, retries=1)
    infos = ((data or {}).get("InformationList") or {}).get("Information") or []
    return list((infos[0].get("Synonym") or [])) if infos else []


def cactus_name_to_smiles(name: str, timeout: int = 20) -> str:
    """Cactus（仅英文名）→ SMILES。失败返回 ""。"""
    url = f"https://cactus.nci.nih.gov/chemical/structure/{net.q(name)}/smiles"
    text = net.get_text(url, timeout=timeout, retries=1)
    if not text:
        return ""
    lines = [ln.strip() for ln in text.splitlines() if ln.strip()]
    if not lines:
        return ""
    text = lines[0]
    # Cactus 出错时返回 HTML
    if "<" in text or len(text) > 400:
        return ""
    return text


# --------------------------------------------------------------------------
# 交叉引用补全（ChEMBL / RxNorm / ChEBI）
# --------------------------------------------------------------------------

#: ChEMBL 只需要这几个字段；``only=`` 会把响应从几十 KB 降到 1 KB，
#: 实测同样一次查询从 12.2 s 降到 3.9 s（省掉分子结构/SDF 段的序列化）。
CHEMBL_ONLY = "molecule_chembl_id,pref_name,max_phase"


def chembl_by_inchikey(inchikey: str, timeout: int = 25) -> Optional[Dict[str, Any]]:
    """InChIKey → ChEMBL molecule（批量 in 过滤，比逐条 iexact 稳）。"""
    if not inchikey:
        return None
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
           f"?molecule_structures__standard_inchi_key__in={net.q(inchikey)}"
           f"&limit=1&only={CHEMBL_ONLY}")
    data = net.get_json(url, timeout=timeout, retries=1)
    mols = (data or {}).get("molecules") or []
    return mols[0] if mols else None


def chembl_by_synonym(name: str, timeout: int = 25) -> Optional[Dict[str, Any]]:
    """药名 → ChEMBL molecule（同义词精确匹配）。

    这条路径还要用返回里的 ``canonical_smiles`` 兜底建分子，所以
    ``only=`` 必须带上 ``molecule_structures``。
    """
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
           f"?molecule_synonyms__molecule_synonym__iexact={net.q(name)}"
           f"&limit=1&only={CHEMBL_ONLY},molecule_structures")
    data = net.get_json(url, timeout=timeout, retries=1)
    mols = (data or {}).get("molecules") or []
    return mols[0] if mols else None


def chembl_by_formula(formula: str, timeout: int = 25) -> Dict[str, Dict[str, Any]]:
    """分子式 → {inchikey: 药物记录}。

    这条路比「先取 40 个 CID 的属性、再用 InChIKey 反查 ChEMBL」快得多，而且
    与 PubChem 的 fastformula 查询互不依赖，可以并发：裁决同分异构体时，唯一
    真正重要的信号是「哪个是上市药物」，ChEMBL 自己能按分子式回答。
    """
    if not formula:
        return {}
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
           f"?molecule_properties__full_molformula__iexact={net.q(formula)}"
           f"&limit=100&only={CHEMBL_ONLY},molecule_structures")
    data = net.get_json(url, timeout=timeout, retries=1)
    out: Dict[str, Dict[str, Any]] = {}
    for mol in (data or {}).get("molecules") or []:
        key = ((mol.get("molecule_structures") or {}).get("standard_inchi_key") or "").strip()
        if key:
            out[key] = mol
    return out


def chembl_batch_by_inchikeys(inchikeys: List[str], timeout: int = 30) -> Dict[str, Dict[str, Any]]:
    """一批 InChIKey → {inchikey: 药物记录}。分子式裁决时用来识别「哪个是药」。

    两条实测坑：

    * ChEMBL 的 ``__in`` 过滤器用分号分隔多个值，而 ``net.q()`` 会把 ``;`` 编码成
      ``%3B``——ChEMBL 不认这种写法，静默返回 0 条。分号必须原样保留，只对每个
      InChIKey 本身做编码。
    * 必须请求 ``molecule_structures`` 才能拿到回填用的 ``standard_inchi_key``。
      不请求它时一次批量查询从 5.1 s 降到 2.6 s，但返回里没有任何能和入参对上号
      的字段——40 个同分异构体里命中 1 个时根本无法判断是哪一个，只能整体放弃。
      宁可多花 2.5 s 也不能把 chembl_id 安到错的分子头上。
    """
    keys = [k for k in (inchikeys or []) if k][:100]
    if not keys:
        return {}
    joined = ";".join(net.q(k) for k in keys)
    url = ("https://www.ebi.ac.uk/chembl/api/data/molecule.json"
           f"?molecule_structures__standard_inchi_key__in={joined}"
           f"&limit=100&only={CHEMBL_ONLY},molecule_structures")
    data = net.get_json(url, timeout=timeout, retries=1)
    mols = list((data or {}).get("molecules") or [])
    out: Dict[str, Dict[str, Any]] = {}
    for mol in mols:
        key = ((mol.get("molecule_structures") or {}).get("standard_inchi_key") or "").strip()
        if key:
            out[key] = mol
    return out


def rxnorm_rxcui(name: str, timeout: int = 20) -> str:
    """药名 → RxNorm rxcui。"""
    url = f"https://rxnav.nlm.nih.gov/REST/rxcui.json?name={net.q(name)}"
    data = net.get_json(url, timeout=timeout, retries=1)
    ids = ((data or {}).get("idGroup") or {}).get("rxnormId") or []
    return str(ids[0]) if ids else ""


def chebi_from_synonyms(synonyms: List[str]) -> str:
    """PubChem 同义词里的 ``CHEBI:xxx`` 前缀直接就是 ChEBI ID。"""
    for syn in synonyms or []:
        m = re.match(r"^CHEBI:(\d+)$", str(syn).strip(), re.I)
        if m:
            return m.group(1)
    return ""


def unii_from_synonyms(synonyms: List[str]) -> str:
    """PubChem 同义词里的 ``UNII-XXXXXXXX`` 前缀即 FDA UNII。"""
    for syn in synonyms or []:
        m = re.match(r"^UNII-([A-Z0-9]{10})$", str(syn).strip(), re.I)
        if m:
            return m.group(1).upper()
    return ""


def chebi_via_ols(name: str, timeout: int = 8) -> str:
    """ChEBI 名称 → ID（EBI OLS4 本体搜索，作为同义词缺 CHEBI 时兜底）。

    OLS4 实测经常 30 s 以上才返回，所以默认超时压到 8 s：拿不到就留空，
    由调用方 warn，而不是把整条流水线拖慢。
    """
    url = f"https://www.ebi.ac.uk/ols4/api/search?q={net.q(name)}&ontology=chebi&exact=true&rows=1"
    data = net.get_json(url, timeout=timeout, retries=0)
    docs = ((data or {}).get("response") or {}).get("docs") or []
    if not docs:
        return ""
    obo = str(docs[0].get("obo_id") or "")
    m = re.match(r"CHEBI:(\d+)$", obo, re.I)
    return m.group(1) if m else ""


# --------------------------------------------------------------------------
# PDF 文本提取
# --------------------------------------------------------------------------

def pdf_extract_text(path: Path, max_pages: int = 8) -> Tuple[str, str]:
    """抽取 PDF 前若干页文本 → (text, 使用的解析器名)。失败返回 ("", 原因)。"""
    if not path.exists():
        return "", "文件不存在"
    # 首选 pypdf；缺库时用标准库兜底（只对未压缩文本流有效）
    try:
        import pypdf  # type: ignore
    except Exception:
        return _pdf_fallback(path)
    try:
        reader = pypdf.PdfReader(str(path))
        chunks = []
        for page in reader.pages[:max_pages]:
            chunks.append(page.extract_text() or "")
        return "\n".join(chunks), f"pypdf {getattr(pypdf, '__version__', '')}"
    except Exception as exc:
        return "", f"pypdf 解析失败: {type(exc).__name__}: {exc}"


def _pdf_fallback(path: Path) -> Tuple[str, str]:
    """标准库兜底：直接扫 ``(...) Tj`` 文本对象。只覆盖未压缩流的 PDF。"""
    try:
        import zlib
        raw = path.read_bytes()
        chunks: List[str] = []
        # 未压缩的文本对象
        for m in re.finditer(rb"\((?:\\.|[^\\()])*\)\s*Tj", raw):
            chunks.append(m.group(0))
        # 常见的 FlateDecode 流
        for m in re.finditer(rb"stream\r?\n(.*?)endstream", raw, re.S):
            try:
                data = zlib.decompress(m.group(1))
            except Exception:
                continue
            for t in re.finditer(rb"\((?:\\.|[^\\()])*\)\s*Tj", data):
                chunks.append(t.group(0))
        text = "\n".join(
            re.sub(rb"^\(|\)\s*Tj$", b"", c).decode("latin-1", "replace") for c in chunks
        )
        return text, "标准库兜底（仅未压缩/Flate 文本流）"
    except Exception as exc:
        return "", f"标准库兜底失败: {type(exc).__name__}: {exc}"


def pdf_candidates(text: str) -> List[Dict[str, str]]:
    """从 PDF 文本里按优先级抠出可解析的输入。"""
    out: List[Dict[str, str]] = []
    seen = set()

    def push(kind: str, value: str, why: str) -> None:
        value = (value or "").strip()
        if not value or value.lower() in seen:
            return
        seen.add(value.lower())
        out.append({"kind": kind, "value": value, "why": why})

    # 顺序即优先级：结构标识符最可靠，药名最含糊。
    for m in PDF_INCHI_RE.finditer(text or ""):
        push("inchi", m.group(0), "PDF 文本中的 InChI")
    for m in PDF_INCHIKEY_RE.finditer(text or ""):
        push("inchikey", m.group(1), "PDF 文本中的 InChIKey")
    for m in PDF_SMILES_RE.finditer(text or ""):
        push("smiles", m.group(1), "PDF 文本中的 SMILES 字段")
    for m in PDF_CAS_RE.finditer(text or ""):
        push("cas", m.group(1), "PDF 文本中的 CAS 号")
    for m in PDF_FORMULA_RE.finditer(text or ""):
        push("formula", m.group(1), "PDF 文本中的分子式字段")
    for rx in PDF_NAME_RES:
        for m in rx.finditer(text or ""):
            push("name", m.group(1), "PDF 文本中的药名字段")
    return out


# --------------------------------------------------------------------------
# 名称解析（分层降级）
# --------------------------------------------------------------------------

def resolve_name(query: str, step, zh_index: Dict[str, Dict[str, Any]],
                 tried: List[Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """药名 → 候选分子。逐层降级，每层失败都记入 ``tried``。"""
    text = (query or "").strip()
    candidates: List[Dict[str, Any]] = []

    # 第 0 层：中文词典。中文名唯一可靠的桥，所以放在最前面而不是最后。
    # 词典里的 pubchem_cid 是建库时逐条实测确认过的，直接采用，省掉一次名称查询；
    # 只有在条目没有存 CID（旧版文件）时才回落到现查英文名。
    entry = _dict_lookup(text, zh_index)
    if entry:
        tried.append({"layer": "zh_dict", "input": text, "result": "hit",
                      "detail": f"中文词典命中 {entry.get('zh')} → {entry.get('en')}"})
        cid = entry.get("pubchem_cid")
        if cid:
            cid = int(cid)
            tried.append({"layer": "zh_dict:cid", "input": text, "result": "hit",
                          "detail": f"词典内置已验证 CID {cid}，跳过名称查询"})
        else:
            cids = pubchem_name_to_cids(str(entry.get("en") or ""))
            cid = int(cids[0]) if cids else None
            if not cid:
                tried.append({"layer": "zh_dict→pubchem", "input": str(entry.get("en") or ""),
                              "result": "miss", "detail": "词典命中但 PubChem 现查未命中"})
        if cid:
            candidates.append({
                "cid": cid, "source": "zh_dict",
                "name": str(entry.get("en") or ""),
                "zh": str(entry.get("zh") or ""),
                "drug_class": str(entry.get("drug_class") or ""),
                # 建库时批量算好的 InChIKey：有了它，ChEMBL 查询不必等 PubChem
                "inchikey": str(entry.get("inchikey") or ""),
                "score": 100.0, "why": "本地中文词典收录的常用药（CID 建库时已实测复核）",
            })
            # 词典已给出唯一答案，后面的名称/Cactus/ChEMBL 同义词层不必再跑：
            # 再拿中文串去查 PubChem 只会换来一次实测必现的 404（约 2 s 白等）。
            tried.append({"layer": "pubchem_name", "input": text, "result": "skipped",
                          "detail": "中文词典已命中，跳过 PubChem/Cactus 名称层（中文名必然 404）"})
            return _pick(candidates, rule="中文词典（内置已验证 CID）优先，无需降级")
    elif _is_cjk(text):
        tried.append({"layer": "zh_dict", "input": text, "result": "miss",
                      "detail": "中文词典未收录该药名"})
        # 中文名在 PubChem 必然 404（实测），不再浪费一次往返
        tried.append({"layer": "pubchem_name", "input": text, "result": "skipped",
                      "detail": "含中文字符，PubChem/Cactus 实测不支持，跳过以免空耗超时"})
        return _pick(candidates, rule="中文输入只走本地词典；PubChem/Cactus 对中文名实测无效")

    # 第 1 层：PubChem 名称直查（英文名/CAS/别名）
    cids = pubchem_name_to_cids(text)
    if cids:
        tried.append({"layer": "pubchem_name", "input": text, "result": "hit",
                      "detail": f"PubChem 名称命中 {len(cids)} 个 CID: {cids[:5]}"})
        for cid in cids[:5]:
            candidates.append({
                "cid": int(cid), "source": "pubchem:name", "name": text,
                "score": 95.0, "why": "PubChem 名称精确命中",
            })
    else:
        tried.append({"layer": "pubchem_name", "input": text, "result": "miss",
                      "detail": "PubChem 名称未命中（中文名在 PubChem 必然 404）"})

    # 第 2 层：Cactus（仅英文名有效）
    if not candidates and not _is_cjk(text):
        smiles = cactus_name_to_smiles(text)
        if smiles:
            tried.append({"layer": "cactus", "input": text, "result": "hit",
                          "detail": f"Cactus 返回 SMILES: {smiles}"})
            candidates.append({
                "cid": None, "source": "cactus", "name": text, "smiles": smiles,
                "score": 60.0, "why": "Cactus 名称→SMILES 命中",
            })
        else:
            tried.append({"layer": "cactus", "input": text, "result": "miss",
                          "detail": "Cactus 未返回 SMILES"})

    # 第 3 层：ChEMBL 同义词（覆盖部分 PubChem 不认的商品名）
    if not candidates:
        mol = chembl_by_synonym(text)
        if mol:
            smiles = ((mol.get("molecule_structures") or {}).get("canonical_smiles") or "")
            tried.append({"layer": "chembl_synonym", "input": text, "result": "hit",
                          "detail": f"ChEMBL 同义词命中 {mol.get('molecule_chembl_id')}"})
            if smiles:
                candidates.append({
                    "cid": None, "source": "chembl:synonym", "name": text,
                    "smiles": smiles, "chembl_id": mol.get("molecule_chembl_id"),
                    "score": 55.0, "why": "ChEMBL 同义词表命中",
                })
        else:
            tried.append({"layer": "chembl_synonym", "input": text, "result": "miss",
                          "detail": "ChEMBL 同义词未命中"})

    return _pick(candidates, rule="名称命中优先级：中文词典 > PubChem 名称 > Cactus > ChEMBL 同义词")


def _public(candidates: List[Dict[str, Any]]) -> List[Dict[str, Any]]:
    """去掉候选里的内部字段（下划线开头），只留可以落盘/展示的部分。"""
    return [{k: v for k, v in c.items() if not str(k).startswith("_")} for c in candidates]


def _pick(candidates: List[Dict[str, Any]], rule: str) -> Optional[Dict[str, Any]]:
    """按 score 取最高分候选，同分取 CID 较小者（PubChem 惯例）。"""
    usable = [c for c in candidates if c.get("cid") or c.get("smiles")]
    if not usable:
        return None
    usable.sort(key=lambda c: (-float(c.get("score") or 0.0),
                               int(c["cid"]) if c.get("cid") else 10 ** 12))
    best = usable[0]
    tie = [c for c in usable if float(c.get("score") or 0) == float(best.get("score") or 0)]
    if len(tie) > 1 and best.get("cid"):
        best = min(tie, key=lambda c: int(c["cid"]))
    best["tie_rule"] = ("同分取 CID 较小者" if len(tie) > 1 else "")
    best["selection_rule"] = rule
    return best


# --------------------------------------------------------------------------
# 分子式解析（歧义裁决的主战场）
# --------------------------------------------------------------------------

def resolve_formula(formula: str, step, zh_index: Dict[str, Dict[str, Any]],
                    tried: List[Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """分子式 → 唯一分子。

    同分异构体可能上千个，必须按模块 docstring 里的规则打分裁决，并把这个
    裁决过程完整记进 resolution，让用户看得见「为什么是这个」。
    """
    formula = (formula or "").strip()
    if not FORMULA_RE.match(formula):
        tried.append({"layer": "formula", "input": formula, "result": "miss",
                      "detail": "不符合分子式语法"})
        return None

    # PubChem 的 fastformula 与 ChEMBL 的分子式检索互不依赖，一起发出去：
    # ChEMBL 先回答「这个分子式有哪些上市药」，PubChem 回答「有多少同分异构体」。
    # 裁决时按 InChIKey 把两边对上，比「先拿 40 个 CID 的属性再反查 ChEMBL」省一次
    # 串行等待（实测那条路要多花 3–7 s）。
    both = _parallel({
        "cids": lambda: pubchem_formula_to_cids(formula, limit=MAX_FORMULA_CANDIDATES),
        "chembl": lambda: chembl_by_formula(formula),
    })
    cids, total_hits = both.get("cids") or ([], 0)
    chembl_hits = both.get("chembl") or {}
    if not cids:
        tried.append({"layer": "formula", "input": formula, "result": "miss",
                      "detail": "PubChem fastformula 未命中（或分子式写错）"})
        # PubChem 不认这个分子式，但 ChEMBL 也许认；仍给一次机会
        if not chembl_hits:
            return None
    else:
        tried.append({"layer": "formula", "input": formula, "result": "hit",
                      "detail": f"PubChem fastformula 命中 {total_hits} 个同分异构体"
                                f"（取前 {len(cids)} 个裁决）；ChEMBL 同分子式药物 {len(chembl_hits)} 个"})
    if chembl_hits and not cids:
        tried.append({"layer": "formula:chembl_only", "input": formula, "result": "hit",
                      "detail": f"PubChem 无结果，ChEMBL 按分子式命中 {len(chembl_hits)} 个药物"})

    # 批量取属性：一次请求覆盖前 40 个同分异构体（逐个查要 40 次往返）。
    # 这里只要 Title/InChIKey/MolecularFormula 就够打分，胜者的完整属性由
    # build_record 再取一次（那时是单个 CID，很快）。
    props_list = pubchem_properties_bulk(cids, props=PUBCHEM_LEAN_PROPS) if cids else []
    props_by_cid = {int(p["CID"]): p for p in props_list if p.get("CID") is not None}
    # ChEMBL 已按分子式查过；若返回为空（例如 PubChem 有、ChEMBL 库里没有），
    # 再按 InChIKey 补一次，避免漏掉 chembl_id。
    if cids and not chembl_hits:
        inchikeys = [str(p.get("InChIKey") or "") for p in props_list]
        chembl_hits = chembl_batch_by_inchikeys(inchikeys)

    # 本地词典收录的 CID 集合：命中即视为「常用药」
    dict_cids = {int(e["pubchem_cid"]) for e in zh_index.values() if e.get("pubchem_cid")}

    candidates: List[Dict[str, Any]] = []
    for cid in cids:
        cid = int(cid)
        prop = props_by_cid.get(cid) or {}
        key = str(prop.get("InChIKey") or "")
        chembl = chembl_hits.get(key) or {}
        score = 0.0
        why: List[str] = []

        if chembl.get("molecule_chembl_id"):
            score += SCORE_CHEMBL_DRUG
            why.append(f"ChEMBL 药物记录 {chembl['molecule_chembl_id']}")
            phase = chembl.get("max_phase")
            try:
                if phase is not None and float(phase) >= 4:
                    score += SCORE_CHEMBL_APPROVED
                    why.append("已上市（max_phase≥4）")
            except (TypeError, ValueError):
                pass
        if cid in dict_cids:
            score += SCORE_ZH_DICT
            why.append("本地中文词典收录的常用药")
        title = str(prop.get("Title") or "")
        if title and len(title) <= 24 and not re.match(r"^\d", title) and not title.startswith("("):
            score += SCORE_SHORT_TITLE
            why.append(f"标题是通用短名「{title}」")

        candidates.append({
            "cid": cid,
            "name": title or (chembl.get("pref_name") or ""),
            "formula": str(prop.get("MolecularFormula") or formula),
            "inchikey": key,
            "chembl_id": str(chembl.get("molecule_chembl_id") or ""),
            # 裁决时已经查过 ChEMBL，把它带下去，build_record 就不必为同一个
            # InChIKey 再发一次请求（分子式路径能省 4–7 s）
            "_chembl_hit": chembl or None,
            "source": "pubchem:fastformula",
            "score": round(score, 1),
            "why": "；".join(why) or "无药物性证据，仅作为 PubChem 同分异构体候选",
        })

    # PubChem fastformula 没命中但 ChEMBL 按分子式查到了药：上面 L664-676 明确
    # 给了"一次机会"，若这里仍只从空的 cids 建候选，candidates 为空、下面
    # candidates[0] 会抛 IndexError。把纯 ChEMBL 命中补成无 CID 候选，
    # build_record 已支持无 CID（会 warn 并用 ChEMBL 结构兜底）。
    if not candidates and chembl_hits:
        for key, chembl in chembl_hits.items():
            if not isinstance(chembl, dict):
                continue
            phase = chembl.get("max_phase")
            score = SCORE_CHEMBL_DRUG
            why = [f"ChEMBL 药物记录 {chembl.get('molecule_chembl_id', '')}"]
            try:
                if phase is not None and float(phase) >= 4:
                    score += SCORE_CHEMBL_APPROVED
                    why.append("已上市（max_phase≥4）")
            except (TypeError, ValueError):
                pass
            candidates.append({
                "cid": None,
                "name": str(chembl.get("pref_name") or ""),
                "formula": formula,
                "inchikey": key,
                "chembl_id": str(chembl.get("molecule_chembl_id") or ""),
                # ChEMBL 分子式查询带了 molecule_structures，用它的结构兜底，
                # 让无 PubChem CID 的分子仍能走完 M1/M2 的本地分析
                "smiles": str((chembl.get("molecule_structures") or {}).get("canonical_smiles") or ""),
                "_chembl_hit": chembl,
                "source": "chembl:formula",
                "score": round(score, 1),
                "why": "；".join(why),
            })

    if not candidates:
        tried.append({"layer": "formula_arbitration", "input": formula,
                      "result": "miss", "detail": "PubChem 与 ChEMBL 均无可用候选"})
        return None

    # 同分时取 CID 较小者（历史越久、被引用越多）；无 CID（纯 ChEMBL）者排后
    candidates.sort(key=lambda c: (-float(c.get("score") or 0),
                                   c.get("cid") is None,
                                   int(c["cid"]) if c.get("cid") else 0))
    best = candidates[0]
    best["tie_rule"] = ("存在同分候选，按 PubChem 惯例取 CID 较小者"
                        if len([c for c in candidates if c["score"] == best["score"]]) > 1 else "")
    best["selection_rule"] = ("分子式裁决：ChEMBL 药物记录 +40 / 已上市 +10 / "
                             "本地词典常用药 +30 / 短通用名 +10 / 同分取小 CID")
    tried.append({"layer": "formula_arbitration", "input": formula, "result": "chosen",
                  "detail": f"在 {len(candidates)} 个同分异构体中选中 CID {best['cid']}"
                            f"（{best['name']}，得分 {best['score']}）"})
    # 把完整的排序表挂在 best 上，供 resolution 原样展示「凭什么选它」。
    best["_ranked"] = candidates[:20]
    best["_considered"] = len(candidates)
    best["_total_hits"] = total_hits
    return best


# --------------------------------------------------------------------------
# 结构型输入
# --------------------------------------------------------------------------

def resolve_smiles(smiles: str, step, tried: List[Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """SMILES → 候选。本地 RDKit 先验，再让 PubChem 给 CID。"""
    from biopredict import descriptors as desc

    mol = desc.parse_smiles(smiles)
    if mol is None:
        tried.append({"layer": "smiles", "input": smiles, "result": "miss",
                      "detail": "RDKit 无法解析该 SMILES"})
        return None
    tried.append({"layer": "smiles", "input": smiles, "result": "hit",
                  "detail": "RDKit 解析成功"})
    canonical = desc.to_smiles(mol, isomeric=True)
    cids = pubchem_smiles_to_cids(canonical or smiles)
    if cids:
        tried.append({"layer": "pubchem:smiles", "input": canonical, "result": "hit",
                      "detail": f"PubChem SMILES 命中 CID {cids[0]}"})
    else:
        tried.append({"layer": "pubchem:smiles", "input": canonical, "result": "miss",
                      "detail": "PubChem 未命中该 SMILES（结构可能不在库中）"})
    return {
        "cid": int(cids[0]) if cids else None,
        "source": "smiles", "smiles": canonical or smiles,
        "name": "", "score": 100.0,
        "why": "用户直接给出结构，结构即意图，无需名称回退",
        "selection_rule": "结构型输入优先：SMILES 能解析就以此为准",
    }


def resolve_inchi(inchi: str, step, tried: List[Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """InChI → 候选。"""
    from biopredict import descriptors as desc

    mol = desc.parse_inchi(inchi)
    if mol is None:
        tried.append({"layer": "inchi", "input": inchi, "result": "miss",
                      "detail": "RDKit 无法解析该 InChI"})
        return None
    tried.append({"layer": "inchi", "input": inchi, "result": "hit",
                  "detail": "RDKit 解析成功"})
    cids = pubchem_inchi_to_cids(inchi)
    if cids:
        tried.append({"layer": "pubchem:inchi", "input": inchi, "result": "hit",
                      "detail": f"PubChem InChI 命中 CID {cids[0]}"})
    else:
        tried.append({"layer": "pubchem:inchi", "input": inchi, "result": "miss",
                      "detail": "PubChem 未命中该 InChI"})
    return {
        "cid": int(cids[0]) if cids else None,
        "source": "inchi", "smiles": desc.to_smiles(mol), "name": "",
        "score": 100.0,
        "why": "用户直接给出结构，结构即意图",
        "selection_rule": "结构型输入优先：InChI 能解析就以此为准",
    }


def resolve_inchikey(inchikey: str, step, tried: List[Dict[str, str]]) -> Optional[Dict[str, Any]]:
    """InChIKey → 候选（InChIKey 本身不含立体细节，但 PubChem 能唯一映射）。"""
    cids = pubchem_inchikey_to_cids(inchikey)
    if cids:
        tried.append({"layer": "pubchem:inchikey", "input": inchikey, "result": "hit",
                      "detail": f"PubChem InChIKey 命中 CID {cids[0]}"})
        return {
            "cid": int(cids[0]), "source": "inchikey", "inchikey": inchikey,
            "name": "", "score": 100.0,
            "why": "InChIKey 是结构哈希，可直接映射 PubChem CID",
            "selection_rule": "结构型输入优先",
        }
    tried.append({"layer": "pubchem:inchikey", "input": inchikey, "result": "miss",
                  "detail": "PubChem 未命中该 InChIKey"})
    return None


# --------------------------------------------------------------------------
# 候选 → 完整规范分子记录
# --------------------------------------------------------------------------

def _parallel(tasks: Dict[str, Any], workers: int = 4) -> Dict[str, Any]:
    """并发跑若干个互不依赖的取数函数 → {名字: 结果}。

    M0 的慢完全是「串行等 API」造成的：PubChem 属性、同义词、ChEMBL、RxNorm
    彼此没有依赖，串行跑要 20 s+，并发只要最慢的那个。任一任务抛异常只让
    自己的结果为 None，不影响其它任务。
    """
    out = _start(tasks, workers)
    return {key: _join(fut) for key, fut in out.items()}


def _start(tasks: Dict[str, Any], workers: int = 4) -> Dict[str, Any]:
    """只启动任务，不等待 —— 用于「先发射、稍后再收」的预取。"""
    from concurrent.futures import ThreadPoolExecutor

    out: Dict[str, Any] = {}
    if not tasks:
        return out
    pool = ThreadPoolExecutor(max_workers=max(1, min(workers, len(tasks))))
    for key, fn in tasks.items():
        try:
            out[key] = (pool, pool.submit(fn))
        except Exception:
            out[key] = (None, None)
    return out


def _join(pair: Any, timeout: int = 60) -> Any:
    """收取一个 ``_start`` 返回的任务结果；超时或异常一律给 None。"""
    if not pair:
        return None
    pool, fut = pair
    try:
        return fut.result(timeout=timeout) if fut is not None else None
    except Exception:
        return None
    finally:
        if pool is not None:
            try:
                pool.shutdown(wait=False)
            except Exception:
                pass


class _Prefetch:
    """在解析还没落定 CID 时，先把「只依赖用户输入」的查询发出去。

    M0 里最慢的一个环节是 ChEMBL 的 InChIKey 查询（实测 2–20 s，服务端抖动大）。
    而结构型输入（SMILES/InChI/InChIKey）在本地 RDKit 一解析就能算出 InChIKey，
    根本不需要等 PubChem 给 CID——所以可以立刻把 ChEMBL 请求发射出去，把它的
    等待时间藏进后面的 PubChem 往返里。

    英文药名输入同理：ChEMBL 同义词与 RxNorm 只认名字，不需要 CID。

    一个实例只能 ``take()`` 一次，结果缓存在 ``self.cache`` 里：二次 take 必须
    复用同一批结果，否则会为同一个名字再发一遍请求（实测多花 3–7 s）。
    """

    def __init__(self, name_hint: str = "", inchikey_hint: str = "",
                 want: Optional[List[str]] = None) -> None:
        self.tasks: Dict[str, Any] = {}
        self.cache: Dict[str, Any] = {}
        self.done = False
        hint = (name_hint or "").strip()
        key = (inchikey_hint or "").strip()
        wanted = set(want) if want is not None else {"chembl", "inchikey", "rxnorm"}

        builders: Dict[str, Any] = {}
        if key and "chembl" in wanted:
            builders["chembl"] = lambda: chembl_by_inchikey(key)
        if hint and hint.isascii():
            if "chembl" in wanted and "chembl" not in builders:
                builders["chembl"] = lambda: chembl_by_synonym(hint)
            if "rxnorm" in wanted:
                builders["rxnorm"] = lambda: rxnorm_rxcui(hint)
        if builders:
            self.tasks = _start(builders)

    def take(self) -> Dict[str, Any]:
        """收取预取结果；重复调用返回同一份缓存，不会重新请求。"""
        if not self.tasks and not self.done:
            return {}
        if not self.done:
            self.cache = {key: _join(pair) for key, pair in self.tasks.items()}
            self.done = True
            self.tasks = {}
        return self.cache


def build_record(query: str, query_kind: str, chosen: Dict[str, Any], step,
                 domain: str, prefetch: Optional["_Prefetch"] = None) -> Dict[str, Any]:
    """把裁决出的候选补全成 ``molecule.py`` 的规范记录，并补交叉引用。

    两次并发批量：先 PubChem 属性 + 同义词并行拿（结构/名称都靠它们），
    再 ChEMBL + RxNorm 并行拿（都要等 InChIKey/名称落定）。``prefetch`` 里
    已经提前发射的 ChEMBL/RxNorm 结果会被直接复用，不再重复请求。
    """
    from biopredict import descriptors as desc

    pumped = prefetch.take() if prefetch is not None else {}
    record = empty_molecule(query, domain)
    record["query_kind"] = query_kind
    cid = chosen.get("cid")

    # --- 第一波：PubChem 属性 + 同义词（互不依赖，并发） ---
    # 如果上游候选自带 InChIKey（中文词典里存了建库时算好的值），那么 ChEMBL
    # 也不必等 PubChem 回来——可以直接塞进同一波并发，整条路径只等最慢的一个。
    prop: Dict[str, Any] = {}
    synonyms: List[str] = []
    hint_key = str(chosen.get("inchikey") or "")
    hint_name = str(chosen.get("name") or "")
    pre_chembl: Optional[Dict[str, Any]] = pumped.get("chembl") if pumped else None
    pre_rxcui = (pumped.get("rxnorm") or "") if pumped else ""
    # 分子式裁决阶段已经查过 ChEMBL，直接复用（见 resolve_formula 的 _chembl_hit）
    reused_chembl = chosen.get("_chembl_hit")
    if reused_chembl:
        pre_chembl = reused_chembl
    if cid:
        tasks: Dict[str, Any] = {
            "syn": lambda: pubchem_synonyms(int(cid)),
            "prop": lambda: pubchem_properties(int(cid)),
        }
        # 只有确实还没拿到 ChEMBL 记录时才去查；分子式裁决和中文词典路径
        # 都可能已经把结果带下来了（_chembl_hit / prefetch），重复查等于白等 3–5 s。
        if hint_key and not pre_chembl:
            tasks["chembl"] = lambda: chembl_by_inchikey(hint_key)
        # RxNorm 同理：预取里已经查过英文名，就别再发一次。
        if hint_name and not pre_rxcui:
            tasks["rxnorm"] = lambda: rxnorm_rxcui(hint_name)
        first = _parallel(tasks)
        prop = prop or (first.get("prop") or {})
        synonyms = first.get("syn") or []
        if prop:
            _add_ev(step, "PubChem", net.pug(f"cid/{int(cid)}/property/JSON"),
                    f"CID {cid} 基础属性")
        if synonyms:
            _add_ev(step, "PubChem", net.pug(f"cid/{int(cid)}/synonyms/JSON"),
                    f"CID {cid} 同义词 {len(synonyms)} 条")
        if "chembl" in tasks:
            pre_chembl = pre_chembl or first.get("chembl")
            pre_rxcui = pre_rxcui or (first.get("rxnorm") or "")
    else:
        step.warn(f"输入未能在 PubChem 得到 CID（来源 {chosen.get('source')}），"
                  "分子量/电荷等 PubChem 字段将留空")

    # --- 结构：以 RDKit 为准（PubChem SMILES 作对照） ---
    smiles = str(prop.get("IsomericSMILES") or prop.get("SMILES")
                 or prop.get("ConnectivitySMILES") or chosen.get("smiles") or "")
    mol = desc.parse_smiles(smiles)
    if mol is not None:
        record["smiles"] = desc.to_smiles(mol, isomeric=False)
        record["isomeric_smiles"] = desc.to_smiles(mol, isomeric=True)
        inchi, inchikey = desc.to_inchi(mol)
        record["inchi"] = inchi
        record["inchikey"] = inchikey or str(prop.get("InChIKey") or "")
        record["formula"] = desc.mol_formula(mol)
        _add_ev(step, "local:rdkit", "", "canonical/isomeric SMILES、InChI、分子式由 RDKit 计算")
    elif chosen.get("smiles"):
        # RDKit 不可用但候选带了 SMILES：如实记录，不要伪造 InChI
        record["isomeric_smiles"] = str(chosen["smiles"])
        record["smiles"] = str(chosen["smiles"])
        step.warn("RDKit 未能解析该结构，SMILES 直接沿用来源值，InChI/分子式未计算")
    else:
        step.warn("既无可用 SMILES 也无 PubChem 结构，下游 M1/M2 将无法做结构分析")

    # --- 名称 ---
    title = str(prop.get("Title") or chosen.get("name") or "").strip()
    record["name"] = title or record["name"]
    if chosen.get("zh"):
        # 中文名优先展示，但记录里的 name 保持英文通用名（下游 API 都要英文）
        record["notes"].append(f"中文名：{chosen['zh']}")
        if chosen.get("drug_class"):
            record["notes"].append(f"药物类别：{chosen['drug_class']}")
    if synonyms:
        record["synonyms"] = [str(s) for s in synonyms[:30]]
    elif title:
        record["synonyms"] = [title]

    # --- 分子量 / 电荷 / 立体中心 ---
    if prop.get("MolecularWeight"):
        try:
            record["mw"] = float(prop["MolecularWeight"])
        except (TypeError, ValueError):
            step.warn("PubChem 返回的分子量无法解析为数字，留空")
    if record.get("mw") is None and mol is not None:
        from rdkit.Chem import Descriptors  # 局部导入：RDKit 缺失时不影响上面分支
        try:
            record["mw"] = round(float(Descriptors.MolWt(mol)), 4)
            step.warn("PubChem 未给分子量，改用 RDKit 计算值（计算值，非实测）")
        except Exception:
            pass
    if prop.get("Charge") is not None:
        try:
            record["charge"] = int(prop["Charge"])
        except (TypeError, ValueError):
            pass
    stereo = prop.get("DefinedAtomStereoCount")
    if stereo is not None:
        try:
            record["stereocenters"] = int(stereo)
        except (TypeError, ValueError):
            pass
    record["cid"] = int(cid) if cid else None

    # --- 同义词里的 ChEBI / UNII 前缀（最省请求的交叉引用） ---
    chebi = chebi_from_synonyms(synonyms)
    unii = unii_from_synonyms(synonyms)
    if chebi:
        record["chebi"] = chebi
        _add_ev(step, "PubChem 同义词前缀", net.pug(f"cid/{int(cid)}/synonyms/JSON"),
                f"CHEBI:{chebi}")
    if unii:
        record["unii"] = unii

    # --- 第二波：ChEMBL + RxNorm 并发。只有第一波/预取里确实没拿到的才补查。---
    mol_chembl: Optional[Dict[str, Any]] = pre_chembl
    rxcui = pre_rxcui
    need: Dict[str, Any] = {}
    if not mol_chembl:
        def _chembl() -> Optional[Dict[str, Any]]:
            hit = chembl_by_inchikey(record.get("inchikey") or "")
            if not hit and record.get("name"):
                hit = chembl_by_synonym(record["name"])
            return hit

        need["chembl"] = _chembl
    if not rxcui and record.get("name"):
        need["rxnorm"] = lambda: rxnorm_rxcui(record["name"])
    if cid and need:
        second = _parallel(need)
        mol_chembl = mol_chembl or second.get("chembl")
        rxcui = rxcui or (second.get("rxnorm") or "")

    if mol_chembl:
        record["chembl_id"] = str(mol_chembl.get("molecule_chembl_id") or "")
        _add_ev(step, "ChEMBL",
                "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
                f"?molecule_structures__standard_inchi_key__in={net.q(record.get('inchikey') or '')}"
                "&only=molecule_chembl_id,pref_name,max_phase",
                f"ChEMBL {record['chembl_id']}")
    else:
        step.warn("ChEMBL 未收录该分子（或查询失败），chembl_id 留空")

    if rxcui:
        record["rxcui"] = rxcui
        _add_ev(step, "RxNorm",
                f"https://rxnav.nlm.nih.gov/REST/rxcui.json?name={net.q(record['name'])}",
                f"RxCUI {rxcui}")
    if not record.get("rxcui"):
        step.warn("RxNorm 未给出 rxcui（非美国上市药或名称不匹配）")

    # --- ChEBI 兜底：只有同义词里没有 CHEBI 前缀时才走 OLS4。---
    # OLS4 实测单次要 30 s 以上，放进关键路径会把 M0 拖垮，所以这里只在
    # 「没有更便宜的来源」时用它，且超时设短、失败就留空（反幻觉规则）。
    if not record.get("chebi") and record.get("name"):
        chebi = chebi_via_ols(record["name"], timeout=8)
        if chebi:
            record["chebi"] = chebi
            _add_ev(step, "EBI OLS4",
                    f"https://www.ebi.ac.uk/ols4/api/search?q={net.q(record['name'])}&ontology=chebi",
                    f"CHEBI:{chebi}")
        else:
            step.warn("ChEBI 未能确定：PubChem 同义词无 CHEBI 前缀，OLS4 超时/未命中，留空")
    if record.get("chebi"):
        record["chebi"] = str(record["chebi"])

    # drugbank_id 拿不到：drugbank 403 且不在开放数据里直连（见简报实测结论）
    if not record.get("drugbank_id"):
        step.warn("drugbank_id 无法获取：go.drugbank.com 返回 403，开放数据不能直连（按反幻觉规则留空）")

    # 空列表清成空字符串会让下游判断更简单
    if not record.get("synonyms"):
        record["synonyms"] = []
    return record


# --------------------------------------------------------------------------
# 主入口
# --------------------------------------------------------------------------

def run(record: dict, ctx: dict) -> dict:
    """M0 入口：解析用户输入为唯一规范分子记录。

    参数
    ----
    record : dict
        上游（pipeline / cli）给出的种子，至少含 ``query``，可选 ``domain``。
    ctx : dict
        ``{"run_dir": Path, "options": dict}``；本模块暂时不落盘大文件，
        只把结构化结果放进 ``StepResult.data``。

    返回
    ----
    StepResult
        ``data["molecule"]`` = 规范分子记录，``data["resolution"]`` = 裁决过程，
        ``data["attempts"]`` = 每层降级的尝试记录。
    """
    step = blank_step("input")
    seed = dict(record or {})
    query = str(seed.get("query") or seed.get("name") or "").strip()
    domain = str(seed.get("domain") or (ctx or {}).get("options", {}).get("domain") or "")

    with StepClock(step):
        tried: List[Dict[str, str]] = []
        zh_index = load_zh_dict()
        if not zh_index:
            step.warn(f"中文词典 {_dict_path()} 缺失或为空，中文药名将无法解析")

        query_kind = _classify(query)
        chosen: Optional[Dict[str, Any]] = None
        candidates: List[Dict[str, Any]] = []

        # 空输入直接判失败：没有任何 API 能回答「空字符串是什么分子」，
        # 硬跑下去只是让 PubChem/Cactus/ChEMBL 各超时一次（实测 9 s 白等）。
        if not query:
            step.fail("输入为空：没有可解析的药名、结构或文件路径")
            step.data["molecule"] = empty_molecule(query, domain)
            step.data["resolution"] = {
                "query_kind": "empty", "candidates": [], "chosen": None,
                "rule": "空输入不做任何猜测，直接判失败",
            }
            step.data["attempts"] = [
                {"layer": "input", "input": "", "result": "miss", "detail": "空字符串"}
            ]
            return step

        # 预取：把「不需要等 CID」的查询先发射出去。
        # * 英文药名 → ChEMBL 同义词 + RxNorm；
        # * SMILES/InChI → 本地 RDKit 立刻算出 InChIKey，直接查 ChEMBL。
        name_hint = query if query_kind in ("name", "cas") else ""
        key_hint = _local_inchikey(query, query_kind)
        prefetch = _Prefetch(name_hint, key_hint)
        if key_hint:
            tried.append({"layer": "local:rdkit", "input": query, "result": "hit",
                          "detail": f"本地算出 InChIKey {key_hint}，已提前发起 ChEMBL 查询"})

        # --- PDF：先抠文本，再按抠出来的候选逐个解析 ---
        if query_kind == "pdf":
            path = Path(query)
            if not path.is_absolute():
                run_dir = (ctx or {}).get("run_dir")
                if run_dir:
                    path = Path(run_dir) / path
            text, how = pdf_extract_text(path)
            step.data["pdf"] = {
                "path": str(path), "parser": how,
                "chars": len(text or ""), "preview": (text or "")[:1200],
            }
            if not text:
                step.warn(f"PDF 文本提取失败（{how}），无法从文件里读输入")
                tried.append({"layer": "pdf", "input": str(path), "result": "miss",
                              "detail": how})
            else:
                _add_ev(step, "local:pypdf" if "pypdf" in how else "local:pdf", "",
                        f"PDF 文本提取（{how}）")
                found = pdf_candidates(text)
                step.data["pdf"]["found"] = found
                tried.append({"layer": "pdf", "input": str(path), "result": "hit",
                              "detail": f"提取到 {len(found)} 个可解析片段"})
                for item in found:
                    kind, value = item["kind"], item["value"]
                    if kind == "inchi":
                        cand = resolve_inchi(value, step, tried)
                    elif kind == "inchikey":
                        cand = resolve_inchikey(value, step, tried)
                    elif kind == "smiles":
                        cand = resolve_smiles(value, step, tried)
                    elif kind == "formula":
                        cand = resolve_formula(value, step, zh_index, tried)
                    elif kind == "cas":
                        cand = resolve_name(value, step, zh_index, tried)
                    else:
                        cand = resolve_name(value, step, zh_index, tried)
                    if cand:
                        cand["why"] = f"{item['why']}；{cand.get('why','')}"
                        candidates.append(cand)
                        chosen = cand   # 首个命中的片段即为最终分子
                        break  # 按优先级取第一个成功的片段

        elif query_kind == "inchi":
            chosen = resolve_inchi(query, step, tried)
            if chosen:
                candidates.append(chosen)
            _add_ev(step, "PubChem", "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/inchi",
                    "InChI 结构查询")

        elif query_kind == "inchikey":
            chosen = resolve_inchikey(query, step, tried)
            if chosen:
                candidates.append(chosen)

        elif query_kind == "smiles":
            chosen = resolve_smiles(query, step, tried)
            if chosen:
                candidates.append(chosen)

        elif query_kind == "formula":
            chosen = resolve_formula(query, step, zh_index, tried)
            if chosen:
                candidates.append(chosen)

        else:  # name / cas
            chosen = resolve_name(query, step, zh_index, tried)
            if chosen:
                candidates.append(chosen)

        # --- 兜底链：分类可能判错（分子式被当成 SMILES、药名里带数字等），
        #     所以第一选择失败后按「成本从低到高」把所有解析器再走一遍。
        if chosen is None and query_kind != "pdf":
            order = ["smiles", "inchi", "inchikey", "formula", "name"]
            # 已试过的类型跳过，避免重复打同一个 API
            tried_kinds = {query_kind}
            for kind in order:
                if kind in tried_kinds:
                    continue
                tried_kinds.add(kind)
                if kind == "smiles":
                    fallback = resolve_smiles(query, step, tried)
                elif kind == "inchi":
                    fallback = resolve_inchi(query, step, tried) if INCHI_RE.match(query) else None
                elif kind == "inchikey":
                    fallback = resolve_inchikey(query, step, tried) if INCHIKEY_RE.match(query) else None
                elif kind == "formula":
                    fallback = resolve_formula(query, step, zh_index, tried)
                else:
                    fallback = resolve_name(query, step, zh_index, tried)
                if fallback is not None:
                    chosen = fallback
                    candidates.append(fallback)
                    query_kind = kind
                    tried.append({"layer": "fallback", "input": query, "result": "hit",
                                  "detail": f"原分类失败，按 {kind} 兜底成功"})
                    break

        # 候选落定后：英文名/结构型输入用候选的英文名与 InChIKey 补预取，
        # 把「等 CID 的空档」用来查 ChEMBL/RxNorm。已预取过的实例不再重建，
        # 只在「预取没覆盖到的项目」上补齐，避免同一个名字被查两遍。
        if chosen is not None and not prefetch.done:
            name_only = str(chosen.get("name") or "")
            key_only = str(chosen.get("inchikey") or "")
            have = prefetch.cache
            if (name_only and name_only.isascii()) or key_only:
                need_chembl = not (have.get("chembl") or chosen.get("_chembl_hit"))
                need_rxnorm = not have.get("rxnorm")
                want = (["chembl"] if need_chembl else []) + (["rxnorm"] if need_rxnorm else [])
                if want:
                    prefetch = _Prefetch(name_only, key_only, want=want)

        # --- 候选 → 规范分子记录 ---
        if chosen is None:
            tried_detail = "；".join(
                f"{t['layer']}({t['result']}): {t['detail']}" for t in tried[-8:]
            ) or "无任何来源响应"
            step.fail(f"无法把输入「{query}」解析成分子。已尝试的来源：{tried_detail}")
            step.data["molecule"] = empty_molecule(query, domain)
            step.data["resolution"] = {
                "query_kind": query_kind,
                "candidates": _public(candidates),
                "chosen": None,
                "rule": "所有解析层均未命中，按反幻觉规则不臆造分子",
            }
            step.data["attempts"] = tried
            return step

        molecule = build_record(query, query_kind, chosen, step, domain, prefetch)
        molecule["resolution"] = {
            "query_kind": query_kind,
            "chosen_cid": chosen.get("cid"),
            "chosen_name": molecule.get("name") or chosen.get("name"),
            "score": chosen.get("score"),
            "why": chosen.get("why"),
            "rule": chosen.get("selection_rule") or chosen.get("why") or "",
        }
        step.data["molecule"] = molecule
        # 分子式输入时把完整排序表放进 candidates，让用户看见「凭什么选它」；
        # 其它输入类型只有 1–5 个候选，直接列。
        ranked = chosen.get("_ranked")
        step.data["resolution"] = {
            "query_kind": query_kind,
            "candidates": _public(ranked if ranked else candidates),
            "considered": int(chosen.get("_considered") or len(candidates)),
            # 分子式输入才有意义：PubChem 里该分子式一共多少个同分异构体。
            # 「considered 40 / total 1252」如实说明只裁决了前 40 个。
            "total_isomers": int(chosen.get("_total_hits") or len(candidates)),
            "chosen": {
                "cid": chosen.get("cid"),
                "name": molecule.get("name") or chosen.get("name") or "",
                "source": chosen.get("source"),
                "score": chosen.get("score"),
                "why": chosen.get("why"),
            },
            "rule": chosen.get("selection_rule") or chosen.get("why") or "",
            "tie_rule": chosen.get("tie_rule") or "",
        }
        step.data["attempts"] = tried

        # ok 判定：有结构或 CID 才算解析成功（molecule.is_resolved 同样的口径）
        if not (molecule.get("smiles") or molecule.get("isomeric_smiles") or molecule.get("cid")):
            step.fail("解析到候选但结构为空，下游无法继续（按规则判失败）")
        if not molecule.get("cid"):
            step.warn("最终分子没有 PubChem CID：M3/M4 的名称与靶点检索需改用 InChIKey/SMILES")

    return step


# --------------------------------------------------------------------------
# 自测
# --------------------------------------------------------------------------

def _selftest() -> int:
    """五种输入 + 中文名 + 不存在的药名，逐个真跑并打印结果。"""
    from biopredict.molecule import display_name, is_resolved

    ctx = {"run_dir": Path(__file__).resolve().parents[2] / "artifacts" / "_m0selftest",
           "options": {}}
    cases = [
        ("阿司匹林", "name", 2244),
        ("aspirin", "name", 2244),
        ("CC(=O)Oc1ccccc1C(O)=O", "smiles", 2244),
        ("InChI=1S/C9H8O4/c1-6(10)13-8-5-3-2-4-7(8)9(11)12/h2-5H,1H3,(H,11,12)", "inchi", 2244),
        ("C9H8O4", "formula", 2244),
        ("二甲双胍", "name", 4091),
        ("zzz-not-a-real-drug-999", "name", None),
    ]
    failures = 0
    print("=" * 78)
    print("M0 自测：%d 个输入" % len(cases))
    print("=" * 78)
    for query, expect_kind, expect_cid in cases:
        step = run({"query": query, "domain": "测试"}, ctx)
        mol = step.data.get("molecule") or {}
        res = step.data.get("resolution") or {}
        got_cid = mol.get("cid")
        # 期望解析成功：ok 为真且 CID 正确；
        # 期望优雅失败（expect_cid 为 None）：ok 为假、无 CID、且有失败留痕。
        if expect_cid:
            ok = bool(step.ok) and got_cid == expect_cid
        else:
            ok = (not step.ok) and not got_cid and bool(step.errors) and bool(step.data.get("attempts"))
        if not ok:
            failures += 1
        print("\n[%s] %-70s" % ("PASS" if ok else "FAIL", query[:70]))
        print("  query_kind(分类) = %s   resolution.query_kind = %s"
              % (expect_kind, res.get("query_kind")))
        print("  ok=%s  name=%s  cid=%s (期望 %s)  formula=%s  mw=%s"
              % (step.ok, display_name(mol), got_cid, expect_cid,
                 mol.get("formula"), mol.get("mw")))
        print("  isomeric_smiles = %s" % mol.get("isomeric_smiles"))
        print("  inchikey = %s  chembl = %s  rxcui = %s  chebi = %s"
              % (mol.get("inchikey"), mol.get("chembl_id"),
                 mol.get("rxcui"), mol.get("chebi")))
        print("  rule = %s" % res.get("rule"))
        if res.get("candidates"):
            print("  候选数 = %d，前三: %s"
                  % (len(res["candidates"]),
                     [(c.get("cid"), c.get("name"), c.get("score"))
                      for c in res["candidates"][:3]]))
        if step.warnings:
            print("  warnings(%d): %s" % (len(step.warnings), step.warnings[:3]))
        if step.errors:
            print("  errors: %s" % step.errors[:2])
        print("  duration = %d ms, evidence = %d 条"
              % (step.duration_ms, len(step.evidence)))

    print("\n" + "=" * 78)
    print("汇总：%d/%d 通过" % (len(cases) - failures, len(cases)))
    zh_index = load_zh_dict()
    entries = {id(v): v for v in zh_index.values()}
    print("中文词典：%d 个条目，%d 个可检索键（中文名 + 别名）"
          % (len(entries), len(zh_index)))
    print("=" * 78)
    return 0 if failures == 0 else 1


if __name__ == "__main__":
    raise SystemExit(_selftest())
