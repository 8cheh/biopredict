"""M3 —— 说明书与类似药物检索：这个药干什么用、机制是什么、还有谁像它。

三条数据线，全部有可点来源：

* 线 A 说明书（DailyMed SPL XML + openFDA label 兜底）
  SPL 的真实结构是 ``<component><structuredBody><section>`` 的**深层嵌套**，
  而且机制、不良反应这类关键内容常常在**子 section**里（例如
  ``12 CLINICAL PHARMACOLOGY`` 下面的 ``12.1 Mechanism of Action``，
  LOINC 43679-0）。所以这里用递归遍历器把整棵 section 树走完，不是只抓顶层。
* 线 B 类似药物（PubChem fastsimilarity + RDKit 复核 + ChEMBL 深度补全）
  PubChem 给的 CID 列表必须用 RDKit 的 ECFP4 tanimoto **复核**——实测两家的
  相似度度量差异极大：PubChem Threshold=85 返回的 25 个 CID 里，RDKit 算出来
  ≥0.5 的只有 4 个（含自身）。所以阈值从高往低走（99→95→90→85）全走一遍，
  再去盐、按骨架去重，才能既拿到最像的类似物、也不漏掉沙洛沙宗这类真药。
* 线 C ATC 分类层级（ChEMBL atc_class + RxNorm rxclass）

反幻觉约束（本模块最要紧的部分）：抽不到的节一律标 ``unavailable``，
中文摘要只呈现**本次真的抓到**的原文并配中文术语对照；抓不到就明说
「说明书未提供，见 M4 知识图谱推断」。绝不用模型记忆补药理。
"""

from __future__ import annotations

import re
import threading
import time
import xml.etree.ElementTree as ET
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime
from typing import Any, Dict, List, Optional, Tuple

from biopredict import descriptors as D
from biopredict import net
from biopredict.contract import StepClock, StepResult, blank_step
from biopredict.molecule import display_name

# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

DAILYMED_SPLS = "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls.json"
DAILYMED_XML = "https://dailymed.nlm.nih.gov/dailymed/services/v2/spls/{setid}.xml"
DAILYMED_PAGE = "https://dailymed.nlm.nih.gov/dailymed/services/drug.cfm?setid={setid}"
OPENFDA_LABEL = "https://api.fda.gov/drug/label.json"
PUBCHEM_SIMILAR = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/fastsimilarity_2d/"
                   "cid/{cid}/cids/JSON?Threshold={threshold}&MaxRecords={max_records}")
PUBCHEM_PROPS = ("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cids}/property/"
                 "Title,ConnectivitySMILES,IsomericSMILES,MolecularWeight,InChIKey/JSON")
CHEMBL_MOLECULE = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
CHEMBL_MECHANISM = "https://www.ebi.ac.uk/chembl/api/data/mechanism.json"
CHEMBL_TARGET = "https://www.ebi.ac.uk/chembl/api/data/target.json"
CHEMBL_ATC = "https://www.ebi.ac.uk/chembl/api/data/atc_class.json"
RXNORM_RXCLASS = "https://rxnav.nlm.nih.gov/REST/rxclass/class/byDrugName.json"

SECTION_CHARS = 2000            # 每节纯文本截断长度
SIMILAR_DEEP = 12               # 深度补全的类似药上限
SIMILAR_MIN = 8                 # 期望的验真类似药数量下限
SIMILAR_POOL = 40               # RDKit 复核后保留的候选总数上限
MIN_TANIMOTO = 0.5              # RDKit 复核阈值，低于此值丢弃
THRESHOLD_LADDER = (99, 95, 90, 85)   # PubChem 相似度阈值，从高到低全走
MAX_PROPS_PER_CALL = 100        # PubChem 一次批量取属性的 CID 上限
POOL = 6                        # 并发上限
MAX_SCAN_SPL = 10               # 最多下载解析多少份 SPL（无 hints 时的预算）
EARLY_STOP_SPL = 4              # 有 hints 时，串行最多试几份就放弃 early-stop
MAX_SEARCH_TERMS = 6            # 最多用几个检索词查 DailyMed
MAX_SEARCH_WORKERS = 6          # 并发查 DailyMed 检索词的上限
OPENFDA_BATCH = 20              # openFDA 一次批量查多少个 set_id
OPENFDA_HINT_WORKERS = 8        # openFDA 预筛的并发批次数
OPENFDA_TIMEOUT = 8             # openFDA 预筛超时（比默认 25s 短，它只是排序提示）
OPENFDA_BUDGET = 12             # openFDA 预筛总预算（秒）；超了就按已有提示排序

# LOINC 章节代码（SPL 的 <code code="..."/>）
SECTION_CODES: Dict[str, set] = {
    "indications": {"34067-9"},
    "dosage_and_administration": {"34068-7"},
    "mechanism_of_action": {"43679-0"},
    "clinical_pharmacology": {"34090-1"},
    "warnings": {"34071-1", "43685-7"},
    "contraindications": {"34070-3"},
    "adverse_reactions": {"34084-4"},
    "drug_interactions": {"34073-7"},
    "boxed_warning": {"34066-1"},
}

# 标题兜底（有些 section 不带 code，只能靠标题认）
SECTION_TITLES: Dict[str, str] = {
    "indications": r"indications?\s*(?:and|&)\s*usage|^uses$|^indications\b",
    "dosage_and_administration": r"dosage\s*(?:and|&)\s*administration",
    "mechanism_of_action": r"mechanism\s+of\s+action",
    "clinical_pharmacology": r"clinical\s+pharmacology",
    "warnings": r"^warnings?\b|warnings?\s+and\s+precautions",
    "contraindications": r"^contraindications?\b",
    "adverse_reactions": r"adverse\s+reactions",
    "drug_interactions": r"^drug\s+interactions?\b",
    "boxed_warning": r"^warning\s*:|^\s*boxed\s+warning",
}

# ATC 代码长度 → 层级。ATC 官方层级是 1 / 3 / 4 / 5 / 7 个字符：
#   A（1）= 解剖主类，A01（3）= 治疗主类，A01A（4）= 药理亚类，
#   A01AA（5）= 化学主类，A01AA01（7）= 化学物质。
# 按长度判断，不硬编码任何具体代码。
ATC_LEVEL_BY_LEN: Dict[int, Tuple[int, str]] = {
    1: (1, "解剖主类 anatomical main group"),
    3: (2, "治疗主类 therapeutic subgroup"),
    4: (3, "药理亚类 pharmacological subgroup"),
    5: (4, "化学主类 chemical subgroup"),
    7: (5, "化学物质 chemical substance"),
}

# 英文 → 中文术语表。只用于给**抓到的原文**配中文术语，
# 表里没有的说法一律保留英文，不做任何"补充解释"。
ZH_TERMS: List[Tuple[str, str]] = [
    (r"reduce the risk of death", "降低死亡风险"),
    (r"risk of death", "死亡风险"),
    (r"myocardial infarction|\bMI\b", "心肌梗死"),
    (r"heart attack", "心脏病发作"),
    (r"ischemic stroke", "缺血性卒中"),
    (r"transient ischemic attack|\bTIA\b", "短暂性脑缺血发作"),
    (r"recurrent stroke", "卒中复发"),
    (r"chronic coronary artery disease", "慢性冠状动脉疾病"),
    (r"unstable angina pectoris", "不稳定型心绞痛"),
    (r"chronic stable angina", "慢性稳定型心绞痛"),
    (r"coronary artery disease", "冠状动脉疾病"),
    (r"platelet aggregation", "血小板聚集"),
    (r"platelet", "血小板"),
    (r"thromboxane", "血栓素"),
    (r"prostaglandin", "前列腺素"),
    (r"cyclooxygenase(?:-1)?|\bCOX-?1?\b", "环氧合酶"),
    (r"arachidonic acid", "花生四烯酸"),
    (r"irreversible inactivation", "不可逆失活"),
    (r"serine residue", "丝氨酸残基"),
    (r"inhibit(?:s|ion|ed|or)?\b", "抑制"),
    (r"glucose tolerance", "葡萄糖耐量"),
    (r"basal and postprandial plasma glucose", "基础及餐后血糖"),
    (r"blood glucose", "血糖"),
    (r"glycemic control", "血糖控制"),
    (r"antihyperglycemic agent", "降血糖药"),
    (r"type 2 diabetes mellitus|type 2 diabetes", "2 型糖尿病"),
    (r"diabetes mellitus", "糖尿病"),
    (r"hyperglycemia", "高血糖"),
    (r"insulin sensitivity", "胰岛素敏感性"),
    (r"hepatic glucose production", "肝糖生成"),
    (r"intestinal absorption of glucose", "肠道葡萄糖吸收"),
    (r"peripheral glucose uptake", "外周葡萄糖摄取"),
    (r"insulin secretion", "胰岛素分泌"),
    (r"lactic acidosis", "乳酸性酸中毒"),
    (r"adjunct to diet and exercise", "饮食与运动之外的辅助治疗"),
    (r"temporary relief", "暂时缓解"),
    (r"minor aches and pains", "轻微疼痛"),
    (r"delayed action", "延迟起效"),
    (r"fast relief", "快速缓解"),
    (r"immediate relief", "即刻缓解"),
    (r"inflammation", "炎症"),
    (r"\bfever\b", "发热"),
    (r"\bpain\b", "疼痛"),
    (r"headache", "头痛"),
    (r"rheumatoid arthritis", "类风湿关节炎"),
    (r"osteoarthritis", "骨关节炎"),
    (r"arthritis", "关节炎"),
    (r"bleeding", "出血"),
    (r"gastrointestinal", "胃肠道"),
    (r"\bulcer", "溃疡"),
    (r"as recommended by your doctor", "按医嘱使用"),
    (r"acute treatment", "急性期治疗"),
    (r"rapid onset of action", "快速起效"),
    (r"percutaneous coronary intervention", "经皮冠状动脉介入"),
    (r"limitation of use", "使用限制"),
    (r"reduce the risk", "降低风险"),
    (r"prevent(?:s|ion)?\b", "预防"),
    (r"treatment of", "治疗"),
    (r"relief of", "缓解"),
    (r"\bindicated\b", "适用于"),
    (r"adults and pediatric patients", "成人与儿童患者"),
]

# 适应症 → 下游 M4 用的英文标准关键词（只从抓到的文本里认，不扩展结论）
INDICATION_KEYWORDS: List[Tuple[str, str]] = [
    (r"myocardial infarction|heart attack", "myocardial infarction"),
    (r"coronary artery disease|coronary", "coronary artery disease"),
    (r"angina", "angina"),
    (r"ischemic stroke|\bstroke\b|cerebral infarction", "stroke"),
    (r"transient ischemic attack|\btia\b", "transient ischemic attack"),
    (r"platelet aggregation|thromboxane|antithrombotic|anticoagul", "platelet aggregation"),
    (r"thrombosis|thromboembol|clot", "thrombosis"),
    (r"\bpain\b|ache", "pain"),
    (r"inflammat", "inflammation"),
    (r"\bfever\b|pyrexia", "fever"),
    (r"arthritis", "arthritis"),
    (r"diabet|glycemi|hyperglycemi|blood glucose", "hyperglycemia"),
    (r"insulin", "insulin resistance"),
    (r"obesity|weight loss|body weight", "obesity"),
    (r"preeclampsia|pre-eclampsia", "preeclampsia"),
    (r"colorectal|cancer|neoplasm|carcinoma", "neoplasia"),
    (r"migraine", "migraine"),
    (r"dysmenorrhea|menstrual", "dysmenorrhea"),
]

# 用于「它比本药多/少什么基团」的可计算特征表（SMARTS）。
# 注意 SMARTS 的坑：[OX2](C) 会把酯键上的氧一起匹配（羰基碳也是 C），
# 所以甲氧基必须限定成 [OX2]([CH3])c；羟基不能写成裸 [OX2H]，
# 否则同一个 OH 会在"酚羟基"和"羟基"里被数两次，报告里就会冒出假差异。
FEATURES: List[Tuple[str, str]] = [
    ("羧基", "[CX3](=O)[OX2H1]"),
    ("乙酰基", "CC(=O)"),
    ("酯键", "[CX3](=O)[OX2H0][#6]"),
    ("酚羟基", "[OX2H]c"),
    ("醇羟基", "[OX2H][CX4]"),
    ("甲氧基", "[OX2]([CH3])c"),
    ("甲基", "[CH3]"),
    ("伯胺", "[NX3;H2;!$(NC=O);!$(N=*)]"),
    ("酰胺", "[CX3](=O)[NX3]"),
    ("胍基", "[NX3][CX3](=[NX2])[NX3]"),
    ("三氟甲基", "C(F)(F)F"),
    ("卤素", "[F,Cl,Br,I]"),
    ("硝基", "[N+](=O)[O-]"),
    ("磺酰胺", "[SX4](=O)(=O)[NX3]"),
    ("腈基", "C#N"),
]


# --------------------------------------------------------------------------
# XML / 文本小工具
# --------------------------------------------------------------------------

def _lname(el: ET.Element) -> str:
    """去掉命名空间前缀的标签名（SPL 用的是 urn:hl7-org:v3）。"""
    tag = el.tag
    if not isinstance(tag, str):
        return ""
    return tag.rsplit("}", 1)[-1]


def _squash(text: Any) -> str:
    """压缩空白，顺手清掉标点前的多余空格。"""
    if not text:
        return ""
    out = re.sub(r"[ \t\r\f\v]+", " ", str(text))
    out = re.sub(r" *\n *", "\n", out)
    out = re.sub(r"\s+([,;:.!?])", r"\1", out)
    return re.sub(r"\n{3,}", "\n\n", out).strip()


def _paragraph_texts(el: ET.Element) -> List[str]:
    """把 <text> 里的 <paragraph>/<item> 拼成纯文本行，避免重复收集。"""
    parts: List[str] = []
    for child in el:
        tag = _lname(child)
        if tag == "paragraph":
            chunk = _squash("".join(child.itertext()))
            if chunk:
                parts.append(chunk)
        elif tag == "item":
            chunk = _squash("".join(child.itertext()))
            if chunk:
                parts.append("• " + chunk)
        else:
            parts.extend(_paragraph_texts(child))
    return parts


def _walk_sections(node: ET.Element, level: int, out: List[Dict[str, Any]]) -> None:
    """递归遍历整棵 SPL 树，收集每一个 <section>。

    SPL 不是"一个 section 一个兄弟"的扁平结构：真正的 section 挂在
    ``<component><structuredBody>`` 里面，子 section 又嵌在父 section 里。
    只扫顶层会漏掉 ``12.1 Mechanism of Action`` 这类关键节——这正是本模块
    必须写递归遍历器的原因（实测阿司匹林 DURLAZA 标签 36 个 section 里，
    机制藏在第 2 层）。

    还有第二个坑：处方标签的父节常常**自己不带正文**，内容全在子节里。
    例如 ``5 WARNINGS AND PRECAUTIONS`` 的文本在 ``5.1/5.2/5.3`` 里，
    ``6 ADVERSE REACTIONS`` 的文本在 ``6.1 Clinical Trials Experience`` 里。
    如果只取父节自己的 <text>，这些节会被误判成"缺失"。所以父节没正文时，
    用它的后代节文本补齐，并标记 text_from_children 说明来源。
    """
    for child in node:
        if _lname(child) == "section":
            code = ""
            title = ""
            texts: List[str] = []
            for sub in child:
                tag = _lname(sub)
                if tag == "code" and not code:
                    code = (sub.get("code") or "").strip()
                elif tag == "title" and not title:
                    title = _squash("".join(sub.itertext()))
                elif tag == "text":
                    texts.extend(_paragraph_texts(sub))
            index = len(out)
            out.append({
                "code": code,
                "title": title,
                "level": level,
                "text": _squash("\n".join(texts)),
                "text_from_children": False,
                "descendant_end": index + 1,
            })
            _walk_sections(child, level + 1, out)
            # 扁平列表是 DFS 序，子节紧跟在父节后面；记下这个范围才知道
            # "哪些节点是它的后代"。
            out[index]["descendant_end"] = len(out)
            if not out[index]["text"]:
                descendants = [sec["text"]
                               for sec in out[index + 1:out[index]["descendant_end"]]
                               if sec["text"]]
                if descendants:
                    out[index]["text"] = _squash("\n".join(descendants))
                    out[index]["text_from_children"] = True
        else:
            _walk_sections(child, level, out)


def _actib_ingredients(root: ET.Element) -> List[str]:
    """取活性成分（classCode=ACTIB），用于判断单方还是复方。"""
    names: List[str] = []
    for el in root.iter():
        if _lname(el) != "ingredient" or (el.get("classCode") or "").upper() != "ACTIB":
            continue
        for node in el.iter():
            if _lname(node) == "name" and (node.text or "").strip():
                names.append(_squash(node.text).upper())
                break
    return names


def _doc_type(root: ET.Element) -> str:
    """SPL 文档类型：HUMAN PRESCRIPTION / HUMAN OTC / OTC ANIMAL ..."""
    for el in root.iter():
        if _lname(el) == "code" and el.get("codeSystem") == "2.16.840.1.113883.6.1":
            return _squash(el.get("displayName") or el.get("code") or "").upper()
    return ""


# --------------------------------------------------------------------------
# 中文呈现：原文引用 + 术语对照（只翻译抓到的东西）
# --------------------------------------------------------------------------

def _zh_terms(text: str) -> List[str]:
    """按术语表从原文里认出中文术语，按出现顺序去重返回。

    术语表里有包含关系的条目（"降低死亡风险" / "降低风险" / "死亡风险"），
    三者会命中同一段文字。这里做**最长优先**：匹配到的区段被占用后，
    短的同义条目就不再重复计入，免得术语对照里出现一串自我重复。
    """
    if not text:
        return []
    taken: List[Tuple[int, int]] = []
    found: List[Tuple[int, str]] = []
    for pattern, zh in sorted(ZH_TERMS, key=lambda pair: -len(pair[1])):
        for match in re.finditer(pattern, text, re.I):
            start, end = match.span()
            if any(start < t_end and t_start < end for t_start, t_end in taken):
                continue      # 与已计入的长术语重叠，跳过
            taken.append((start, end))
            found.append((start, zh))
            break             # 同一个术语只记一次
    return [zh for _, zh in sorted(found)]


def _clip(text: str, limit: int) -> str:
    body = _squash(text)
    if len(body) <= limit:
        return body
    return body[:limit].rsplit(" ", 1)[0] + "…"


def _quote_with_terms(text: str, limit: int) -> str:
    """把抓到的一句英文原文配上一串中文术语对照。

    这是本模块对"中文摘要"的诚实做法：**不翻译成看似通顺的中文**，
    因为那必然掺入原文没有的信息；而是给出原文 + 术语对照，读者能核对。
    """
    if not text:
        return ""
    quote = _clip(text, limit)
    terms = _zh_terms(quote)
    if terms:
        return f"「{quote}」（术语：{'、'.join(terms)}）"
    return f"「{quote}」（原文为英文，未提供中文术语对照）"


def _split_sentences(text: str, limit: int) -> List[str]:
    """把一段说明书文本切成句子（去掉节标题前缀）。"""
    if not text:
        return []
    body = _squash(text.replace("\n", " "))
    # 去掉 "12.1 MECHANISM OF ACTION" / "1 INDICATIONS AND USAGE" 这类节标题前缀
    body = re.sub(r"^[\d.]+\s*[A-Z][A-Z ,&/()-]{3,}?\s+(?=[A-Z][a-z])", "", body)
    # 项目符号处也断开：适应症常写成 "is indicated to: • A • B" 一整行
    body = re.sub(r"\s*•\s*", ". ", body)
    pieces = re.split(r"(?<=[.;:])\s+(?=[A-Z(\[])", body)
    out: List[str] = []
    for piece in pieces:
        piece = piece.strip(" .;:")
        if len(piece) < 15:
            continue
        out.append(piece)
        if len(out) >= limit:
            break
    return out


# --------------------------------------------------------------------------
# 严格可追溯的中文改写
#
# 设计原则（这一段的全部意义所在）：
#   1. 只翻译**整句命中模板**的句子。模板把英文句子拆成有名字的槽位，
#      再用固定的中文框架重排——句子结构由模板保证，不存在"自由发挥"。
#   2. 每个槽位只能填入术语表里已有的中文词；槽位里有术语表覆盖不到的
#      内容，就保留英文原文（不猜、不省略），该句仍然算可追溯。
#   3. 每句输出都带 source_index，指回说明书的第几句原文，
#      渲染层可以直接做"中文 ⇄ 英文"对照。未命中模板的句子**不翻译**。
#   4. 一节里没有任何句子命中模板时，返回空，调用方退回原文引用。
# --------------------------------------------------------------------------

# 名词槽位 → 中文（只覆盖说明书里高频出现的药理学名词与连接词）
ZH_NOUNS: List[Tuple[str, str]] = [
    # 整短语优先，避免"半中半英"
    (r"irreversible inactivation of the enzyme", "该酶的不可逆失活"),
    (r"peripheral glucose uptake and utilization", "外周葡萄糖摄取与利用"),
    (r"acute treatment of myocardial infarction", "心肌梗死的急性期治疗"),
    (r"basal and postprandial plasma glucose", "基础与餐后血糖"),
    (r"day-long plasma insulin response", "全天血浆胰岛素反应"),
    (r"fasting insulin levels", "空腹胰岛素水平"),
    (r"percutaneous coronary intervention", "经皮冠状动脉介入"),
    (r"transient ischemic attack", "短暂性脑缺血发作"),
    (r"chronic coronary artery disease", "慢性冠状动脉疾病"),
    (r"unstable angina pectoris", "不稳定型心绞痛"),
    (r"chronic stable angina", "慢性稳定型心绞痛"),
    (r"hepatic glucose production", "肝糖生成"),
    (r"intestinal absorption of glucose", "肠道葡萄糖吸收"),
    (r"insulin sensitivity", "胰岛素敏感性"),
    (r"insulin secretion", "胰岛素分泌"),
    (r"glucose tolerance", "葡萄糖耐量"),
    (r"glycemic control", "血糖控制"),
    (r"antihyperglycemic agent", "降血糖药"),
    (r"adjunct to diet and exercise", "饮食与运动的辅助治疗"),
    (r"type 2 diabetes mellitus|type 2 diabetes", "2 型糖尿病"),
    (r"myocardial infarction", "心肌梗死"),
    (r"recurrent stroke", "卒中复发"),
    (r"ischemic stroke", "缺血性卒中"),
    (r"rapid onset of action", "快速起效"),
    (r"immediate-release aspirin", "速释阿司匹林"),
    (r"adults and pediatric patients.*", "成人与儿童患者"),
    (r"patients? with a history of .*", "有既往病史的患者"),
    (r"prostaglandin synthesis", "前列腺素合成"),
    (r"platelet aggregation", "血小板聚集"),
    (r"serine residue", "丝氨酸残基"),
    (r"cyclooxygenase-1|\bCOX-1\b", "环氧合酶-1（COX-1）"),
    (r"the enzyme", "该酶"),
    (r"arachidonic acid", "花生四烯酸"),
    (r"thromboxane A2|\bTXA2\b", "血栓素 A2（TXA2）"),
    (r"acetyl group", "乙酰基"),
    (r"rapid relief|fast relief", "快速缓解"),
    (r"\bboth\s+", ""),
    (r"\band\b", "与"),
    (r"\bor before\b", "或"),
    (r"\bor\b", "或"),
    (r"\bdeath\b", "死亡"),
    (r"\bpatients?\b", "患者"),
    (r"\badults\b", "成人"),
    (r"\bchildren\b|pediatric patients", "儿童"),
    (r"\bof the\b", "的"),
    (r"\bof\b", "的"),
    (r"\bthe\b", ""),
]

# 整句模板：(模板 ID, 正则, 中文框架)
# 框架里的 {slot} 会被 _zh_slot 翻译后的内容替换。
# PROPER_NOUN_SLOTS 里的槽位是药品名/商品名，允许保留拉丁字母。
ZH_TEMPLATES: List[Tuple[str, str, str]] = [
    # ---- 机制 ----
    ("M1",
     r"^(?P<subj>.+?)\s+inhibits?\s+(?P<obj>.+?)\s+resulting in\s+(?:inhibition of\s+)?(?P<eff>.+?)"
     r"(?:,?\s+for their lifespan.*)?$",
     "{subj}抑制{obj}，从而抑制{eff}"),
    ("M2",
     r"^(?:The\s+)?(?P<grp>.+?)\s+of\s+(?P<drug>.+?)\s+binds?\s+with\s+(?:a\s+)?(?P<site>.+?)"
     r"\s+of\s+(?P<target>.+?),\s*resulting in\s+(?P<eff>.+)$",
     "{drug}的{grp}与{target}的{site}结合，导致{eff}"),
    ("M3",
     r"^Inhibition of\s+(?P<target>.+?)\s+prevents?\s+(?:the\s+)?conversion of\s+(?P<src>.+?)"
     r"\s+to\s+(?P<dst>.+?)(?:,\s*which is.*)?$",
     "抑制{target}可阻止{src}转化为{dst}"),
    ("M4",
     r"^(?P<drug>.+?)\s+decreases?\s+(?P<a>.+?),\s*decreases?\s+(?P<b>.+?),?"
     r"\s*and\s+improves?\s+(?P<c>.+?)\s+by increasing\s+(?P<d>.+)$",
     "{drug}减少{a}、减少{b}，并通过增加{d}改善{c}"),
    ("M5",
     r"^(?P<drug>.+?)\s+(?:is|are)\s+an?\s+(?P<cls>.+?)\s+(?:which|that)\s+improves?\s+(?P<a>.+?)"
     r"\s+in patients with\s+(?P<b>.+?),\s*lowering\s+(?P<c>.+)$",
     "{drug}是一种{cls}，可改善{b}患者的{a}，同时降低{c}"),
    ("M6",
     r"^With\s+(?P<drug>.+?)\s+therapy,\s*(?P<a>.+?)\s+remains?\s+unchanged\s+while\s+"
     r"(?P<b>.+?)\s+may\s+decrease$",
     "接受{drug}治疗时，{a}保持不变，而{b}可能下降"),
    # ---- 适应症 ----
    ("I1",
     r"^(?P<drug>.+?)\s+(?:is|are)\s+indicated\s+to:?$",
     "{drug}的适应症为"),
    ("I2",
     r"^Reduce the risk of\s+(?P<a>.+?)\s+in patients with\s+(?P<c>.+?)(?:,\s*such as.*)?$",
     "用于有{c}的患者，降低{a}的风险"),
    ("I3",
     r"^(?P<drug>.+?)\s+(?:is|are)\s+indicated as an adjunct to diet and exercise to improve\s+"
     r"(?P<eff>.+?)\s+in\s+(?P<pop>.+?)\s+with\s+(?P<cond>.+)$",
     "{drug}作为饮食与运动的辅助治疗，用于改善{cond}患者的{eff}（适用人群：{pop}）"),
    ("I4",
     r"^Use\s+(?P<fast>.+?),\s*not\s+(?P<drug>.+?)\s+in situations where a rapid onset of action "
     r"is required(?:\s*\(such as\s+(?P<ex>.+?)\))?$",
     "在需要快速起效的情况下（如{ex}），应使用{fast}而不是{drug}"),
]

# 这些槽位是药品名/商品名，允许保留拉丁字母（不做音译，音译就是编造）
PROPER_NOUN_SLOTS = {"drug", "fast", "subj"}


def _build_noun_regex() -> Tuple["re.Pattern[str]", Dict[str, str]]:
    """把所有名词表条目合成**一个**正则，一次替换。

    必须单次替换：如果一条一条替换，"cyclooxygenase-1" 先被换成
    "环氧合酶-1（COX-1）"，随后 "COX-1" 又会命中刚生成的中文里，
    变成"环氧合酶-1（COX-1）(环氧合酶-1（COX-1）)"这种荒谬结果。
    """
    ordered = sorted(ZH_NOUNS, key=lambda pair: -len(pair[0]))
    mapping: Dict[str, str] = {}
    parts: List[str] = []
    for index, (pattern, zh) in enumerate(ordered):
        name = f"n{index}"
        parts.append(f"(?P<{name}>{pattern})")
        mapping[name] = zh
    return re.compile("|".join(parts), re.I), mapping


_NOUN_RE, _NOUN_MAP = _build_noun_regex()

# 中文里这些词后面再跟一串拉丁缩写就是在重复自己：
# "环氧合酶-1（COX-1） (COX-1)" → "环氧合酶-1（COX-1）"
_ZH_DUP_ABBR = re.compile(
    r"([\u4e00-\u9fff][\u4e00-\u9fff0-9\- ]*（[A-Za-z0-9\-]+）)\s*\(?\s*[A-Za-z0-9\-]+\s*\)?")
_ABBR_PAREN = re.compile(r"\([A-Za-z0-9\-]{1,12}\)")


def _apply_nouns(text: str) -> str:
    """一次扫描完成所有术语替换。

    re.sub 会从上次匹配结束处继续扫描，所以替换出来的中文里若含有
    另一个规则能匹配的串，就会被**再替换一次**——必须用一个合并的
    交替正则做单趟替换来避免。
    """
    def repl(match: "re.Match[str]") -> str:
        for name, value in match.groupdict().items():
            if value is not None:
                return _NOUN_MAP[name]
        return match.group(0)
    return _NOUN_RE.sub(repl, text)


def _leftover_latin(chinese: str) -> List[str]:
    """统计中文文本里"没译出来"的拉丁词。

    关键点：中文术语自带的括号缩写（"环氧合酶-1（COX-1）" 里的 COX-1）
    是**标准写法**，不是漏译——必须排除，否则整个术语表都会被判成没译出。
    """
    without_abbr = re.sub(r"（[A-Za-z0-9\-]+）|\([A-Za-z0-9\-]+\)", "", chinese)
    return re.findall(r"[A-Za-z]{3,}", without_abbr)


def _zh_slot(value: str, proper: bool = False) -> Tuple[str, bool]:
    """把一个槽位翻成中文；返回 (文本, 是否完全译出)。

    翻译是"查表替换"，不是自由翻译：表里没有的英文原样保留，
    因此不会引入原文没有的含义。proper=True 的槽位（药品名）
    允许保留拉丁字母——音译药品名等于编造一个不存在的译名。

    顺序很关键：**先剥掉括号/方括号里的拉丁缩写注，再做术语替换**。
    否则 "cyclooxygenase-1 (COX-1)" 会先命中 "cyclooxygenase-1" 变成
    "环氧合酶-1（COX-1） (COX-1)"，原文的括号注留在后面重复一遍。
    """
    text = _squash(value or "")
    if not text:
        return "", True
    # 0. 方括号是药名的同义名说明（"Aspirin [acetylsalicylic acid (ASA)]"），
    #    整段剥掉只留主名；否则去掉缩写注后会留下 "acetylsalicylic acid ]" 这种残骸
    text = _squash(re.sub(r"\[[^\]]*\]", "", text))
    if not text:
        return "", True
    # 1. 先去掉括号注里的纯拉丁缩写（保留中英混排的括号内容）
    stripped = _ABBR_PAREN.sub("", text)
    if re.search(r"[A-Za-z]{3,}", stripped):
        text = stripped
    # 2. 再做术语替换（单趟）
    covered = _apply_nouns(text)
    # 3. 兜底：清掉残留的纯拉丁括号注
    covered = _ABBR_PAREN.sub("", covered)
    covered = _squash(covered).strip("，、 ")
    if proper:
        return covered, bool(covered)
    return covered, not _leftover_latin(covered)


def _rewrite_sentence(sentence: str) -> Optional[Dict[str, Any]]:
    """尝试把一句英文原文改写成中文；命中模板才返回，否则 None。"""
    text = _squash(sentence)
    if not text:
        return None
    for template_id, pattern, frame in ZH_TEMPLATES:
        match = re.match(pattern, text, re.I)
        if not match:
            continue
        slots: Dict[str, str] = {}
        fully = True
        for name, raw in match.groupdict().items():
            if raw is None:
                slots[name] = ""
                continue
            zh, done = _zh_slot(raw, proper=name in PROPER_NOUN_SLOTS)
            slots[name] = zh
            fully = fully and done
        if not fully:
            # 槽位里有术语表覆盖不到的内容：这句话老实保留英文，
            # 因为"半中半英"读起来像翻译事故，不如整句给原文。
            return None
        try:
            zh = frame.format(**slots)
        except (KeyError, IndexError):
            return None
        zh = _squash(zh)
        zh = re.sub(r"[（(]\s*[)）]", "", zh)          # 空槽位留下的空括号
        # 中文两侧不留空格（"空腹胰岛素水平 与 全天…" → "空腹胰岛素水平与全天…"），
        # 但中文与拉丁字母/数字之间保留一个空格，符合排版习惯
        zh = re.sub(r"([\u4e00-\u9fff])\s+([\u4e00-\u9fff])", r"\1\2", zh)
        zh = re.sub(r"([\u4e00-\u9fff（），、])\s+([\u4e00-\u9fff（]|$)", r"\1\2", zh)
        zh = re.sub(r"的的+|，，+|。。+", lambda m: m.group(0)[0], zh)   # 叠字清理
        zh = re.sub(r"\s+", " ", zh).strip("，、 。")
        if not re.search(r"[\u4e00-\u9fff]", zh):
            return None
        return {"zh": zh, "template": template_id}
    return None


def _traceable_zh(sentences: List[str], section_title: str) -> Dict[str, Any]:
    """把一组原句改写成带溯源信息的中文段落。

    返回的每一句都带 source_index / source_en / template，
    未命中模板的句子只保留在 unmatched 里、不进中文正文。
    """
    items: List[Dict[str, Any]] = []
    unmatched: List[Dict[str, Any]] = []
    for index, sentence in enumerate(sentences):
        rewritten = _rewrite_sentence(sentence)
        if rewritten is None:
            unmatched.append({"source_index": index, "source_en": sentence})
            continue
        items.append({
            "zh": rewritten["zh"],
            "template": rewritten["template"],
            "source_index": index,
            "source_en": sentence,
        })
    # "XX的适应症为。" 这种引导句单独成句没有信息量，后面又没接列表，
    # 把它和下一句合成一句，否则读起来像句子被截断了。
    merged: List[Dict[str, Any]] = []
    for item in items:
        if merged and merged[-1]["zh"].endswith(("为", "如下")) and item["template"].startswith("I"):
            # Merge the lead-in with the following indication sentence. Keep
            # BOTH source indices so the console can truthfully say the text
            # came from original sentences #1 and #2, not just #1.
            prev = merged[-1]
            prev["zh"] = prev["zh"] + "：" + item["zh"]
            prev["source_en"] = prev["source_en"] + " " + item["source_en"]
            prev["template"] = prev["template"] + "+" + item["template"]
            prev["source_indices"] = sorted(set(
                list(prev.get("source_indices") or [prev["source_index"]])
                + [item["source_index"]]
            ))
            prev["source_index"] = prev["source_indices"][0]
            continue
        merged.append(item)
    text = "".join(item["zh"] + "。" for item in merged)
    return {
        "text": text,
        "sentences": merged,
        "unmatched": unmatched,
        "coverage": {
            "sentences_total": len(sentences),
            "sentences_rewritten": len(items),
        },
        "section_title": section_title,
        "policy": ("每句 zh 都带 source_index 指回说明书原句，模板 ID 可审计；"
                   "槽位含术语表未覆盖内容时整句不译，未命中模板的句子只留在 unmatched 里，"
                   "绝不新增原文没有的信息"),
    }



# --------------------------------------------------------------------------
# 说明书：DailyMed SPL
# --------------------------------------------------------------------------

def _search_spl(term: str, pagesize: int = 50) -> List[Dict[str, Any]]:
    """按 drug_name 查 SPL 列表。失败返回空表。"""
    url = f"{DAILYMED_SPLS}?drug_name={net.q(term)}&pagesize={pagesize}"
    js = net.get_json(url)
    if not isinstance(js, dict):
        return []
    rows = js.get("data") or []
    return [r for r in rows if isinstance(r, dict) and r.get("setid")]


def _parse_spl_date(text: str) -> str:
    """DailyMed 的 published_date 是 'Nov 26, 2026'，转成 ISO 便于排序。"""
    raw = _squash(text)
    for fmt in ("%b %d, %Y", "%B %d, %Y", "%Y-%m-%d"):
        try:
            return datetime.strptime(raw, fmt).strftime("%Y-%m-%d")
        except ValueError:
            continue
    return raw


def _title_ingredients(title: str) -> str:
    """取标题里括号内的成分串，例如 'ASPIRIN TABLET [X]' → ''。"""
    match = re.search(r"\(([^)]*)\)", title or "")
    return _squash(match.group(1)).upper() if match else ""


def _title_looks_single(title: str) -> bool:
    """标题层面粗判单方：括号里没有逗号/AND 分隔多个成分。"""
    inner = _title_ingredients(title)
    if not inner:
        return True
    parts = [p for p in re.split(r",| and | AND |\+|/", inner) if p.strip()]
    return len(parts) <= 1


def _openfda_batch(setids: List[str]) -> Dict[str, Dict[str, Any]]:
    """用 openFDA 批量解析候选 set_id，拿到 product_type 与是否有机制节。

    这一步只为**排序**服务：一次请求就能把"哪些是处方标签、哪些带机制"
    筛出来，避免把几十份 SPL 全下载一遍（每份 2–4 秒）。有了它，
    带机制节的标签会被排到第一位，串行 early-stop 通常只需抓 1 份。

    openFDA 已知间歇 500／偶尔极慢，所以：
      * 超时压到 OPENFDA_TIMEOUT（比默认 25 s 短），失败就当没有提示；
      * 重试压到 1 次，别在这上面反复等。
    丢掉的只是排序提示，主流程会用"多抓几份"的保守策略补上。
    """
    out: Dict[str, Dict[str, Any]] = {}
    for start in range(0, len(setids), OPENFDA_BATCH):
        chunk = setids[start:start + OPENFDA_BATCH]
        expr = "set_id:(" + "+".join(f'%22{s}%22' for s in chunk) + ")"
        url = f"{OPENFDA_LABEL}?search={expr}&limit=100"
        try:
            js = net.get_json(url, timeout=OPENFDA_TIMEOUT, retries=1)
        except Exception:      # 传输层异常一律吞掉，这只是排序提示
            continue
        if not isinstance(js, dict):
            continue
        for raw in js.get("results") or []:
            sid = raw.get("set_id") or ""
            if not sid:
                continue
            types = [str(t) for t in ((raw.get("openfda") or {}).get("product_type") or [])]
            out[sid] = {
                "product_type": types,
                "prescription": any("PRESCRIPTION" in t.upper() for t in types),
                "has_mechanism": bool(raw.get("mechanism_of_action")),
                "has_indications": bool(raw.get("indications_and_usage")),
            }
    return out


def _openfda_hints(setids: List[str], want_mechanism: bool = True) -> Tuple[Dict[str, Dict[str, Any]], bool]:
    """并发跑 openFDA 预筛，返回 (hints, 是否成功)。

    这一不可省：实测去掉它之后，阿司匹林的 DURLAZA（唯一带机制节的处方标签）
    会从第 1 位跌到第 13 位，前 4 位全是兽药与 OTC 标签，early-stop 直接空手。
    但它也确实是耗时大头（网络差时一批要 8 秒以上），所以三重节流：
      * 候选按"最可能是处方标签"的顺序排队（见 _build_label），命中即停；
      * 一旦已拿到"带机制节"的候选，立刻停止后续批次——排序目标已经达成；
      * 累计耗时超过 OPENFDA_BUDGET 秒也收手。
    实测 aspirin/metformin 通常 1 批（约 5 秒）就能达标。
    """
    setids = [s for s in setids if s]
    if not setids:
        return {}, False
    chunks = [setids[i:i + OPENFDA_BATCH] for i in range(0, len(setids), OPENFDA_BATCH)]
    merged: Dict[str, Dict[str, Any]] = {}
    ok = False
    deadline = time.monotonic() + OPENFDA_BUDGET
    workers = min(len(chunks), OPENFDA_HINT_WORKERS)
    with ThreadPoolExecutor(max_workers=workers) as executor:
        futures = {executor.submit(_openfda_batch, chunk): chunk for chunk in chunks}
        for future in as_completed(futures):
            chunk = futures[future]
            # 已有结果时判断是否值得继续等
            if merged:
                if want_mechanism and any(h.get("has_mechanism") for h in merged.values()):
                    break      # 已经找到带机制节的候选，排序目标达成
                if time.monotonic() > deadline:
                    break      # 预算用完
                if not futures and ok:
                    break
            try:
                part = future.result()
            except Exception:
                continue
            if part:
                ok = True
                merged.update(part)
            if want_mechanism and any(h.get("has_mechanism") for h in merged.values()):
                break          # 第一批就命中，剩下的不用等了
    return merged, ok


def _fetch_spl(candidate: Dict[str, Any], synonyms: List[str]) -> Optional[Dict[str, Any]]:
    """下载并解析一份 SPL，返回打分所需的一切（不含最终决策）。"""
    setid = candidate.get("setid") or ""
    if not setid:
        return None
    xml_text = net.get_text(DAILYMED_XML.format(setid=setid))
    if not xml_text:
        return None
    try:
        root = ET.fromstring(xml_text)
    except ET.ParseError:
        return None

    sections: List[Dict[str, Any]] = []
    _walk_sections(root, 0, sections)
    if not sections:
        return None

    actib = _actib_ingredients(root)
    doc_type = _doc_type(root)
    needles = {s.upper() for s in synonyms if s}
    single = len(actib) == 1
    match_actib = False
    if single:
        name = actib[0]
        match_actib = any(n in name or name in n for n in needles if len(n) >= 4)

    has_mech = any(sec["code"] == "43679-0" or
                   re.search(SECTION_TITLES["mechanism_of_action"], sec["title"], re.I)
                   for sec in sections)
    has_ind = any(sec["code"] == "34067-9" or
                  re.search(SECTION_TITLES["indications"], sec["title"], re.I)
                  for sec in sections)

    # 打分：能拿到机制 >> 人用 >> 单方且成分对得上 > 有适应症
    score = 0
    if has_mech:
        score += 100
    if "HUMAN" in doc_type:
        score += 30
    if "ANIMAL" in doc_type:
        score -= 200
    if single:
        score += 25
    if match_actib:
        score += 40
    if has_ind:
        score += 15
    score += min(len(sections), 80) // 5

    return {
        "setid": setid,
        "title": _squash(candidate.get("title") or ""),
        "published": _parse_spl_date(candidate.get("published_date") or ""),
        "version": candidate.get("spl_version"),
        "doc_type": doc_type,
        "actib": actib,
        "single_ingredient": single,
        "ingredient_matches": match_actib,
        "has_mechanism": has_mech,
        "has_indications": has_ind,
        "sections": sections,
        "score": score,
    }


def _section_key(sec: Dict[str, Any]) -> Optional[str]:
    """把一个 section 归到 9 个标准节名下的哪一个。"""
    code = sec["code"]
    title = sec["title"]
    for key, codes in SECTION_CODES.items():
        if code in codes:
            return key
    for key, pattern in SECTION_TITLES.items():
        if title and re.search(pattern, title, re.I):
            return key
    return None


def _map_sections(spl: Dict[str, Any]) -> Tuple[Dict[str, List[str]], List[Dict[str, Any]], Dict[str, str]]:
    """把遍历到的 section 归到标准节名；返回 (节→文本, 节清单, 节→原标题)。"""
    mapped: Dict[str, List[str]] = {}
    titles: Dict[str, str] = {}
    inventory: List[Dict[str, Any]] = []
    skipped: set = set()          # 已被父节文本覆盖的后代节点，不再重复计入
    for index, sec in enumerate(spl["sections"]):
        inventory.append({
            "code": sec["code"],
            "title": sec["title"],
            "level": sec["level"],
            "chars": len(sec["text"]),
            "text_from_children": sec.get("text_from_children", False),
        })
        key = _section_key(sec)
        if not key:
            continue
        if key not in titles and sec["title"]:
            titles[key] = sec["title"]
        if not sec["text"] or index in skipped:
            continue
        # 父节的正文可能是它子节的拼合（text_from_children）。但**只能**跳过
        # 归到同一个 key 的后代：例如 12 CLINICAL PHARMACOLOGY 的正文包含
        # 12.1 Mechanism of Action，若把全部后代都跳过，机制节就被误吞了。
        if sec.get("text_from_children"):
            bound = sec.get("descendant_end", index + 1)
            skipped.update(child_index for child_index in range(index + 1, bound)
                           if _section_key(spl["sections"][child_index]) == key)
        mapped.setdefault(key, []).append(sec["text"][:SECTION_CHARS])
    return mapped, inventory, titles


def _label_line(spl: Dict[str, Any]) -> Dict[str, Any]:
    """把选中的 SPL 压成 data["label"]。"""
    mapped, inventory, titles = _map_sections(spl)
    return {
        "source": "DailyMed SPL XML",
        "spl_setid": spl["setid"],
        "spl_title": spl["title"],
        "spl_date": spl["published"],
        "spl_version": spl["version"],
        "spl_url": DAILYMED_PAGE.format(setid=spl["setid"]),
        "xml_url": DAILYMED_XML.format(setid=spl["setid"]),
        "doc_type": spl["doc_type"],
        "active_ingredients": spl["actib"],
        "single_ingredient": spl["single_ingredient"],
        "selection_score": spl["score"],
        "sections": dict(mapped),
        "section_titles": {k: v for k, v in titles.items() if k in mapped},
        "sections_available": sorted(mapped),
        "sections_unavailable": [k for k in SECTION_CODES if k not in mapped],
        "sections_scanned": len(inventory),
        "section_inventory": inventory,
    }


def _openfda_label(name: str) -> Optional[Dict[str, Any]]:
    """openFDA 标签兜底。

    这个端点**已知间歇 500**：get_json 返回 None 就直接跳过，绝不能让一次
    500 把整个步骤拖垮。URL 参数手工编码——裸空格会让 urllib 抛
    InvalidURL，而 net.get_json 不捕这个异常，会直接冒到调用方。
    """
    variants = [
        f'openfda.generic_name:"{name}"+AND+openfda.product_type:"HUMAN+PRESCRIPTION+DRUG"',
        f'openfda.generic_name:"{name}"',
    ]
    for expr in variants:
        encoded = expr.replace('"', "%22").replace(" ", "+")
        url = f"{OPENFDA_LABEL}?search={encoded}&limit=1"
        try:
            js = net.get_json(url, timeout=OPENFDA_TIMEOUT, retries=1)
        except Exception:
            return None
        if not isinstance(js, dict):
            continue
        results = js.get("results") or []
        if not results:
            continue
        raw = results[0]
        fields: Dict[str, str] = {}
        for key in ("indications_and_usage", "mechanism_of_action", "warnings",
                    "adverse_reactions", "drug_interactions", "boxed_warning"):
            value = raw.get(key)
            text = _squash("\n".join(value) if isinstance(value, list) else (value or ""))
            if text:
                fields[key] = text[:SECTION_CHARS]
        return {
            "url": url,
            "set_id": raw.get("set_id") or "",
            "effective_time": raw.get("effective_time") or "",
            "product_type": ((raw.get("openfda") or {}).get("product_type") or []),
            "fields": fields,
        }
    return None


def _label_unavailable(step, name: str, terms: List[str]) -> Dict[str, Any]:
    """DailyMed 拿不到时的诚实占位：能拿 openFDA 就标来源，否则标 unavailable。"""
    openfda = _openfda_label(name)
    if openfda:
        step.add_evidence("openFDA 药品标签", openfda["url"], f"set_id={openfda['set_id']}")
        fields = openfda["fields"]
        pairs = {
            "indications": "indications_and_usage",
            "mechanism_of_action": "mechanism_of_action",
            "warnings": "warnings",
            "adverse_reactions": "adverse_reactions",
            "drug_interactions": "drug_interactions",
            "boxed_warning": "boxed_warning",
        }
        sections = {k: [fields[v]] for k, v in pairs.items() if v in fields}
        return {
            "source": "openFDA label（DailyMed 无结果）",
            "spl_setid": openfda["set_id"],
            "spl_title": "",
            "spl_date": openfda["effective_time"],
            "spl_version": None,
            "spl_url": f"https://dailymed.nlm.nih.gov/dailymed/search.cfm?labeltype=all&query={net.q(name)}",
            "xml_url": "",
            "doc_type": ", ".join(openfda["product_type"]),
            "active_ingredients": [],
            "single_ingredient": None,
            "selection_score": 0,
            "sections": sections,
            "section_titles": {},
            "sections_available": sorted(sections),
            "sections_unavailable": [k for k in SECTION_CODES if k not in sections],
            "sections_scanned": 0,
            "section_inventory": [],
            "openfda": openfda,
        }
    return {
        "source": "unavailable",
        "spl_setid": "",
        "spl_title": "",
        "spl_date": "",
        "spl_version": None,
        "spl_url": "",
        "xml_url": "",
        "doc_type": "",
        "active_ingredients": [],
        "single_ingredient": None,
        "selection_score": 0,
        "sections": {},
        "section_titles": {},
        "sections_available": [],
        "sections_unavailable": sorted(SECTION_CODES),
        "sections_scanned": 0,
        "section_inventory": [],
        "searched": terms,
        "error": "DailyMed 与 openFDA 均未取到说明书文本",
    }


def _rank_candidates(candidates: List[Dict[str, Any]], hints: Dict[str, Dict[str, Any]],
                     name: str, synonyms: List[str]) -> List[Dict[str, Any]]:
    """下载之前的排序：先挑最可能有机制节、单方、人用的候选。"""
    needles = [s.upper() for s in [name] + list(synonyms) if s]
    ranked: List[Tuple[int, str, Dict[str, Any]]] = []
    for cand in candidates:
        title = (cand.get("title") or "").upper()
        hint = hints.get(cand.get("setid") or "", {})
        score = 0
        if hint.get("has_mechanism"):
            score += 60
        if hint.get("prescription"):
            score += 25
        if hint.get("has_indications"):
            score += 8
        if _title_looks_single(title):
            score += 20
        if any(n and n in title for n in needles):
            score += 6
        if "ANIMAL" in title or "VETERINARY" in title:
            score -= 120
        ranked.append((score, _parse_spl_date(cand.get("published_date") or ""), cand))
    ranked.sort(key=lambda row: (row[0], row[1], row[2].get("spl_version") or 0), reverse=True)
    return [row[2] for row in ranked]


def _build_label(step, name: str, synonyms: List[str]) -> Tuple[Dict[str, Any], str]:
    """线 A 主流程：并发查 DailyMed → 并发预筛 → 串行 early-stop → openFDA 兜底。

    耗时实测（阿司匹林，改造前 39.8 s）：
      串行查 6 个检索词 21 s → 并发后约 10 s
      串行 4 批 openFDA 预筛 43 s → 并发后约 5 s
      全扫 10 份 SPL 10 s → 带 hints 的 early-stop 通常只抓 1 份，约 3 s
    """
    terms: List[str] = []
    for term in [name] + list(synonyms):
        term = _squash(term or "")
        if not term:
            continue
        if term.lower() in {t.lower() for t in terms}:
            continue
        terms.append(term)
        if len(terms) >= MAX_SEARCH_TERMS:
            break

    # ---- 1. 并发查 DailyMed 检索词（串行要 20 s，并发约 10 s）----
    candidates: Dict[str, Dict[str, Any]] = {}
    hit_by: Dict[str, List[str]] = {}
    with ThreadPoolExecutor(max_workers=min(len(terms), MAX_SEARCH_WORKERS) or 1) as executor:
        for term, rows in zip(terms, executor.map(_search_spl, terms)):
            if not rows:
                continue
            step.add_evidence("DailyMed SPL 检索", f"{DAILYMED_SPLS}?drug_name={net.q(term)}",
                              f"drug_name={term} 命中 {len(rows)} 条")
            for row in rows:
                candidates.setdefault(row["setid"], row)
                hit_by.setdefault(row["setid"], []).append(term)

    if not candidates:
        step.warn(f"DailyMed 未返回任何 SPL（检索词：{', '.join(terms)}）")
        return _label_unavailable(step, name, terms), ""

    # ---- 2. 并发 openFDA 预筛（决定"带机制节的排在前面"）----
    # 先查"被正式化学名命中的"候选：实测阿司匹林的处方标签 DURLAZA 正是
    # 靠 ACETYLSALICYLIC ACID 才被检索到的，优先查它能把预算花在刀刃上。
    pool = sorted(
        candidates.values(),
        key=lambda c: (
            0 if any(t.lower() != name.lower() for t in hit_by.get(c["setid"], [])) else 1,
            _parse_spl_date(c.get("published_date") or ""),
        ),
        reverse=False)
    hints, hints_ok = _openfda_hints([c["setid"] for c in pool])
    if not hints_ok:
        step.warn("openFDA 预筛失败或超预算（该端点已知间歇 500 且偶尔极慢），"
                  "改为按标题启发式排序并多抓几份")
    ordered = _rank_candidates(list(candidates.values()), hints, name, synonyms)

    # ---- 3. 抓 SPL：有预筛提示就串行 early-stop，命中了立刻收手 ----
    parsed: List[Dict[str, Any]] = []
    if hints_ok:
        # hints 里已经标明哪些带机制节，理论上第一份就是；串行抓能省掉
        # 抓剩下 9 份的 7 秒，也让"本次解析 N 份"这条 warn 更准确
        for candidate in ordered[:EARLY_STOP_SPL]:
            info = _fetch_spl(candidate, synonyms)
            if not info:
                continue
            parsed.append(info)
            if info["has_mechanism"]:
                break
        if not parsed:
            step.warn("按预筛顺序抓取的前几份 SPL 全部解析失败，退回批量抓取")
            ordered = ordered[EARLY_STOP_SPL:]
            hints_ok = False
    if not hints_ok:
        # 没有可靠的预筛提示时只能多抓一些、按分数挑
        to_scan = ordered[:MAX_SCAN_SPL]
        with ThreadPoolExecutor(max_workers=POOL) as executor:
            for result in executor.map(lambda c: _fetch_spl(c, synonyms), to_scan):
                if result:
                    parsed.append(result)

    if not parsed:
        step.warn("DailyMed SPL 列表有结果，但全部下载或解析失败")
        return _label_unavailable(step, name, terms), ""

    # 选最优：带上机制节的处方标签优先；同分取更新的
    parsed.sort(key=lambda s: (s["score"], s["published"], s["version"] or 0), reverse=True)
    chosen = parsed[0]
    step.add_evidence("DailyMed SPL 说明书", DAILYMED_XML.format(setid=chosen["setid"]),
                      f"{chosen['title'][:80]}（{chosen['doc_type']}）")

    label = _label_line(chosen)

    if not chosen["single_ingredient"]:
        step.warn(f"检索结果中没有本药单方制剂，已选用复方制剂"
                  f"「{chosen['title'][:60]}」（活性成分：{', '.join(chosen['actib'])[:90]}），"
                  f"其适应症可能包含其他成分的用途")
    elif not chosen["ingredient_matches"]:
        step.warn(f"选中说明书的活性成分「{', '.join(chosen['actib'])}」与检索词不完全一致，请核对")

    # ---- 4. 缺失节的病因归属：区分"该标签本就不含" vs "抓取失败" ----
    if not chosen["has_mechanism"]:
        step.warn("选中的 SPL 没有 12.1 Mechanism of Action 节（OTC 专论标签常见），"
                  "mechanism_of_action 标 unavailable，不用模型记忆补药理")
    if not chosen["has_indications"]:
        step.warn("选中的 SPL 没有适应症节，indications 标 unavailable")
    if len(parsed) > 1:
        with_mech = [s for s in parsed if s["has_mechanism"]]
        step.warn(f"本次解析 {len(parsed)} 份 SPL，其中 {len(with_mech)} 份带机制节；"
                  f"已选分数最高的一份（score={chosen['score']}）")

    # openFDA 兜底：只在 SPL 缺机制/适应症时才值得花一次请求
    need_mech = "mechanism_of_action" not in label["sections"]
    need_ind = "indications" not in label["sections"]
    if need_mech or need_ind:
        openfda = _openfda_label(name)
        if openfda:
            label["openfda"] = openfda
            step.add_evidence("openFDA 药品标签", openfda["url"], f"set_id={openfda['set_id']}")
            fields = openfda["fields"]
            if need_mech and "mechanism_of_action" in fields:
                label["sections"]["mechanism_of_action"] = [fields["mechanism_of_action"]]
                label["mechanism_source"] = "openFDA label"
            if need_ind and "indications_and_usage" in fields:
                label["sections"]["indications"] = [fields["indications_and_usage"]]
                label["indication_source"] = "openFDA label"
            label["sections_available"] = sorted(label["sections"])
            label["sections_unavailable"] = [k for k in SECTION_CODES if k not in label["sections"]]
    _annotate_missing(label, chosen)

    return label, chosen["setid"]


def _annotate_missing(label: Dict[str, Any], chosen: Dict[str, Any]) -> None:
    """给每个缺失节标注原因，避免渲染层把"本来就没有"显示成"数据源失败"。

    DURLAZA 这类标签确实没有黑框警告——这是**文档属性**，不是抓取失败。
    渲染层要能区分这两种情况，否则用户会以为解析器坏了。
    """
    scanned = label.get("sections_scanned") or 0
    inventory = label.get("section_inventory") or []
    reasons: Dict[str, Dict[str, str]] = {}
    for key in label.get("sections_unavailable") or []:
        codes = SECTION_CODES.get(key, set())
        pattern = SECTION_TITLES.get(key, r"$^")
        seen_heading = any(
            (sec.get("code") in codes) or
            (sec.get("title") and re.search(pattern, sec["title"], re.I))
            for sec in inventory)
        if seen_heading:
            # 节标题在树里但没正文：这是空节，不是抓取失败
            reasons[key] = {
                "status": "empty_section",
                "note": f"该标签含「{key}」节标题但正文为空",
            }
        elif scanned:
            reasons[key] = {
                "status": "not_in_label",
                "note": f"该标签（{label.get('spl_setid', '')[:8]}…）本身不含这一节"
                        f"——这是文档属性，不是抓取失败",
            }
        else:
            reasons[key] = {
                "status": "fetch_failed",
                "note": "说明书未能解析，无法判断该节是否存在",
            }
    label["missing_reasons"] = reasons
    # 明确一个机器可读的口径，供 M5 决定要不要显示"缺失"红标
    label["missing_is_document_property"] = all(
        meta["status"] == "not_in_label" for meta in reasons.values()) if reasons else True


# --------------------------------------------------------------------------
# 线 B：类似药物
# --------------------------------------------------------------------------

def _strip_salt(mol):
    """取最大片段，去掉钠/盐酸/水合物这类反离子——否则"类似药"全是本药的盐。"""
    try:
        from rdkit import Chem
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        if not frags:
            return None
        return max(frags, key=lambda f: f.GetNumHeavyAtoms())
    except Exception:
        return None


def _canon(mol) -> str:
    try:
        from rdkit import Chem
        return Chem.MolToSmiles(mol)
    except Exception:
        return ""


def _fetch_props(cids: List[int]) -> List[Dict[str, Any]]:
    """批量取 PubChem 属性。一次最多 100 个 CID，失败返回空表。"""
    out: List[Dict[str, Any]] = []
    for start in range(0, len(cids), MAX_PROPS_PER_CALL):
        chunk = cids[start:start + MAX_PROPS_PER_CALL]
        if not chunk:
            continue
        url = PUBCHEM_PROPS.format(cids=",".join(str(c) for c in chunk))
        js = net.get_json(url)
        if not isinstance(js, dict):
            continue
        rows = (js.get("PropertyTable") or {}).get("Properties") or []
        out.extend([r for r in rows if isinstance(r, dict)])
    return out


def _similar_neighbors(cid: int, parent_mol) -> Tuple[List[Dict[str, Any]], List[str]]:
    """PubChem 相似搜索 + RDKit 复核。

    阈值从高往低走一遍，不在攒够 12 个时就停：PubChem 的阈值 99 只给出
    同位素标记物、盐、和一堆没有药名的合成类似物，真正"同类的已知药物"
    （阿司匹林的沙洛沙宗、三氟柳）相似度落在 0.5–0.6，只有走到 85 才囊括进来。

    四轮阈值彼此独立，所以并发去查：串行要 12 秒，并发约 4 秒。
    """
    def fetch_round(threshold: int) -> Tuple[int, List[Dict[str, Any]], Optional[str]]:
        url = PUBCHEM_SIMILAR.format(cid=cid, threshold=threshold, max_records=MAX_PROPS_PER_CALL)
        js = net.get_json(url)
        if not isinstance(js, dict):
            return threshold, [], None
        ids = [int(c) for c in (js.get("IdentifierList") or {}).get("CID") or []
               if str(c).isdigit() and int(c) != cid]
        if not ids:
            return threshold, [], None
        return threshold, _fetch_props(ids), url

    rounds: List[Tuple[int, List[Dict[str, Any]], Optional[str]]] = []
    with ThreadPoolExecutor(max_workers=len(THRESHOLD_LADDER)) as executor:
        for row in executor.map(fetch_round, THRESHOLD_LADDER):
            rounds.append(row)

    kept: Dict[str, Dict[str, Any]] = {}
    urls: List[str] = []
    for threshold, props, url in rounds:
        if url:
            urls.append(url)
        for prop in props:
            raw = (prop.get("ConnectivitySMILES") or prop.get("IsomericSMILES")
                   or prop.get("SMILES") or "")
            mol = D.parse_smiles(raw)
            if mol is None:
                continue
            body = _strip_salt(mol)
            if body is None:
                continue
            canon = _canon(body)
            if not canon or canon in kept:
                continue
            similarity = D.tanimoto(parent_mol, body)
            if similarity is None or similarity < MIN_TANIMOTO:
                continue        # fastsimilarity 给了但 RDKit 不认，丢弃
            # InChIKey 必须按**去盐后的结构**重新算：报告的 SMILES、骨架、基团差
            # 全是在 body 上算的，如果这里改用 PubChem 整条记录的 InChIKey，
            # ChEMBL 就会查错分子（例如阿洛普林去盐后就是阿司匹林本身，
            # 用整条记录的 key 反而查不到任何药）。
            _, body_key = D.to_inchi(body)
            kept[canon] = {
                "cid": int(prop.get("CID") or 0),
                "name": _squash(prop.get("Title") or "") or f"CID {prop.get('CID')}",
                "smiles": _squash(prop.get("ConnectivitySMILES") or ""),
                "mw": _to_float(prop.get("MolecularWeight")),
                "inchikey": body_key or (prop.get("InChIKey") or ""),
                "pubchem_inchikey": prop.get("InChIKey") or "",
                "similarity": float(similarity),
                "scaffold": D.scaffold(body),
                "scaffold_shared": False,
                "shared_groups": [],
                "shared_targets": [],
                "shared_target_names": [],
                "atc": [],
                "chembl_id": "",
                "note": "",
                "tier": "",
                "threshold": threshold,
                "_mol": body,
            }
    rows = sorted(kept.values(), key=lambda r: -r["similarity"])
    return rows[:SIMILAR_POOL], urls


def _to_float(value: Any) -> Optional[float]:
    try:
        return round(float(value), 2)
    except (TypeError, ValueError):
        return None


def _to_int(value: Any) -> Optional[int]:
    try:
        return int(str(value).strip())
    except (TypeError, ValueError):
        return None


def _feature_counts(mol) -> Dict[str, int]:
    """数一遍可计算的特征基团，用于"它比本药多/少什么"。"""
    counts: Dict[str, int] = {}
    if mol is None:
        return counts
    try:
        from rdkit import Chem
        for label, smarts in FEATURES:
            pattern = Chem.MolFromSmarts(smarts)
            if pattern is None:
                continue
            matches = mol.GetSubstructMatches(pattern, uniquify=True)
            if matches:
                counts[label] = len(matches)
    except Exception:
        return counts
    return counts


def _diff_features(mine: Dict[str, int], theirs: Dict[str, int]) -> List[str]:
    """列出相对本药多/少了哪些基团。"""
    out: List[str] = []
    for label in sorted(set(mine) | set(theirs)):
        a, b = mine.get(label, 0), theirs.get(label, 0)
        if a == b:
            continue
        out.append(f"多 {b - a}×{label}" if b > a else f"少 {a - b}×{label}")
    return out


def _scaffold_relation(parent_mol, parent_scaf: str, row: Dict[str, Any]) -> str:
    """判断共同骨架。药无环时 Murcko 骨架是空串，得退回 MCS 才有意义。"""
    other = row.get("_mol")
    other_scaf = row.get("scaffold") or ""
    if parent_scaf and other_scaf and parent_scaf == other_scaf:
        return f"与本药相同 Murcko 骨架（{parent_scaf}）"
    if not parent_scaf and not other_scaf and other is not None and parent_mol is not None:
        _, atoms = D.mcs_smiles([parent_mol, other])
        if atoms >= 4:
            return f"同为开链骨架，最大共同子结构 {atoms} 原子"
        return f"骨架不同（共同子结构仅 {atoms} 原子）"
    return "骨架不同"


def _chembl_molecules_batch(inchikeys: List[str]) -> Dict[str, Dict[str, Any]]:
    """按 InChIKey 批量查 ChEMBL 分子记录。

    ChEMBL 单次请求约 5 秒，逐条查 12 个就是 60 秒——所以这里必须走
    ``__in`` 批量，一次拿完。失败就退回空表，绝不阻塞整步。
    """
    keys = [k for k in dict.fromkeys(inchikeys) if k]
    out: Dict[str, Dict[str, Any]] = {}
    for start in range(0, len(keys), 20):
        chunk = keys[start:start + 20]
        url = (f"{CHEMBL_MOLECULE}?molecule_structures__standard_inchi_key__in="
               f"{net.q(','.join(chunk))}&limit=50")
        js = net.get_json(url)
        if not isinstance(js, dict):
            continue
        for raw in js.get("molecules") or []:
            structures = raw.get("molecule_structures") or {}
            key = (structures.get("standard_inchi_key") or "").strip()
            if not key:
                continue
            out[key] = {
                "chembl_id": raw.get("molecule_chembl_id") or "",
                "pref_name": _squash(raw.get("pref_name") or ""),
                "max_phase": _to_float(raw.get("max_phase")),
                "atc": list(raw.get("atc_classifications") or []),
            }
    return out


def _chembl_mechanisms_batch(chembl_ids: List[str]) -> Dict[str, List[Dict[str, Any]]]:
    """批量查 ChEMBL 机制记录，按 molecule_chembl_id 归组。"""
    ids = [i for i in dict.fromkeys(chembl_ids) if i]
    out: Dict[str, List[Dict[str, Any]]] = {}
    for start in range(0, len(ids), 20):
        chunk = ids[start:start + 20]
        url = f"{CHEMBL_MECHANISM}?molecule_chembl_id__in={net.q(','.join(chunk))}&limit=200"
        js = net.get_json(url)
        if not isinstance(js, dict):
            continue
        for raw in js.get("mechanisms") or []:
            cid = raw.get("molecule_chembl_id") or ""
            if not cid:
                continue
            out.setdefault(cid, []).append({
                "mechanism": _squash(raw.get("mechanism_of_action") or ""),
                "target": raw.get("target_chembl_id") or "",
                "action_type": _squash(raw.get("action_type") or ""),
            })
    return out


class _LockedStep:
    """给并发阶段的 StepResult 加锁的薄代理。

    说明书、ATC、ChEMBL 三条线现在并发跑，它们都会往同一个 StepResult
    里 add_evidence / warn。list.append 本身是原子的，但"读-改-写"
    （例如去重后再 append）不是，而且 evidence 顺序会随调度漂移，
    影响产物可复现性。包一层锁，代价可忽略。
    """

    def __init__(self, step: Any) -> None:
        self._step = step
        self._lock = threading.Lock()

    def add_evidence(self, *args: Any, **kwargs: Any) -> Any:
        with self._lock:
            return self._step.add_evidence(*args, **kwargs)

    def warn(self, message: str) -> None:
        with self._lock:
            self._step.warn(message)

    def fail(self, message: str) -> None:
        with self._lock:
            self._step.fail(message)

    def __getattr__(self, item: str) -> Any:
        return getattr(self._step, item)


def _target_names(target_ids: List[str]) -> Dict[str, str]:
    """批量把 target_chembl_id 翻成可读名字。"""
    ids = sorted({t for t in target_ids if t})
    out: Dict[str, str] = {}
    if not ids:
        return out
    url = f"{CHEMBL_TARGET}?target_chembl_id__in={net.q(','.join(ids))}&limit=100"
    js = net.get_json(url)
    if not isinstance(js, dict):
        return out
    for raw in js.get("targets") or []:
        tid = raw.get("target_chembl_id") or ""
        if tid:
            out[tid] = _squash(raw.get("pref_name") or "")
    return out


def _chembl_bundle(inchikeys: List[str], chembl_ids: List[str]) -> Dict[str, Any]:
    """一次性拿完整条 ChEMBL 链：分子记录 → 机制记录 → 靶点名字。

    ChEMBL 每次请求约 5 秒，而这条链在改造前被拆成 5 处各自调用
    （父分子、父机制、类似药分子、类似药机制、靶点名），光是重复往返
    就要 25 秒以上。这里合并成 3 次请求（分子、机制、靶点），
    三个请求里"机制"依赖"分子"，所以用两段串行、段内并发。

    返回 {"molecules": {inchikey: {...}}, "mechanisms": {chembl_id: [...]},
          "targets": {target_chembl_id: name}}
    """
    keys = [k for k in dict.fromkeys(inchikeys) if k]
    ids = [i for i in dict.fromkeys(chembl_ids) if i]
    molecules: Dict[str, Dict[str, Any]] = {}
    mechanisms: Dict[str, List[Dict[str, Any]]] = {}

    # 第一段：分子记录与已知 chembl_id 的机制可以并发
    def fetch_molecules() -> Dict[str, Dict[str, Any]]:
        return _chembl_molecules_batch(keys) if keys else {}

    def fetch_known_mechanisms() -> Dict[str, List[Dict[str, Any]]]:
        return _chembl_mechanisms_batch(ids) if ids else {}

    with ThreadPoolExecutor(max_workers=2) as executor:
        molecule_future = executor.submit(fetch_molecules)
        mechanism_future = executor.submit(fetch_known_mechanisms)
        molecules = molecule_future.result() or {}
        mechanisms = mechanism_future.result() or {}

    # 第二段：用刚拿到的 chembl_id 补机制（只查还没查过的）
    discovered = [m["chembl_id"] for m in molecules.values()
                  if m.get("chembl_id") and m["chembl_id"] not in mechanisms]
    if discovered:
        for cid, rows in _chembl_mechanisms_batch(discovered).items():
            mechanisms.setdefault(cid, rows)

    # 第三段：靶点名字
    all_targets = sorted({m["target"] for rows in mechanisms.values()
                          for m in rows if m.get("target")})
    targets = _target_names(all_targets) if all_targets else {}
    return {"molecules": molecules, "mechanisms": mechanisms, "targets": targets}


def _tier(similarity: float) -> str:
    """三档：>0.85 高度相似 / 0.7–0.85 同类 / 0.55–0.7 有共同骨架。"""
    if similarity > 0.85:
        return "高度相似"
    if similarity >= 0.7:
        return "同类"
    if similarity >= 0.55:
        return "有共同骨架"
    return "弱相关"


# 药物状态分级：把"结构相似"和"是同类已上市药"分开。
# PubChem 的相似邻居里混着大量合成中间体、代谢物、同位素标记物，
# 它们结构上确实像，但对"还有哪些同类药"这个问题毫无回答价值。
# 判据只用可核实的外部记录，不靠名字猜。
DRUG_STATUS_APPROVED = "approved"              # 有 ChEMBL 记录且已上市（max_phase 4）
DRUG_STATUS_INVESTIGATIONAL = "investigational"  # 有 ChEMBL 记录但在临床前/临床阶段
DRUG_STATUS_NO_DRUG_RECORD = "no_drug_record"  # ChEMBL 无记录：中间体/代谢物/试剂


def _drug_status(row: Dict[str, Any], same_as_parent: bool) -> Tuple[str, str]:
    """判定这条邻居是"已上市药 / 在研化合物 / 无药物记录"，并给一句中文说明。

    判据（全部来自本轮真实抓到的字段）：
      * ChEMBL 有 molecule 记录 → 是"被当作药物研究过的分子"
      * max_phase == 4 → 已上市（FDA/EMA 批准口径）
      * 有 ATC 分类 → 世界卫生组织已给它归类，必定是上市药
      * 以上都没有 → no_drug_record（多为合成中间体/代谢物）
    去盐后与本药同一结构时单独说明：那不是"另一个类似药"，是本药的盐/衍生物。
    """
    has_chembl = bool(row.get("chembl_id"))
    atc = row.get("atc") or []
    phase = row.get("max_phase")
    if same_as_parent:
        return DRUG_STATUS_APPROVED if (phase is not None and phase >= 4) else DRUG_STATUS_NO_DRUG_RECORD, \
               "去盐后与本药同一结构（本药的盐/衍生物形式，不是独立药物）"
    if has_chembl or atc:
        if (phase is not None and phase >= 4) or atc:
            return DRUG_STATUS_APPROVED, "已上市（ChEMBL 有记录且已进入上市阶段/有 ATC 分类）"
        return DRUG_STATUS_INVESTIGATIONAL, f"在研化合物（ChEMBL 有记录，最高临床阶段 {phase if phase is not None else '未标注'}）"
    return DRUG_STATUS_NO_DRUG_RECORD, "无药物记录（PubChem 结构邻居，多为合成中间体/代谢物/试剂）"


def _similar_candidates(record: Dict[str, Any], parent_mol) -> List[Dict[str, Any]]:
    """只做 PubChem 邻居抓取与 RDKit 复核，不发任何 ChEMBL 请求。

    拆出来是为了让"抓邻居"和"查本药 ChEMBL 记录"能并发——两者互不依赖。
    """
    cid = _to_int(record.get("cid"))
    if cid is None or parent_mol is None:
        return []
    rows, _ = _similar_neighbors(cid, parent_mol)
    return rows


def _build_similar(step, record: Dict[str, Any], parent_targets: List[str],
                   bundle: Optional[Dict[str, Any]] = None,
                   parent_mol=None,
                   neighbor_rows: Optional[List[Dict[str, Any]]] = None
                   ) -> Tuple[List[Dict[str, Any]], Dict[str, Any]]:
    """线 B 主流程：邻居已就绪 → 深度补全 → 分档排序。

    bundle 与 neighbor_rows 都由调用方一次取好，这里不再发网络请求
    （除了抓邻居时的 evidence URL 记录），避免 ChEMBL/PubChem 重复往返。
    """
    cid = _to_int(record.get("cid"))
    parent_mol = parent_mol or _parent_mol(record)
    if cid is None or parent_mol is None:
        step.warn("缺少 CID 或 SMILES，无法做类似药物检索")
        return [], {"counts": {}, "named_drugs": []}

    if neighbor_rows is None:
        neighbor_rows = _similar_candidates(record, parent_mol)
    rows = neighbor_rows
    if not rows:
        step.warn(f"PubChem 相似搜索没有返回可复核的邻居（RDKit tanimoto ≥ {MIN_TANIMOTO}）")
        return [], {"counts": {}, "named_drugs": []}
    step.add_evidence("PubChem 结构相似搜索",
                      PUBCHEM_SIMILAR.format(cid=cid, threshold=THRESHOLD_LADDER[-1],
                                             max_records=MAX_PROPS_PER_CALL),
                      f"fastsimilarity_2d cid={cid}，{len(THRESHOLD_LADDER)} 档阈值并发复核；"
                      f"RDKit ECFP4 复核 ≥ {MIN_TANIMOTO}")

    parent_scaf = D.scaffold(parent_mol)
    mine = _feature_counts(parent_mol)
    deep = rows[:SIMILAR_DEEP]
    tail = rows[SIMILAR_DEEP:]

    bundle = bundle or {}
    molecule_map: Dict[str, Dict[str, Any]] = bundle.get("molecules") or {}
    mech_map: Dict[str, List[Dict[str, Any]]] = bundle.get("mechanisms") or {}
    target_name_map: Dict[str, str] = bundle.get("targets") or {}
    if molecule_map:
        step.add_evidence("ChEMBL 分子记录（批量）",
                          f"{CHEMBL_MOLECULE}?molecule_structures__standard_inchi_key__in=…",
                          f"命中 {len(molecule_map)}/{len(deep)} 个类似药")
    if mech_map:
        step.add_evidence("ChEMBL 机制记录（批量）",
                          f"{CHEMBL_MECHANISM}?molecule_chembl_id__in=…",
                          f"命中 {len(mech_map)} 个类似药的机制")

    shared_all: List[str] = []
    for row in deep:
        relation = _scaffold_relation(parent_mol, parent_scaf, row)
        row["scaffold_shared"] = relation.startswith(("与本药相同", "同为开链"))
        molecule = molecule_map.get(row["inchikey"] or "")
        mechanisms: List[Dict[str, Any]] = []
        if molecule:
            row["chembl_id"] = molecule["chembl_id"]
            row["max_phase"] = molecule["max_phase"]
            row["atc"] = molecule["atc"]
            if molecule["pref_name"]:
                row["chembl_name"] = molecule["pref_name"]
            mechanisms = [m for m in mech_map.get(molecule["chembl_id"], []) if m["mechanism"]]
        row["mechanisms"] = mechanisms

        shared = sorted({m["target"] for m in mechanisms if m["target"]} & set(parent_targets))
        row["shared_targets"] = shared
        shared_all.extend(shared)

        other = row.get("_mol")
        diff = _diff_features(mine, _feature_counts(other) if other is not None else {})
        row["shared_groups"] = diff

        same_as_parent = row["similarity"] >= 0.999
        status, status_note = _drug_status(row, same_as_parent)
        row["drug_status"] = status
        row["drug_status_note"] = status_note
        # 有药物记录 = 值得在"同类药物"里看待；否则只是结构邻居
        row["is_named_drug"] = status in (DRUG_STATUS_APPROVED, DRUG_STATUS_INVESTIGATIONAL)

        # 「它和本药什么关系」——只用可核实的成分拼，不猜
        link: List[str] = []
        if row.get("chembl_name"):
            phase = row.get("max_phase")
            if phase is not None and phase >= 4:
                link.append(f"已上市药物 {row['chembl_name']}")
            elif phase is not None and phase > 0:
                link.append(f"{row['chembl_name']}（临床 {phase:g} 期）")
            else:
                link.append(row["chembl_name"])
        link.append(relation)
        if shared:
            link.append(f"与本药共享靶点 {len(shared)} 个")
        elif parent_targets:
            link.append("靶点与本药不重叠")
        if diff:
            link.append("；".join(diff[:3]))
        if status == DRUG_STATUS_NO_DRUG_RECORD:
            link.append("ChEMBL 无药物记录，属结构邻居")
        row["note"] = "，".join(part for part in link if part)

    names = target_name_map
    for row in deep:
        row["shared_target_names"] = [names.get(t, t) for t in row["shared_targets"]]
        row["tier"] = _tier(row["similarity"])
        row["deep"] = True
    for row in tail:
        row["tier"] = _tier(row["similarity"])
        row["deep"] = False
        row["drug_status"] = DRUG_STATUS_NO_DRUG_RECORD
        row["drug_status_note"] = "未做深度补全，未核实药物记录"
        row["is_named_drug"] = False
        row["note"] = "未做深度补全（超出 12 个上限），仅结构相似"

    result = sorted(deep + tail, key=lambda r: -r["similarity"])
    for row in result:
        row.pop("_mol", None)

    approved = [r for r in result if r.get("drug_status") == DRUG_STATUS_APPROVED]
    investigational = [r for r in result if r.get("drug_status") == DRUG_STATUS_INVESTIGATIONAL]
    if approved:
        step.add_evidence("类似药药物状态（ChEMBL）",
                          f"{CHEMBL_MOLECULE}?molecule_structures__standard_inchi_key__in=…",
                          f"已上市 {len(approved)} 个、在研 {len(investigational)} 个、"
                          f"无药物记录 {len(result) - len(approved) - len(investigational)} 个")
    else:
        step.warn(f"结构邻居里没有已上市药物（在研 {len(investigational)} 个，"
                  f"其余 {len(result) - len(investigational)} 个无药物记录）；"
                  f"这些是结构相似物而非同类药，展示时应区分")

    result_meta = {
        "counts": {
            DRUG_STATUS_APPROVED: len(approved),
            DRUG_STATUS_INVESTIGATIONAL: len(investigational),
            DRUG_STATUS_NO_DRUG_RECORD: len(result) - len(approved) - len(investigational),
        },
        "named_drugs": [
            {"cid": r["cid"], "name": r.get("chembl_name") or r["name"],
             "similarity": r["similarity"], "drug_status": r["drug_status"],
             "max_phase": r.get("max_phase")}
            for r in result if r.get("is_named_drug")
        ],
    }
    return result, result_meta


def _parent_mol(record: Dict[str, Any]):
    """从记录里拿本药分子：优先 SMILES，其次 InChI。"""
    mol = D.parse_smiles(record.get("smiles") or record.get("isomeric_smiles") or "")
    if mol is None:
        mol = D.parse_inchi(record.get("inchi") or "")
    return mol


# --------------------------------------------------------------------------
# 线 C：ATC
# --------------------------------------------------------------------------

def _atc_level(code: str) -> Dict[str, Any]:
    """按代码长度判层级，不硬编码具体代码。"""
    text = (code or "").strip().upper()
    level, level_name = ATC_LEVEL_BY_LEN.get(len(text), (0, "无法判定层级"))
    return {"code": text, "code_length": len(text), "level": level, "level_name": level_name}


def _chembl_atc_rows(codes: List[str]) -> Dict[str, Dict[str, Any]]:
    """用 ChEMBL 的 atc_class 拿每个 5 级代码各级的官方描述。"""
    wanted = sorted({c for c in codes if c})
    if not wanted:
        return {}
    url = f"{CHEMBL_ATC}?level5__in={net.q(','.join(wanted))}&limit=50"
    js = net.get_json(url)
    if not isinstance(js, dict):
        return {}
    out: Dict[str, Dict[str, Any]] = {}
    for raw in js.get("atc") or []:
        level5 = (raw.get("level5") or "").strip().upper()
        if not level5:
            continue
        out[level5] = {
            "who_name": _squash(raw.get("who_name") or ""),
            "chain": [
                {"code": (raw.get("level1") or "").upper(),
                 "name": _squash(raw.get("level1_description") or "")},
                {"code": (raw.get("level2") or "").upper(),
                 "name": _squash(raw.get("level2_description") or "")},
                {"code": (raw.get("level3") or "").upper(),
                 "name": _squash(raw.get("level3_description") or "")},
                {"code": (raw.get("level4") or "").upper(),
                 "name": _squash(raw.get("level4_description") or "")},
                {"code": level5, "name": _squash(raw.get("who_name") or "")},
            ],
        }
    return out


def _rxnorm_atc(name: str) -> Tuple[List[Dict[str, str]], str]:
    """RxNorm rxclass 的 ATC 分类，用来补 ChEMBL 没覆盖的代码。"""
    url = f"{RXNORM_RXCLASS}?drugName={net.q(name)}&relaSource=ATC"
    js = net.get_json(url)
    if not isinstance(js, dict):
        return [], ""
    rows = (js.get("rxclassDrugInfoList") or {}).get("rxclassDrugInfo") or []
    seen: Dict[str, Dict[str, str]] = {}
    for raw in rows:
        item = raw.get("rxclassMinConceptItem") or {}
        code = (item.get("classId") or "").strip().upper()
        if not code or code in seen:
            continue
        seen[code] = {"code": code, "meaning": _squash(item.get("className") or "")}
    return list(seen.values()), url


def _build_atc(step, record: Dict[str, Any], name: str,
               self_molecule: Optional[Dict[str, Any]] = None) -> List[Dict[str, Any]]:
    """线 C 主流程：ChEMBL（能到化学物质级）+ RxNorm（补其余代码）。

    self_molecule 由调用方先取好（run() 里已经查过 ChEMBL 分子记录），
    避免同一个 inchikey 在这里再往返一次（ChEMBL 单次约 5 秒）。
    """
    codes: List[str] = list(record.get("atc") or [])
    inchikey = record.get("inchikey") or ""
    if not inchikey:
        _, inchikey = D.to_inchi(_parent_mol(record))
        if inchikey:
            record["inchikey"] = inchikey
    if not codes and inchikey:
        molecule = self_molecule
        if molecule is None:
            molecule = _chembl_molecules_batch([inchikey]).get(inchikey)
        if molecule:
            codes.extend(molecule["atc"])
            if not record.get("chembl_id"):
                record["chembl_id"] = molecule["chembl_id"]
            step.add_evidence(
                "ChEMBL 分子记录",
                f"{CHEMBL_MOLECULE}?molecule_structures__standard_inchi_key={net.q(inchikey)}",
                f"{molecule['chembl_id']} {molecule['pref_name']}")

    rxnorm_rows, rxnorm_url = _rxnorm_atc(name)
    if rxnorm_rows:
        step.add_evidence("RxNorm ATC 分类", rxnorm_url,
                          f"drugName={name} 命中 {len(rxnorm_rows)} 个 ATC 类")
        codes.extend(row["code"] for row in rxnorm_rows)

    codes = [c for c in dict.fromkeys(c.strip().upper() for c in codes if c)]
    if not codes:
        step.warn("没有拿到任何 ATC 代码（ChEMBL 与 RxNorm 均无结果）")
        return []

    meanings = _chembl_atc_rows(codes)
    if meanings:
        step.add_evidence("ChEMBL ATC 分类表",
                          f"{CHEMBL_ATC}?level5__in={net.q(','.join(codes))}",
                          f"取到 {len(meanings)} 个代码的各级描述")
    rxnorm_meaning = {row["code"]: row["meaning"] for row in rxnorm_rows}

    out: List[Dict[str, Any]] = []
    emitted: set = set()

    def emit(code: str, meaning: str, source: str, who_name: str = "") -> None:
        if not code or code in emitted:
            return
        emitted.add(code)
        info = _atc_level(code)
        # 复方代码单列：N02BA51 / N02AJ 这类是"某某的复方制剂"，
        # 拿它当本药的分类会说偏，所以标出来供展示层过滤。
        label_text = f"{meaning} {who_name}".lower()
        out.append({
            "code": info["code"],
            "code_length": info["code_length"],
            "level": info["level"],
            "level_name": info["level_name"],
            "meaning": _squash(meaning),
            "who_name": who_name,
            "combination": bool(re.search(r"combination", label_text)),
            "source": source,
        })

    # 有完整 ATC 树的代码：把 1–5 级整条链都吐出来，这样层级关系可核对
    for code in codes:
        row = meanings.get(code)
        if row:
            for node in row["chain"]:
                emit(node["code"], node["name"], "ChEMBL atc_class",
                     node["name"] if node["code"] == code else "")
        else:
            emit(code, rxnorm_meaning.get(code, ""), "RxNorm rxclass")
    out.sort(key=lambda r: (r["code_length"], r["code"]))
    return out


# --------------------------------------------------------------------------
# 摘要与关键词
# --------------------------------------------------------------------------

def _first(sections: Dict[str, List[str]], key: str) -> str:
    values = sections.get(key) or []
    return values[0] if values else ""


def _function_summary(label: Dict[str, Any], atc: List[Dict[str, Any]]) -> str:
    """功能摘要：只呈现说明书适应症原文 + ATC 归类，不补任何药理记忆。"""
    parts: List[str] = []
    indications = _first(label.get("sections") or {}, "indications")
    title = (label.get("section_titles") or {}).get("indications") or "适应症"
    if indications:
        bullets = [line.lstrip("• ").strip() for line in indications.split("\n") if line.strip()]
        bullets = [b for b in bullets if len(b) > 15][:2] or [indications]
        quoted = "；".join(_quote_with_terms(b, 240) for b in bullets)
        parts.append(f"说明书「{title}」原文：{quoted}")
    else:
        parts.append("说明书未提供适应症文本，见 M4 知识图谱推断")

    # 取最具体的化学主类（第 4 级）说明它归在哪一类，这是分类学事实。
    # 复方代码（N02AJ 阿片类复方、A01AD 局部口腔用药）必须排除：
    # 把一个单纯阿司匹林描述成"与阿片类药物的复方"是明确的误导。
    primary = [row for row in atc if not row["combination"]]
    subgroups = [row for row in primary if row["level"] == 4 and row["meaning"]]
    if subgroups:
        chain = "、".join(f"{row['code']} {row['meaning']}" for row in subgroups[:4])
        parts.append(f"ATC 化学主类：{chain}")
    elif primary:
        parts.append(f"ATC 代码：{'、'.join(row['code'] for row in primary[:4])}")

    if label.get("spl_url"):
        parts.append(f"说明书页面 {label['spl_url']}")
    return "。".join(part.rstrip("。") for part in parts if part) + "。"


def _zh_function(label: Dict[str, Any], atc: List[Dict[str, Any]]) -> Dict[str, Any]:
    """功能部分的可追溯中文改写（适应症部分）。"""
    indications = _first(label.get("sections") or {}, "indications")
    title = (label.get("section_titles") or {}).get("indications") or "适应症"
    sentences = _split_sentences(indications, limit=4)
    result = _traceable_zh(sentences, title)
    if not result["text"]:
        primary = [row for row in atc if not row["combination"] and row["level"] == 4 and row["meaning"]]
        if primary:
            result["text"] = "ATC 归类：" + "；".join(
                f"{row['code']} 属{row['meaning']}" for row in primary[:3]) + "。"
            result["from_atc_only"] = True
        else:
            result["text"] = "说明书未提供适应症文本，见 M4 知识图谱推断。"
            result["from_atc_only"] = False
    return result


def _zh_mechanism(label: Dict[str, Any], mechanisms: List[Dict[str, Any]]) -> Dict[str, Any]:
    """机制部分的可追溯中文改写。"""
    text = _first(label.get("sections") or {}, "mechanism_of_action")
    title = (label.get("section_titles") or {}).get("mechanism_of_action") or "机制"
    sentences = _split_sentences(text, limit=4)
    result = _traceable_zh(sentences, title)
    source = label.get("mechanism_source") or "DailyMed 说明书 12.1 Mechanism of Action"
    result["source"] = source
    if not result["text"]:
        named = [m["mechanism"] for m in mechanisms if m.get("mechanism")]
        if named:
            # 说明书没有机制节时，只用 ChEMBL 的机制记录名（这是外部记录，不是记忆）
            result["text"] = "说明书未提供，见 M4 知识图谱推断。ChEMBL 机制记录：" + \
                            "、".join(list(dict.fromkeys(named))[:3]) + "。"
            result["from_chembl_only"] = True
        else:
            result["text"] = "说明书未提供，见 M4 知识图谱推断。"
            result["from_chembl_only"] = False
    return result


def _mechanism_summary(label: Dict[str, Any], mechanisms: List[Dict[str, Any]]) -> str:
    """机制摘要：逐句可追到 mechanism_of_action 原文或 ChEMBL 机制记录。"""
    text = _first(label.get("sections") or {}, "mechanism_of_action")
    source = label.get("mechanism_source") or "DailyMed 说明书 12.1 Mechanism of Action"
    title = (label.get("section_titles") or {}).get("mechanism_of_action") or ""
    parts: List[str] = []
    if text:
        sentences = _split_sentences(text, limit=3)
        if sentences:
            quoted = " ".join(_quote_with_terms(s, 300) for s in sentences)
            head = f"说明书「{title}」原文" if title else "说明书机制原文"
            parts.append(f"{head}：{quoted}")
            parts.append(f"来源 {source}")
        else:
            parts.append(f"说明书机制节有文本但无法切句：{_quote_with_terms(text, 300)}")
    else:
        parts.append("说明书未提供，见 M4 知识图谱推断")

    named = [m["mechanism"] for m in mechanisms if m.get("mechanism")]
    if named:
        unique = list(dict.fromkeys(named))
        parts.append(f"ChEMBL 机制记录：{'、'.join(unique[:3])}")
    return "。".join(part.rstrip("。") for part in parts if part) + "。"


def _indication_keywords(label: Dict[str, Any]) -> List[str]:
    """把适应症文本映射成 5–10 个下游查询用英文关键词，只认文本里出现的说法。"""
    text = " ".join((label.get("sections") or {}).get("indications") or [])
    if not text:
        return []
    found: List[str] = []
    for pattern, keyword in INDICATION_KEYWORDS:
        if keyword in found:
            continue
        if re.search(pattern, text, re.I):
            found.append(keyword)
    return found[:10]


# --------------------------------------------------------------------------
# 记录 / 检索词
# --------------------------------------------------------------------------

_NAME_RE = re.compile(r"[A-Za-z0-9 ,()'/\-]+")


def _record_synonyms(record: Dict[str, Any]) -> List[str]:
    """记录自带的同义词（M0 可能已经填好），先过滤掉对 DailyMed 无用的项。"""
    out: List[str] = []
    for raw in record.get("synonyms") or []:
        text = _squash(raw or "")
        if not (4 <= len(text) <= 48):
            continue
        if not _NAME_RE.fullmatch(text) or re.fullmatch(r"[\d\-\s]+", text):
            continue
        out.append(text)
        if len(out) >= 8:
            break
    return out


def _pubchem_synonyms(cid: int) -> List[str]:
    """PubChem 同义词：只取像化学名的短串，用来扩 DailyMed 检索。

    这里最关键的一条：DailyMed 的 drug_name 匹配的是**成分名**。阿司匹林的
    处方标签成分写作 ACETYLSALICYLIC ACID，只用 "aspirin" 查会得到 100 条
    OTC 专论标签（实测全部没有机制节）。所以必须把 PubChem 同义词里的
    'ACETYLSALICYLIC ACID' 这类正式名带进检索词。
    """
    url = f"{net.pug(f'cid/{cid}')}/synonyms/JSON"
    js = net.get_json(url)
    if not isinstance(js, dict):
        return []
    info = (js.get("InformationList") or {}).get("Information") or []
    raw = info[0].get("Synonym") if info else []
    out: List[str] = []
    for text in raw or []:
        text = _squash(text)
        if not (8 <= len(text) <= 48):
            continue
        if not _NAME_RE.fullmatch(text) or re.fullmatch(r"[\d\-\s]+", text):
            continue
        if not re.search(r"[A-Za-z]{4,}", text):
            continue
        if text.lower() in {o.lower() for o in out}:
            continue
        out.append(text)
        if len(out) >= 6:
            break
    return out


def _ensure_identifiers(step, record: Dict[str, Any], name: str) -> Dict[str, Any]:
    """补齐 CID / SMILES / InChIKey，让模块在 record 不全时也能跑。"""
    out = dict(record)
    if not out.get("cid") and name:
        js = net.get_json(f"{net.pug(f'name/{net.q(name)}')}/cids/JSON")
        if isinstance(js, dict):
            cids = (js.get("IdentifierList") or {}).get("CID") or []
            if cids:
                out["cid"] = cids[0]
    cid = _to_int(out.get("cid"))
    if cid is not None and (not out.get("smiles") or not out.get("inchikey")):
        js = net.get_json(PUBCHEM_PROPS.format(cids=cid))
        if isinstance(js, dict):
            rows = (js.get("PropertyTable") or {}).get("Properties") or []
            if rows:
                row = rows[0]
                if not out.get("smiles"):
                    out["smiles"] = row.get("ConnectivitySMILES") or ""
                if not out.get("inchikey"):
                    out["inchikey"] = row.get("InChIKey") or ""
    if not out.get("inchikey"):
        _, key = D.to_inchi(_parent_mol(out))
        if key:
            out["inchikey"] = key
    return out


# --------------------------------------------------------------------------
# 主入口
# --------------------------------------------------------------------------

def run(record: dict, ctx: dict) -> StepResult:
    """M3：说明书 + 类似药物 + ATC + 两段中文摘要。"""
    step = blank_step("labels")
    options = (ctx or {}).get("options") or {}

    with StepClock(step) as result:
        if not isinstance(record, dict):
            result.fail("record 不是 dict，无法分析")
            return result

        name = _squash(display_name(record))
        record = _ensure_identifiers(result, record, name)
        name = _squash(record.get("name") or name)
        cid = _to_int(record.get("cid"))

        # 检索词顺序很关键：先真同义词（含 PubChem 的正式化学名），最后才猜盐形式
        synonyms = _record_synonyms(record)
        if cid is not None:
            for extra in _pubchem_synonyms(cid):
                if extra.lower() not in {s.lower() for s in synonyms}:
                    synonyms.append(extra)
        base = _squash(record.get("name") or name)
        if base:
            for suffix in ("hydrochloride", "sodium", "acid"):
                guess = f"{base} {suffix}"
                if guess.lower() not in {s.lower() for s in synonyms}:
                    synonyms.append(guess)
        if cid is not None:
            result.add_evidence("PubChem 化合物记录",
                                f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}", f"CID {cid}")

        if options.get("offline"):
            result.warn("options.offline=True：跳过全部网络检索，只输出 unavailable 占位")
            result.data["label"] = _label_unavailable(result, name, [])
            result.data["atc"] = []
            result.data["similar_drugs"] = []
            result.data["similar_drugs_meta"] = {"counts": {}, "named_drugs": []}
            result.data["own_mechanisms"] = []
            result.data["own_targets"] = []
            result.data["function_summary"] = "说明书未提供，见 M4 知识图谱推断。"
            result.data["mechanism_summary"] = "说明书未提供，见 M4 知识图谱推断。"
            result.data["function_summary_zh"] = {"text": "说明书未提供，见 M4 知识图谱推断。",
                                                  "sentences": [], "unmatched": [],
                                                  "coverage": {"sentences_total": 0,
                                                               "sentences_rewritten": 0}}
            result.data["mechanism_summary_zh"] = {"text": "说明书未提供，见 M4 知识图谱推断。",
                                                   "sentences": [], "unmatched": [],
                                                   "coverage": {"sentences_total": 0,
                                                                "sentences_rewritten": 0}}
            result.data["indication_keywords"] = []
            result.data["coverage"] = {
                "label_source": "unavailable", "similar_count": 0, "atc_count": 0,
                "sections_available": [], "sections_unavailable": sorted(SECTION_CODES),
                "similar_deep": 0, "spl_setid": "",
                "has_function_summary": True, "has_mechanism_summary": True,
                "similar_named_drugs": 0,
            }
            return result

        # ---- 先取公共材料，避免同一份数据被查多遍 ----
        # 改造前这些请求各自为政：本药 ChEMBL 分子记录查了 2 次、邻居在
        # _build_similar 里再抓一遍、ATC 又单独查 ChEMBL。每次往返约 5 秒。
        parent_mol = _parent_mol(record)
        chembl_id = record.get("chembl_id") or ""
        inchikey = record.get("inchikey") or ""
        if not inchikey and parent_mol is not None:
            _, inchikey = D.to_inchi(parent_mol)
            if inchikey:
                record["inchikey"] = inchikey

        # a) 本药 ChEMBL 分子记录 + PubChem 邻居并发（互不依赖）
        with ThreadPoolExecutor(max_workers=2) as executor:
            self_future = executor.submit(
                _chembl_molecules_batch, [inchikey] if inchikey else [])
            neighbors_future = executor.submit(_similar_candidates, record, parent_mol)
            self_map = self_future.result() or {}
            neighbor_rows = neighbors_future.result()

        self_molecule = self_map.get(inchikey) if inchikey else None
        if self_molecule and not chembl_id:
            chembl_id = self_molecule["chembl_id"]
            record["chembl_id"] = chembl_id

        # b) 说明书 / ATC / ChEMBL 深链 三者并发
        # 三条线都会往同一个 StepResult 写 evidence，用锁代理包一层。
        safe = _LockedStep(result)
        deep_keys = [r["inchikey"] for r in neighbor_rows[:SIMILAR_DEEP]]
        with ThreadPoolExecutor(max_workers=3) as executor:
            label_future = executor.submit(_build_label, safe, name, synonyms)
            atc_future = executor.submit(_build_atc, safe, record, name, self_molecule)
            bundle_future = executor.submit(
                _chembl_bundle,
                ([inchikey] if inchikey else []) + deep_keys,
                [chembl_id] if chembl_id else [])
            label, chosen_setid = label_future.result()
            atc = atc_future.result()
            bundle = bundle_future.result() or {}
        # 并发阶段结束，恢复不加锁的引用
        safe = result

        result.data["label"] = label
        result.data["atc"] = atc
        if self_molecule:
            result.add_evidence(
                "ChEMBL 分子记录",
                f"{CHEMBL_MOLECULE}?molecule_structures__standard_inchi_key={net.q(inchikey)}",
                f"{self_molecule['chembl_id']} {self_molecule['pref_name']}")

        own_mechanisms: List[Dict[str, Any]] = (bundle.get("mechanisms") or {}).get(chembl_id, [])
        target_name_map: Dict[str, str] = bundle.get("targets") or {}
        own_target_ids = sorted({m["target"] for m in own_mechanisms if m["target"]})
        for mech in own_mechanisms:
            mech["target_name"] = target_name_map.get(mech["target"], "")
        if own_mechanisms:
            result.add_evidence("ChEMBL 机制记录",
                                f"{CHEMBL_MECHANISM}?molecule_chembl_id={net.q(chembl_id)}",
                                f"{len(own_mechanisms)} 条机制")
        result.data["own_mechanisms"] = own_mechanisms
        result.data["own_targets"] = [
            {"target_chembl_id": tid, "name": target_name_map.get(tid, "")}
            for tid in own_target_ids
        ]

        # ---- 线 B：类似药物（邻居与 bundle 都就绪，不再发网络请求）----
        similar, similar_meta = _build_similar(
            result, record, own_target_ids, bundle=bundle,
            parent_mol=parent_mol, neighbor_rows=neighbor_rows)
        result.data["similar_drugs"] = similar
        result.data["similar_drugs_meta"] = similar_meta

        # ---- 摘要与关键词 ----
        # function_summary / mechanism_summary 保留原文引用口径（既有字段，不改语义）
        result.data["function_summary"] = _function_summary(label, atc)
        result.data["mechanism_summary"] = _mechanism_summary(label, own_mechanisms)
        # 新增：严格可追溯的中文改写，每句带 source_index 指回说明书原句
        result.data["function_summary_zh"] = _zh_function(label, atc)
        result.data["mechanism_summary_zh"] = _zh_mechanism(label, own_mechanisms)
        result.data["indication_keywords"] = _indication_keywords(label)

        # ---- 落盘：小数据进 data，同时写一份 03_labels.json 给 M5 ----
        run_dir = (ctx or {}).get("run_dir")
        if run_dir:
            try:
                import json
                from pathlib import Path
                out_dir = Path(run_dir)
                out_dir.mkdir(parents=True, exist_ok=True)
                (out_dir / "03_labels.json").write_text(
                    json.dumps(result.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8")
            except Exception as exc:
                result.warn(f"写 03_labels.json 失败：{exc}")

        # ---- 覆盖率自查，方便上层展示"拿到了什么/没拿到什么" ----
        have = label.get("sections_available") or []
        miss = label.get("sections_unavailable") or []
        result.warn(f"说明书节：拿到 {len(have)} 个（{', '.join(have) or '无'}）；"
                    f"缺失 {len(miss)} 个（{', '.join(miss) or '无'}）")
        if not similar:
            result.warn("没有可用的类似药物结果")
        if not atc:
            result.warn("没有可用的 ATC 分类结果")
        result.data["coverage"] = {
            "label_source": label.get("source"),
            "spl_setid": chosen_setid,
            "sections_available": have,
            "sections_unavailable": miss,
            "similar_count": len(similar),
            "similar_deep": len([r for r in similar if r.get("deep")]),
            "similar_named_drugs": len([r for r in similar if r.get("is_named_drug")]),
            "atc_count": len(atc),
            "has_function_summary": bool(result.data["function_summary"]),
            "has_mechanism_summary": bool(result.data["mechanism_summary"]),
            "mechanism_zh_sentences": (result.data["mechanism_summary_zh"]["coverage"]
                                       ["sentences_rewritten"]),
            "function_zh_sentences": (result.data["function_summary_zh"]["coverage"]
                                      ["sentences_rewritten"]),
            "missing_is_document_property": label.get("missing_is_document_property"),
        }

    return step


# --------------------------------------------------------------------------
# 自测
# --------------------------------------------------------------------------

def _selftest_record(query: str, cid: int, smiles: str, name: str) -> Dict[str, Any]:
    """自测用的规范记录（真实运行时由 M0 产出）。"""
    return {
        "query": query, "query_kind": "name", "name": name, "synonyms": [],
        "smiles": smiles, "isomeric_smiles": smiles, "inchi": "", "inchikey": "",
        "formula": "", "mw": None, "cid": cid, "chebi": "", "chembl_id": "",
        "rxcui": "", "drugbank_id": "", "unii": "", "charge": None,
        "stereocenters": None, "domain": "", "resolution": {}, "notes": [],
    }


def _walk_finds_nested_mechanism() -> bool:
    """离线校验递归遍历器：构造一份父节无正文、机制藏在子节里的迷你 SPL。"""
    mini = """<?xml version="1.0" encoding="UTF-8"?>
<document xmlns="urn:hl7-org:v3">
  <component><structuredBody>
    <component><section>
      <code code="34090-1"/>
      <title>12 CLINICAL PHARMACOLOGY</title>
      <component><section>
        <code code="43679-0"/>
        <title>12.1 Mechanism of Action</title>
        <text><paragraph>The drug inhibits an enzyme.</paragraph></text>
      </section></component>
    </section></component>
  </structuredBody></component>
</document>"""
    try:
        root = ET.fromstring(mini)
    except ET.ParseError:
        return False
    sections: List[Dict[str, Any]] = []
    _walk_sections(root, 0, sections)
    mech = [sec for sec in sections if sec["code"] == "43679-0"]
    if not mech or "inhibits an enzyme" not in mech[0]["text"]:
        return False
    # 父节（12 CLINICAL PHARMACOLOGY）没有自己的正文，必须靠子节回填
    parent = [sec for sec in sections if sec["code"] == "34090-1"]
    if not parent or "inhibits an enzyme" not in parent[0]["text"]:
        return False
    if not parent[0]["text_from_children"]:
        return False
    # 归类时父子不能重复收集同一段文本
    mapped, _, _ = _map_sections({"sections": sections})
    if len(mapped.get("mechanism_of_action") or []) != 1:
        return False
    if len(mapped.get("clinical_pharmacology") or []) != 1:
        return False
    return True


def _print_report(label: str, result: StepResult) -> None:
    """把自测关心的几项打出来。"""
    data = result.data
    print("=" * 78)
    print(f"【{label}】ok={result.ok}  {result.duration_ms} ms")
    lab = data.get("label") or {}
    print(f"  说明书来源: {lab.get('source')}")
    print(f"  DailyMed setid: {lab.get('spl_setid')}")
    print(f"  SPL 标题: {(lab.get('spl_title') or '')[:88]}")
    print(f"  发布日期: {lab.get('spl_date')} | 类型: {lab.get('doc_type')} | "
          f"活性成分: {lab.get('active_ingredients')} | 单方: {lab.get('single_ingredient')}")
    print(f"  遍历到 section 数: {lab.get('sections_scanned')}")

    cov = data.get("coverage", {})
    print(f"  抽到的节 ({len(cov.get('sections_available') or [])}): "
          f"{', '.join(cov.get('sections_available') or []) or '无'}")
    print(f"  缺失的节: {', '.join(cov.get('sections_unavailable') or []) or '无'}")

    for key, title in (("indications", "适应症 indications"),
                       ("mechanism_of_action", "机制 mechanism_of_action")):
        values = (lab.get("sections") or {}).get(key) or []
        text = values[0] if values else ""
        print(f"\n  ── {title} 前 300 字 ──")
        print("  " + (text[:300].replace("\n", " ") if text else "<unavailable>"))

    print(f"\n  ── ATC ({len(data.get('atc') or [])} 条) ──")
    for row in (data.get("atc") or []):
        flag = " [复方]" if row.get("combination") else ""
        print(f"    L{row['level']} {row['code']:9s} len={row['code_length']} "
              f"{row['level_name']:32s} {row['meaning'][:48]}{flag}")

    similar = data.get("similar_drugs") or []
    meta = data.get("similar_drugs_meta") or {}
    counts = meta.get("counts") or {}
    print(f"\n  ── 类似药物 {len(similar)} 个（深度补全 "
          f"{len([r for r in similar if r.get('deep')])}）──")
    print(f"  药物状态：已上市 {counts.get('approved', 0)}，"
          f"在研 {counts.get('investigational', 0)}，"
          f"无药物记录 {counts.get('no_drug_record', 0)}")
    for row in similar[:8]:
        print(f"    sim={row['similarity']:.3f} {str(row['name'])[:30]:32s} "
              f"骨架={'是' if row['scaffold_shared'] else '否'} "
              f"档={row['tier']} 状态={row.get('drug_status', '?')}")
        print(f"        关系: {(row.get('note') or '')[:120]}")
    descending = all(similar[i]["similarity"] >= similar[i + 1]["similarity"]
                     for i in range(len(similar) - 1))
    print(f"  相似度递减: {descending}")
    named = meta.get("named_drugs") or []
    if named:
        print(f"  已核实为药物的邻居: "
              f"{[(n['name'], round(n['similarity'], 3)) for n in named[:6]]}")

    print("\n  ── 中文功能摘要（可追溯改写）──")
    fzh = data.get("function_summary_zh") or {}
    print("  " + (fzh.get("text") or "<空>"))
    print(f"  覆盖：{fzh.get('coverage')}")
    for item in (fzh.get("sentences") or [])[:3]:
        print(f"    [{item['template']}] ← 原句#{item['source_index']}: {item['source_en'][:80]}")

    print("\n  ── 中文机制摘要（可追溯改写）──")
    mzh = data.get("mechanism_summary_zh") or {}
    print("  " + (mzh.get("text") or "<空>"))
    print(f"  覆盖：{mzh.get('coverage')}")
    for item in (mzh.get("sentences") or [])[:3]:
        print(f"    [{item['template']}] ← 原句#{item['source_index']}: {item['source_en'][:80]}")

    print("\n  ── 英文原文摘要（既有字段，未改语义）──")
    print("  function_summary: " + (data.get("function_summary") or "")[:180])
    print("  mechanism_summary: " + (data.get("mechanism_summary") or "")[:180])
    print(f"\n  适应症关键词: {data.get('indication_keywords')}")
    miss = (data.get("label") or {}).get("missing_reasons") or {}
    if miss:
        print(f"  缺失节原因: {json.dumps(miss, ensure_ascii=False)[:300]}")

    if result.warnings:
        print("\n  警告:")
        for msg in result.warnings:
            print(f"    - {msg}")
    if result.errors:
        print("  错误:", result.errors)


if __name__ == "__main__":
    import json
    import sys

    ctx = {"run_dir": None, "options": {}}

    print("\n" + "#" * 78)
    print("# 自测 1/2：阿司匹林（CID 2244，SMILES CC(=O)Oc1ccccc1C(O)=O）")
    print("#" * 78)
    aspirin = _selftest_record("阿司匹林", 2244, "CC(=O)Oc1ccccc1C(O)=O", "aspirin")
    res_a = run(aspirin, ctx)
    _print_report("阿司匹林", res_a)

    print("\n" + "#" * 78)
    print("# 自测 2/2：二甲双胍（CID 4091）")
    print("#" * 78)
    metformin = _selftest_record("二甲双胍", 4091, "CN(C)C(=N)N=C(N)N", "metformin")
    res_m = run(metformin, ctx)
    _print_report("二甲双胍", res_m)

    # ---- 断言：自测必须真的通过，不通过就非零退出 ----
    problems: List[str] = []
    lab = res_a.data.get("label") or {}
    if not lab.get("spl_setid"):
        problems.append("阿司匹林没有命中 DailyMed setid")
    if not (lab.get("sections") or {}).get("indications"):
        problems.append("阿司匹林没抽到 indications")
    if not (lab.get("sections") or {}).get("mechanism_of_action"):
        problems.append("阿司匹林没抽到 mechanism_of_action")
    sims = res_a.data.get("similar_drugs") or []
    if len(sims) < 8:
        problems.append(f"阿司匹林类似药物只有 {len(sims)} 个（要求 ≥8）")
    if any(sims[i]["similarity"] < sims[i + 1]["similarity"] for i in range(len(sims) - 1)):
        problems.append("类似药物没有按 similarity 递减")
    atc_codes = {row["code"] for row in (res_a.data.get("atc") or [])}
    for need in ("B01AC06", "N02BA01"):
        if need not in atc_codes:
            problems.append(f"ATC 未命中 {need}")
    for key in ("function_summary", "mechanism_summary"):
        if not res_a.data.get(key):
            problems.append(f"缺少 {key}")

    mlab = res_m.data.get("label") or {}
    if not mlab.get("spl_setid"):
        problems.append("二甲双胍没有命中 DailyMed setid")
    if not (mlab.get("sections") or {}).get("indications"):
        problems.append("二甲双胍没抽到 indications")
    m_sims = res_m.data.get("similar_drugs") or []
    if len(m_sims) < 8:
        problems.append(f"二甲双胍类似药物只有 {len(m_sims)} 个（要求 ≥8）")
    if not res_m.data.get("atc"):
        problems.append("二甲双胍没有 ATC")

    # 结构层面的不变条件（都是反复迭代里真的踩过的坑，固化成断言）
    if not _walk_finds_nested_mechanism():
        problems.append("递归遍历器在嵌套结构上失效（父节无正文时会漏掉子节）")

    # 新增字段的自查
    for name_, res in (("阿司匹林", res_a), ("二甲双胍", res_m)):
        data = res.data
        # 1) 类似药必须带药物状态分级
        for row in data.get("similar_drugs") or []:
            if row.get("drug_status") not in (DRUG_STATUS_APPROVED, DRUG_STATUS_INVESTIGATIONAL,
                                             DRUG_STATUS_NO_DRUG_RECORD):
                problems.append(f"{name_}：类似药 {row.get('cid')} 缺合法 drug_status")
                break
            if "is_named_drug" not in row:
                problems.append(f"{name_}：类似药 {row.get('cid')} 缺 is_named_drug")
                break
        meta = data.get("similar_drugs_meta") or {}
        if "counts" not in meta or "named_drugs" not in meta:
            problems.append(f"{name_}：similar_drugs_meta 结构不完整")

        # 2) 可追溯中文改写：每句都要能指回原文，且译文不许是空的
        for key in ("function_summary_zh", "mechanism_summary_zh"):
            block = data.get(key) or {}
            if not block.get("text"):
                problems.append(f"{name_}：{key}.text 为空")
                continue
            sentences = block.get("sentences") or []
            source_sentences = _split_sentences(
                _first((data.get("label") or {}).get("sections") or {},
                       "indications" if key.startswith("function") else "mechanism_of_action"),
                limit=4)
            for item in sentences:
                idx = item.get("source_index")
                if not isinstance(idx, int) or not (0 <= idx < max(len(source_sentences), 1)):
                    problems.append(f"{name_}：{key} 的 source_index 越界（{idx}）")
                    break
                # 关键不变条件：source_en 里至少要有一段真的出自该原句
                # （合并句会把两句原文拼起来，所以用子串包含判断）
                if source_sentences and item["source_en"] not in source_sentences[idx] \
                        and not all(part.strip() in " ".join(source_sentences)
                                    for part in item["source_en"].split("  ") if part.strip()):
                    problems.append(f"{name_}：{key} 的 source_en 无法回溯到说明书正文")
                    break
                if not re.search(r"[\u4e00-\u9fff]", item.get("zh") or ""):
                    problems.append(f"{name_}：{key} 有纯英文条目混进中文改写")
                    break
                if not item.get("template"):
                    problems.append(f"{name_}：{key} 的条目缺 template（不可审计）")
                    break

        # 3) 缺失节必须有原因归因
        for key in (data.get("label") or {}).get("sections_unavailable") or []:
            reasons = (data.get("label") or {}).get("missing_reasons") or {}
            if key not in reasons:
                problems.append(f"{name_}：缺失节 {key} 没有 missing_reasons 说明")
                break

        # 4) 复方 ATC 代码必须被标出来
        for row in data.get("atc") or []:
            if re.search(r"combination", row.get("meaning") or "", re.I) and not row.get("combination"):
                problems.append(f"{name_}：复方 ATC {row['code']} 未标记 combination")

        # 5) 术语对照不许自我重复
        for key in ("function_summary", "mechanism_summary"):
            for group in re.findall(r"术语：([^）]+)", data.get(key) or ""):
                items = [t for t in group.split("、") if t]
                if len(items) != len(set(items)):
                    problems.append(f"{name_}：{key} 术语对照有重复项：{group}")

    print("\n" + "=" * 78)
    if problems:
        print("自测未通过:")
        for item in problems:
            print(f"  ✗ {item}")
        sys.exit(1)
    print("自测全部通过：")
    print(f"  ✓ 阿司匹林 setid={lab.get('spl_setid')}，indications 与 mechanism_of_action 均有文本")
    print(f"  ✓ 阿司匹林类似药物 {len(sims)} 个，similarity 递减，"
          f"其中已上市 {(res_a.data.get('similar_drugs_meta') or {}).get('counts', {}).get('approved', 0)} 个")
    print(f"  ✓ ATC 命中 B01AC06 与 N02BA01（共 {len(atc_codes)} 个代码）")
    print("  ✓ 两段中文摘要均非空，且新增可追溯中文改写（每句带 source_index + template）")
    print(f"  ✓ 二甲双胍：setid={mlab.get('spl_setid')}，类似药物 {len(m_sims)} 个，"
          f"ATC {len(res_m.data.get('atc') or [])} 条")
    print("  ✓ 缺失节均有 missing_reasons 归因（not_in_label / empty_section / fetch_failed）")

    print("\n" + "=" * 78)
    if problems:
        print("自测未通过:")
        for item in problems:
            print(f"  ✗ {item}")
        sys.exit(1)
    print("自测全部通过：")
    print(f"  ✓ 阿司匹林 setid={lab.get('spl_setid')}，indications 与 mechanism_of_action 均有文本")
    print(f"  ✓ 阿司匹林类似药物 {len(sims)} 个，similarity 递减")
    print(f"  ✓ ATC 命中 B01AC06 与 N02BA01（共 {len(atc_codes)} 个代码）")
    print("  ✓ 两段中文摘要均非空")
    print(f"  ✓ 二甲双胍：setid={mlab.get('spl_setid')}，类似药物 {len(m_sims)} 个，"
          f"ATC {len(res_m.data.get('atc') or [])} 条")
