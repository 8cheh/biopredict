"""Stage 1 — functional groups, physchem, druglikeness, chemical ontology.

Three questions, one stage:

* **What groups does it have?** A SMARTS library of 60+ patterns, each carrying a
  phrase about what it *means* for a drug rather than a bare name.
* **What are its properties?** Measured values are pulled from PubChem PUG-View
  and labelled ``measured``; Anything RDKit computes is ``predicted`` with the
  algorithm named. Anything unavailable stays unavailable — a guessed pKa is
  worse than a blank one.
* **What class is it?** Structure-verified ChEBI relations, ClassyFire classes,
  MeSH descriptor/tree/pharmacological-action relations, and ATC codes.

Every numeric value ships as ``{value, unit, basis, method, source_url}`` so the
console can colour it: an experimental melting point and a Crippen logP must
never look alike.
"""

from __future__ import annotations

import json
import re
from typing import Any, Dict, List, Optional, Tuple

from .contract import blank_step, StepClock
from .descriptors import (
    RDKIT_VERSION,
    druglikeness,
    parse_smiles,
    physchem,
    scaffold,
)
from .net import get_json, q, round_sig

# --------------------------------------------------------------------------
# functional-group library
# --------------------------------------------------------------------------
# Ordered: a specific pattern is tested before a general one that would also
# match it (an amide before an amine, an ester before an ether), so the console
# does not list one atom set as two different groups when both are true but one
# is the better description.
#
# Each entry: (key, 中文名, English name, category, polarity, SMARTS, meaning)
FUNCTIONAL_GROUPS: List[Tuple[str, str, str, str, str, str, str]] = [
    # --- carbonyls and acids
    ("carboxylic_acid", "羧酸", "carboxylic acid", "酸性/极性", "极性可电离",
     "[CX3](=O)[OX2H1]", "pKa 常在 3–5，生理 pH 下电离成阴离子；提供氢键给体，也常是金属配位点"),
    ("carboxylate", "羧酸根", "carboxylate", "酸性/极性", "带电",
     "[CX3](=O)[OX1-]", "已电离的羧酸，带负电；影响膜通透性与蛋白结合"),
    ("ester", "酯", "ester", "极性", "极性弱",
     "[#6][CX3](=O)[OX2H0][#6]", "氢键给体能力弱，常作前药或降低极性；体内可被酯酶水解"),
    ("amide", "酰胺", "amide", "极性", "强极性",
     "[NX3][CX3](=O)[#6]", "强氢键给体/受体，刚性平面；常决定分子的识别特异性"),
    ("lactam", "内酰胺", "lactam", "极性/环", "强极性",
     "[#7;R;X3]~[#6;R;X3](=O)",
     "环状酰胺，常见于 β-内酰胺抗生素与内酰胺类抑制剂；环张力影响反应性"),
    ("lactone", "内酯", "lactone", "极性/环", "极性弱",
     "[#6;R]~[#6;R](=O)~[#8;X2;R]", "环状酯；五/六元内酯较稳定，小环易水解"),
    ("anhydride", "酸酐", "anhydride", "反应性/极性", "极性",
     "[CX3](=O)[OX2][CX3](=O)", "高反应性酰化试剂；药物中罕见，遇水迅速水解"),
    ("ketone", "酮", "ketone", "极性", "极性",
     "[#6][CX3](=O)[#6]", "氢键受体，可修饰骨架极性；α-位可发生代谢还原"),
    ("aldehyde", "醛", "aldehyde", "反应性/极性", "极性",
     "[CX3H1](=O)[#6]", "高反应性，易与胺形成席夫碱；药物中多为警示基团"),
    ("acid_halide", "酰卤", "acyl halide", "反应性", "强极性",
     "[CX3](=O)[F,Cl,Br,I]", "极高反应性，药物中几乎不出现"),
    ("carbonate", "碳酸酯", "carbonate", "极性", "极性",
     "[#6][OX2][CX3](=O)[OX2][#6]", "前药常用连接子，可被酯酶/碳酸酐酶水解"),
    ("carbamate", "氨基甲酸酯", "carbamate", "极性", "极性",
     "[NX3][CX3](=O)[OX2][#6]", "兼具酰胺与酯性质；常见于前药与杀虫剂"),
    ("urea", "脲", "urea", "极性", "强极性",
     "[NX3][CX3](=O)[NX3]", "双氢键给体，强极性；常显著降低 logP"),
    ("thiourea", "硫脲", "thiourea", "极性", "强极性",
     "[NX3][CX3](=[SX1])[NX3]", "比脲更强的氢键给体，也常带毒性警示"),

    # --- nitrogen
    ("primary_amine", "伯胺", "primary amine", "碱性/极性", "极性可电离",
     "[NX3;H2;!$(NC=O);!$(NC=S);!$(NS(=O)=O);!$([N+][O-]);!$(N[CX3]=[NX2]);!$(N[CX3]=[NX2][NX3])][#6]",
     "pKa 约 9–10.5，生理 pH 下部分质子化；强氢键给体"),
    ("secondary_amine", "仲胺", "secondary amine", "碱性/极性", "极性可电离",
     "[NX3;H1;!$(NC=O);!$(NC=S);!$(NS(=O)=O);!$([N+][O-]);!$(N[CX3]=[NX2]);!$(N[CX3]=[NX2][NX3])][#6]",
     "碱性中心，pKa 约 9–11；影响分布容积与 hERG 风险"),
    ("tertiary_amine", "叔胺", "tertiary amine", "碱性", "可电离",
     "[NX3;H0;!$(NC=O);!$(NC=S);!$(NS(=O)=O);!$([N+][O-]);!$(N[CX3]=[NX2]);!$(N[CX3]=[NX2][NX3])][#6]",
     "无氢键给体但碱性仍在；易透过血脑屏障，也易致 hERG 阻滞"),
    ("quaternary_ammonium", "季铵", "quaternary ammonium", "带电", "永久正电",
     "[NX4+;!$(N=*);!$([N+][O-])]([#6])([#6])([#6])[#6]", "永久正电荷，口服吸收差；常见于抗胆碱能药与消毒剂"),
    ("amidine", "脒", "amidine", "碱性/极性", "强极性可电离",
     "[NX3][CX3]=[NX2]", "强碱（pKa 约 11–13），质子化后形成双齿氢键"),
    ("guanidine", "胍", "guanidine", "碱性/极性", "强极性可电离",
     "[NX3][CX3](=[NX2])[NX3]", "极强碱（pKa 约 12–13），生理 pH 下几乎完全质子化"),
    ("biguanide", "双胍", "biguanide", "碱性/极性", "强极性可电离",
     "[NX3,NX2]~[CX3](~[NX3,NX2])~[NX3,NX2]~[CX3](~[NX3,NX2])~[NX3,NX2]", "双胍结构，强碱性；二甲双胍类的特征骨架，线粒体复合物 I 抑制"),
    ("nitrile", "腈", "nitrile", "极性", "极性",
     "[NX1]#[CX2]", "线性、强偶极；代谢稳定，常作羧酸的生物等排体"),
    ("nitro", "硝基", "nitro", "极性", "强极性",
     "[#6][NX3+](=[OX1])[OX1-]", "强吸电子，降低邻位碱性；偶有致突变警示"),
    ("azo", "偶氮", "azo", "反应性", "非极性",
     "[#6][NX2]=[NX2][#6]", "可发生还原裂解；部分偶氮染料有致癌争议"),
    ("hydrazine", "肼", "hydrazine", "反应性/极性", "极性",
     "[NX3][NX3]", "反应性与肝毒性警示；也用于肼类抑制剂"),
    ("hydrazone", "腙", "hydrazone", "极性", "极性",
     "[CX3]=[NX2][NX3]", "pH 敏感的连接键，常用于酸响应型前药"),
    ("oxime", "肟", "oxime", "极性", "极性",
     "[CX3]=[NX2][OX2H1]", "较稳定的羰基衍生物；可用于提高代谢稳定性"),
    ("azide", "叠氮", "azide", "反应性", "非极性",
     "[$([N-]=[N+]=[N-]),$([N-]=[N+]=N),$([N-][N+]#N)]", "点击化学手柄，但本身有爆炸与毒性风险"),
    ("hydroxylamine", "羟胺", "hydroxylamine", "极性", "极性",
     "[NX3][OX2H1]", "弱碱性；可作金属螯合与共价弹头"),
    ("isocyanate", "异氰酸酯", "isocyanate", "反应性", "极性",
     "[NX2]=[CX2]=[OX1]", "极高反应性，药物中通常只作合成中间体"),
    ("sulfonamide", "磺酰胺", "sulfonamide", "极性", "极性",
     "[#16](=[OX1])(=[OX1])[NX3]", "弱酸性氢键给体/受体；磺胺类的核心，也常提升代谢稳定性"),
    ("sulfonyl", "磺酰基", "sulfonyl", "极性", "强极性",
     "[#16X4](=[OX1])(=[OX1])([#6])[#6]", "强吸电子，显著降低邻近基团 pKa"),
    ("sulfoxide", "亚砜", "sulfoxide", "极性", "强极性",
     "[#16X3](=[OX1])([#6])[#6]", "手性硫，强氢键受体；质子泵抑制剂的特征结构"),
    ("sulfonic_acid", "磺酸", "sulfonic acid", "酸性/极性", "强酸性可电离",
     "[#16](=[OX1])(=[OX1])[OX2H1]", "强酸（pKa < 1），生理 pH 完全电离，口服吸收差"),
    ("thiol", "硫醇", "thiol", "反应性", "极性弱",
     "[#16H1]", "易氧化成二硫键，可作共价弹头；也带来气味与代谢问题"),
    ("thioether", "硫醚", "thioether", "非极性", "非极性",
     "[#16X2H0]([#6])[#6]", "比醚更亲脂，易被氧化成亚砜"),
    ("disulfide", "二硫键", "disulfide", "反应性", "非极性",
     "[#16H0][#16H0]", "可逆氧化还原开关，常用于环肽稳定"),

    # --- oxygen
    ("hydroxyl_alcohol", "醇羟基", "hydroxyl (alcohol)", "极性", "极性",
     "[OX2H1][CX4]", "氢键给体/受体；提高水溶性但降低膜通透性，也是代谢位点"),
    ("phenol", "酚羟基", "phenol", "极性/酸性", "极性可电离",
     "[OX2H1]c", "弱酸（pKa 约 9–10），可被氧化/葡萄糖醛酸化；抗氧化与毒性双重角色"),
    ("ether", "醚", "ether", "非极性", "极性弱",
     "[OD2;!$(O[CX3]=[OX1])]([#6])[#6]",
     "弱氢键受体，提高亲脂性；芳香醚易被 O-脱烷基代谢"),    ("methylenedioxy", "亚甲二氧基", "methylenedioxy", "非极性/环", "非极性",
     "c1cc2c(cc1)OCO2", "常见于天然产物；代谢时生成反应性中间体，有 CYP 抑制风险"),
    ("peroxide_bridge", "过氧桥", "peroxide bridge", "反应性/环", "非极性",
     "[OX2;R][OX2;R]", "环内过氧键，青蒿素类的抗疟活性中心；Fe(II) 触发裂解产生自由基"),

    # --- halogens
    ("fluoro", "氟", "fluoro", "卤素", "非极性",
     "[F]", "最强的电负性取代，能提高代谢稳定性与亲脂性；芳环氟常改善结合"),
    ("trifluoromethyl", "三氟甲基", "trifluoromethyl", "卤素", "非极性",
     "[CX4](F)(F)F", "强吸电子、强亲脂；常见于提高代谢稳定性与血脑屏障通透"),
    ("chloro", "氯", "chloro", "卤素", "非极性",
     "[Cl]", "增大亲脂性与分子体积；芳氯可参与代谢活化"),
    ("bromo", "溴", "bromo", "卤素", "非极性",
     "[Br]", "重卤素，可作 X 键供体；也常用于共价弹头"),
    ("iodo", "碘", "iodo", "卤素", "非极性",
     "[I]", "最大卤素，放射性碘同位素用于显像与治疗"),

    # --- rings: aromatic
    ("benzene", "苯环", "benzene ring", "芳环", "非极性",
     "c1ccccc1", "最基本的芳香骨架，提供疏水堆积；取代模式决定代谢与毒性"),
    ("pyridine", "吡啶", "pyridine", "杂芳环/碱性", "极性强",
     "c1ccncc1", "碱性芳环（pKa 约 5），氢键受体；常见于激酶抑制剂铰链结合"),
    ("pyrimidine", "嘧啶", "pyrimidine", "杂芳环/碱性", "强极性",
     "c1cncnc1", "双氮杂环，极强的氢键受体；核酸类似物与激酶抑制剂的常见骨架"),
    ("pyrazine", "吡嗪", "pyrazine", "杂芳环", "极性",
     "c1cnccn1", "二氮杂环，氢键受体；常见于抗结核与抗菌药"),
    ("pyridazine", "哒嗪", "pyridazine", "杂芳环", "极性",
     "c1ccnnc1", "邻二氮杂环，极性较大"),
    ("imidazole", "咪唑", "imidazole", "杂芳环/碱性", "强极性",
     "c1cnc[nH0,nH1]1", "兼有氢键给体与受体，pKa 约 7；组胺类与抗真菌药的核心"),
    ("pyrazole", "吡唑", "pyrazole", "杂芳环", "极性",
     "c1cc[nH0,nH1]n1", "五元双氮杂环，常见于 COX-2 抑制剂与激酶抑制剂"),
    ("triazole", "三唑", "triazole", "杂芳环", "强极性",
     "c1ncn[nH0,nH1]1", "三氮杂环，强氢键能力；抗真菌药（唑类）的特征骨架"),
    ("tetrazole", "四唑", "tetrazole", "酸性杂环", "强极性可电离",
     "c1nnn[nH0,nH1]1", "羧酸的经典生物等排体，pKa 约 4.9，代谢更稳定"),
    ("pyrrole", "吡咯", "pyrrole", "杂芳环", "极性弱",
     "c1cc[nH0,nH1]c1", "富电子芳环，弱碱性；易氧化聚合"),
    ("furan", "呋喃", "furan", "杂芳环", "极性弱",
     "c1ccoc1", "含氧五元芳环，易被氧化开环；有肝毒性警示"),
    ("thiophene", "噻吩", "thiophene", "杂芳环", "非极性",
     "c1ccsc1", "含硫芳环，亲脂性高于呋喃；代谢较稳定"),
    ("thiazole", "噻唑", "thiazole", "杂芳环", "极性",
     "c1cscn1", "含硫氮五元环；青霉素与许多激酶抑制剂的骨架"),
    ("oxazole", "噁唑", "oxazole", "杂芳环", "极性",
     "c1cocn1", "含氧氮五元环，氢键受体"),
    ("isoxazole", "异噁唑", "isoxazole", "杂芳环", "极性",
     "c1ccon1", "含氧氮五元环；COX-2 抑制剂（如伐地考昔）骨架"),
    ("indole", "吲哚", "indole", "杂芳环/稠环", "极性弱",
     "c1ccc2[nH0,nH1]ccc2c1", "苯并吡咯，富电子；色氨酸类似物与众多天然产物的核心"),
    ("quinoline", "喹啉", "quinoline", "杂芳环/稠环", "极性",
     "c1ccc2ncccc2c1", "苯并吡啶，碱性较弱；抗疟药的特征骨架"),
    ("quinazoline", "喹唑啉", "quinazoline", "杂芳环/稠环", "极性",
     "c1ccc2ncncc2c1", "双氮稠环；吉非替尼等 EGFR 抑制剂的骨架"),
    ("purine", "嘌呤", "purine", "杂芳环/稠环", "强极性",
     "c1ncc2[nH0,nH1]cnc2n1", "双环含氮碱基；核苷类抗病毒与抗肿瘤药的核心"),
    ("benzimidazole", "苯并咪唑", "benzimidazole", "杂芳环/稠环", "极性",
     "c1ccc2[nH0,nH1]cnc2c1", "苯并咪唑，质子泵抑制剂（奥美拉唑类）骨架"),
    ("acridine", "吖啶", "acridine", "杂芳环/稠环", "极性",
     "c1ccc2cc3ccccc3nc2c1", "三环平面结构，可嵌入 DNA"),
    ("naphthalene", "萘环", "naphthalene", "芳环/稠环", "非极性",
     "c1ccc2ccccc2c1", "双苯稠环，强疏水性；易被环氧化代谢"),

    # --- rings: aliphatic heterocycles
    ("piperidine", "哌啶", "piperidine", "脂肪杂环/碱性", "极性可电离",
     "C1CCNCC1", "六元饱和含氮环，pKa 约 10；改善水溶性与碱性，减少 hERG 风险优于叔胺"),
    ("piperazine", "哌嗪", "piperazine", "脂肪杂环/碱性", "极性可电离",
     "C1CNCCN1", "双氮饱和环，可提供两个碱性中心；常见于抗组胺与抗肿瘤药"),
    ("morpholine", "吗啉", "morpholine", "脂肪杂环", "极性",
     "C1COCCN1", "含氧氮饱和环，降低碱性、提高水溶性；常作增溶侧链"),
    ("pyrrolidine", "吡咯烷", "pyrrolidine", "脂肪杂环/碱性", "极性可电离",
     "C1CCNC1", "五元饱和含氮环，碱性较强；体积小于哌啶"),
    ("tetrahydrofuran", "四氢呋喃", "tetrahydrofuran", "脂肪杂环", "极性弱",
     "C1CCOC1", "五元饱和含氧环，弱氢键受体；提高溶解度"),
    ("dioxane", "二噁烷", "dioxane", "脂肪杂环", "极性",
     "C1COCCO1", "双氧六元环，极性较大"),
    ("tetrahydropyran", "四氢吡喃", "tetrahydropyran", "脂肪杂环", "极性弱",
     "C1CCOCC1", "六元含氧饱和环，代谢稳定"),
    ("azetidine", "氮杂环丁烷", "azetidine", "脂肪杂环/碱性", "极性可电离",
     "C1CNC1", "四元含氮环，环张力较大，可改善代谢性质"),
    ("aziridine", "氮丙啶", "aziridine", "反应性/环", "极性",
     "C1CN1", "三元含氮环，高张力、烷基化活性；通常作为警示基团"),
    ("epoxide", "环氧", "epoxide", "反应性/环", "极性弱",
     "C1CO1", "三元含氧环，强亲电性，有致突变警示"),
    ("cyclopropane", "环丙烷", "cyclopropane", "脂环", "非极性",
     "C1CC1", "小环，增强代谢稳定性与亲脂性，同时限制构象"),
    ("cyclohexane", "环己烷", "cyclohexane", "脂环", "非极性",
     "C1CCCCC1", "饱和六元环，强疏水；常作疏水占位"),
    ("cyclopentane", "环戊烷", "cyclopentane", "脂环", "非极性",
     "C1CCCC1", "饱和五元环，疏水占位"),

    # --- unsaturation
    ("alkene", "双键", "alkene", "不饱和", "非极性",
     "C=C", "刚性、平面；可作 Michael 受体（若与吸电子基共轭）"),
    ("alkyne", "三键", "alkyne", "不饱和", "非极性",
     "C#C", "线性刚性；也常用于点击化学"),
    ("michael_acceptor", "Michael 受体", "Michael acceptor", "反应性/共价", "极性",
     "[CX3]=[CX3][CX3]=[OX1]", "α,β-不饱和羰基，可与半胱氨酸共价结合；有意设计时是靶向弹头，否则是毒性警示"),

    # --- acids / bioisosteres
    ("boronic_acid", "硼酸", "boronic acid", "反应性/极性", "极性",
     "[BX3]([OX2H1])[OX2H1]", "可逆共价结合丝氨酸/苏氨酸蛋白酶；硼替佐米类的关键基团"),
    ("phosphate", "磷酸", "phosphate", "极性/酸性", "强酸性可电离",
     "[PX4](=[OX1])([OX2H1,OX2-])", "强酸性、强极性；几乎不能口服吸收，多为前药"),
    ("phosphonate", "膦酸酯", "phosphonate", "极性", "极性",
     "[PX4](=[OX1])([OX2])[#6]", "稳定的磷酸类似物；抗病毒核苷类的常见结构"),

    # --- heteroatom links
    ("sulfate", "硫酸酯", "sulfate", "极性/酸性", "强酸性可电离",
     "[#16X4;!$([#16][#6])](=[OX1])(=[OX1])([OX2])[OX2]", "强酸性，常为代谢产物（结合反应）"),
    ("isothiourea", "异硫脲", "isothiourea", "碱性/极性", "极性可电离",
     "[NX3][CX3](=[NX2])[SX2][#6]", "强碱性，NOS 抑制剂常见骨架"),
    ("nitroso", "亚硝基", "nitroso", "反应性", "极性",
     "[NX2]=[OX1]", "反应性亚硝基，通常为警示"),
    ("nitrate", "硝酸酯", "nitrate", "极性", "极性",
     "[$([N+](=O)([O-])[OX2][#6]),$([NX3](=O)(=O)[OX2][#6])]", "NO 供体，用于心绞痛；长期使用产生耐受"),
]

# Alias-safe SMARTS compilation cache
_SMARTS_CACHE: Dict[str, Any] = {}

# Entries with no heteroatom, carbonyl or other anchor atom. For these a
# "centre" is meaningless, so the raw match count is the honest number: fused and
# cage systems (amantadine's four cyclohexane rings, cubane's sixteen) collapse
# catastrophically when every ring is folded onto one representative atom.
PURE_CARBON_GROUPS = {
    "benzene", "naphthalene", "cyclopropane", "cyclohexane", "cyclopentane",
    "alkene", "alkyne", "michael_acceptor", "methylenedioxy",
}


def _compiled(smarts: str):
    if smarts in _SMARTS_CACHE:
        return _SMARTS_CACHE[smarts]
    try:
        from rdkit import Chem
        pattern = Chem.MolFromSmarts(smarts)
    except Exception:
        pattern = None
    _SMARTS_CACHE[smarts] = pattern
    return pattern


def _centre_atom(mol, match: Tuple[int, ...]) -> Optional[int]:
    """The atom that identifies *which* functional group a match is.

    Counting raw substructure matches over-counts groups whose SMARTS names only
    part of their environment: a tertiary-amine pattern that spells out one
    carbon matches once per substituent. Counting the pattern's defining centre
    instead gives the number of actual groups.

    The centre is the heteroatom carrying the chemistry (S, N, P, B), else the
    carbonyl carbon, else the first atom. Returning None means "ambiguous, fall
    back to the match count".
    """
    if not match:
        return None
    try:
        from rdkit import Chem
        for idx in match:
            atom = mol.GetAtomWithIdx(int(idx))
            symbol = atom.GetSymbol()
            if symbol in ("S", "P", "B"):
                return int(idx)
        # a carbonyl carbon is the defining atom of acids/esters/amides/ketones
        for idx in match:
            atom = mol.GetAtomWithIdx(int(idx))
            if atom.GetSymbol() != "C":
                continue
            for bond in atom.GetBonds():
                other = bond.GetOtherAtom(atom)
                if (bond.GetBondType() == Chem.BondType.DOUBLE
                        and other.GetSymbol() in ("O", "S")):
                    return int(idx)
        # amines/azoles: the nitrogen
        for idx in match:
            atom = mol.GetAtomWithIdx(int(idx))
            if atom.GetSymbol() == "N":
                return int(idx)
        return int(match[0])
    except Exception:
        return None


# --------------------------------------------------------------------------
# measured properties from PubChem PUG-View
# --------------------------------------------------------------------------

# PUG-View heading -> our key + unit. Only headings with real measured values.
PUGVIEW_HEADINGS = [
    ("Melting Point", "melting_point", "°C"),
    ("Boiling Point", "boiling_point", "°C"),
    ("Solubility", "solubility", ""),
    ("Density", "density", "g/cm³"),
    ("Vapor Pressure", "vapor_pressure", ""),
    ("Dissociation Constants", "pka", ""),
    ("LogP", "logp_measured", ""),
    ("pH", "ph", ""),
    ("Refractive Index", "refractive_index", ""),
    ("Flash Point", "flash_point", "°C"),
]
# Headings whose measured quantity IS a temperature. For every other heading a
# temperature in the text is a measurement condition, not the reported unit.
TEMPERATURE_HEADINGS = {"Melting Point", "Boiling Point", "Flash Point"}


def _pugview_sections(cid: int) -> List[Dict[str, Any]]:
    data = get_json(f"https://pubchem.ncbi.nlm.nih.gov/rest/pug_view/data/compound/{cid}/JSON")
    if not isinstance(data, dict):
        return []
    record = data.get("Record") or {}
    return record.get("Section") or []


def _walk_sections(sections: List[Dict[str, Any]], depth: int = 0):
    """Yield every section recursively — PUG-View nests several levels deep."""
    for section in sections or []:
        if not isinstance(section, dict) or depth > 6:
            continue
        yield section
        yield from _walk_sections(section.get("Section") or [], depth + 1)


def _section_strings(section: Dict[str, Any]) -> List[Tuple[str, str]]:
    """(value text, unit) pairs from a section's Information blocks.

    PUG-View's true shape: each Information has ``Value`` as a *dict* (not a
    list) holding either ``StringWithMarkup`` or ``Number``/``Unit``. Treating it
    as a list silently produced zero results for every compound.
    """
    out: List[Tuple[str, str]] = []
    for info in section.get("Information") or []:
        if not isinstance(info, dict):
            continue
        outer_unit = str(info.get("Unit") or "")
        block = info.get("Value")
        values = block if isinstance(block, list) else [block]
        for value in values:
            if not isinstance(value, dict):
                if isinstance(value, (int, float)):
                    out.append((str(value), outer_unit))
                elif isinstance(value, str) and value.strip():
                    out.append((value.strip(), outer_unit))
                continue

            unit = str(value.get("Unit") or outer_unit)

            numbers = value.get("Number")
            if isinstance(numbers, (list, tuple)) and numbers:
                out.append((", ".join(str(n) for n in numbers), unit))
            elif isinstance(numbers, (int, float)):
                out.append((str(numbers), unit))

            for item in value.get("StringWithMarkup") or []:
                if isinstance(item, dict):
                    text = str(item.get("String") or "").strip()
                    if text:
                        local_unit = unit
                        if not local_unit:
                            for markup in item.get("Markup") or []:
                                if isinstance(markup, dict) and markup.get("Type") == "Unit":
                                    local_unit = str(markup.get("Extra") or "")
                                    break
                        out.append((text, local_unit))

            for item in value.get("String") or []:
                if isinstance(item, str) and item.strip():
                    out.append((item.strip(), unit))
    return out


def measured_properties(cid: int, title: str) -> Dict[str, Dict[str, Any]]:
    """Pull real measured values out of PUG-View, with their conditions kept.

    One request for the whole record, then a walk over its sections. Asking
    PUG-View per heading costs ~10 s each and the pipeline does not have that
    budget for a stage that only decorates the report.
    """
    found: Dict[str, Dict[str, Any]] = {}
    sections = _pugview_sections(cid)
    if not sections:
        return found
    wanted = {heading: (key, unit) for heading, key, unit in PUGVIEW_HEADINGS}
    for section in _walk_sections(sections):
        heading = str(section.get("TOCHeading") or "")
        if heading not in wanted:
            continue
        key, default_unit = wanted[heading]
        if key in found:
            continue
        values = _section_strings(section)
        if not values:
            continue
        text, unit = values[0]
        clipped = text[:260].replace("\n", " ")
        # PubChem lists many values in °F with the unit only inside the string.
        # Relabelling a Fahrenheit reading as °C would be a silent 100+ unit
        # error, so detect the unit from the text itself.
        detected = _unit_from_text(
            clipped, unit or default_unit,
            temperature_is_value=heading in TEMPERATURE_HEADINGS,
        )
        found[key] = {
            "label": heading,
            "value": clipped,
            "unit": detected,
            "basis": "measured",
            "method": "PubChem PUG-View 收录的实验值（原文照录，含温度/条件）",
            "source_url": f"https://pubchem.ncbi.nlm.nih.gov/compound/{cid}#section={heading.replace(' ', '-')}",
        }
    return found


def _unit_from_text(text: str, fallback: str, temperature_is_value: bool = True) -> str:
    """Take the unit from the value string when it states one.

    `temperature_is_value` distinguishes two situations that the old code
    conflated and silently mislabelled:

    * Melting/boiling/flash point: the °F/°C IS the measured quantity, so a
      temperature found in the string must win over the fallback unit.
    * Solubility / density / vapor pressure: the °F/°C is only the *condition*
      ("less than 1 mg/mL at 73 °F"), NOT the measured quantity. There the
      concentration/pressure unit in the string must win, and a temperature
      must never replace it.

    The aspirin artifact used to report solubility unit=°F for a value of
    "less than 1 mg/mL at 73 °F" — a textbook silent unit error.
    """
    lowered = text.lower()
    temperature = None
    if "°f" in lowered or "deg f" in lowered or " fahrenheit" in lowered:
        temperature = "°F"
    elif "°c" in lowered or "deg c" in lowered or "celsius" in lowered:
        temperature = "°C"

    # For temperature-type headings the temperature IS the value and must win
    # over secondary conditions such as "at 760 mmHg".
    if temperature_is_value and temperature:
        return temperature

    # Units that describe a non-temperature quantity, in priority order.
    if "mg/ml" in lowered:
        return "mg/mL"
    if "g/ml" in lowered:
        return "g/mL"
    if "mmhg" in lowered:
        return "mmHg"
    if "g/cm" in lowered:
        return "g/cm³"
    if "mol/l" in lowered:
        return "mol/L"
    # Non-temperature heading with a detected temperature: keep the declared
    # fallback (the temperature is only a measurement condition).
    return fallback


# --------------------------------------------------------------------------
# pKa: refuse to invent it
# --------------------------------------------------------------------------

def pka_estimate(mol, groups: List[Dict[str, Any]]) -> Dict[str, Any]:
    """An approximate pKa *range* from the acid/base groups present.

    RDKit ships no pKa predictor, and a single invented number would be the most
    misleading value in the whole report. So this returns a range with an
    explicit heuristic basis, or ``unavailable``. Measured values from PUG-View
    replace it when they exist.
    """
    if mol is None:
        return {"value": None, "basis": "unavailable",
                "method": "无法解析分子", "source_url": ""}

    acid = [g for g in groups
            if g.get("key") in ("carboxylic_acid", "tetrazole", "sulfonic_acid",
                                "phenol", "sulfonamide", "phosphate")]
    base = [g for g in groups
            if g.get("key") in ("primary_amine", "secondary_amine", "tertiary_amine",
                                "piperidine", "piperazine", "pyrrolidine", "imidazole",
                                "pyridine", "guanidine", "biguanide", "amidine")]

    def range_of(names: List[str]) -> str:
        return "、".join(names[:3])

    if not acid and not base:
        return {"value": None, "basis": "unavailable",
                "method": "无酸性/碱性官能团，不预测", "source_url": ""}

    lo, hi = 99.0, -99.0
    parts: List[str] = []
    spans = {
        "carboxylic_acid": (3.0, 5.0), "tetrazole": (4.5, 5.5),
        "sulfonic_acid": (-1.0, 1.0), "phenol": (8.0, 10.5),
        "sulfonamide": (8.0, 10.5), "phosphate": (1.0, 3.0),
        "primary_amine": (9.0, 10.5), "secondary_amine": (9.0, 11.0),
        "tertiary_amine": (8.5, 10.5), "piperidine": (9.5, 11.0),
        "piperazine": (8.5, 10.0), "pyrrolidine": (9.5, 11.0),
        "imidazole": (6.0, 7.5), "pyridine": (4.5, 6.0),
        "guanidine": (12.0, 13.5), "biguanide": (11.5, 13.0),
        "amidine": (11.0, 13.0),
    }
    for group in groups:
        key = group.get("key")
        if key in spans:
            a, b = spans[key]
            lo, hi = min(lo, a), max(hi, b)
            parts.append(group.get("name", key))

    if lo > hi:
        return {"value": None, "basis": "unavailable",
                "method": "无法归入已知酸碱类别", "source_url": ""}

    return {
        "label": "pKa（近似区间）",
        "value": f"{lo:g} – {hi:g}",
        "unit": "",
        "basis": "heuristic",
        "method": f"按官能团推断（{'、'.join(parts[:4])}），非实验值，也非预测模型",
        "source_url": "",
    }


# --------------------------------------------------------------------------
# oral absorption / BBB heuristics
# --------------------------------------------------------------------------

def permeability_heuristics(phys: Dict[str, Any]) -> Dict[str, Dict[str, Any]]:
    """Rule-based flags, each naming the rule it applied."""
    out: Dict[str, Dict[str, Any]] = {}
    tpsa, logp = phys.get("tpsa"), phys.get("logp")
    mw = phys.get("mw")
    hbd = phys.get("hbd")

    if tpsa is not None and logp is not None:
        egan_ok = tpsa <= 131.6 and logp <= 5.88
        out["oral_absorption"] = {
            "label": "口服吸收（Egan 规则）",
            "value": "很可能良好" if egan_ok else "可能受限",
            "unit": "",  # categorical, no physical unit
            "basis": "heuristic",
            "method": f"Egan：TPSA {tpsa:.1f} ≤ 131.6 且 logP {logp:.2f} ≤ 5.88",
            "source_url": "",
        }
    if tpsa is not None and hbd is not None and mw is not None:
        bbb_ok = tpsa <= 90 and hbd <= 3 and mw <= 450 and (logp or 0) >= 1
        out["bbb_penetration"] = {
            "label": "血脑屏障通透（启发式）",
            "value": "较可能透过" if bbb_ok else "较难透过",
            "unit": "",  # categorical, no physical unit
            "basis": "heuristic",
            "method": (f"常用经验阈值：TPSA ≤ 90（当前 {tpsa:.1f}）、HBD ≤ 3（{hbd:.0f}）、"
                       f"MW ≤ 450（{mw:.1f}）、logP ≥ 1（{logp if logp is not None else '—'}）"),
            "source_url": "",
        }
    return out


# --------------------------------------------------------------------------
# ontology
# --------------------------------------------------------------------------

def chebi_lookup(inchikey: str, name: str) -> Dict[str, Any]:
    """Look up one structurally verified ChEBI entry and its direct relations.

    EBI OLS4's former ``hierarchy/ancestors`` route now returns 404. ChEBI's
    public backend search accepts an InChIKey; every candidate is then checked
    against the compound record's canonical InChIKey before we use its labels,
    parents, or roles. This prevents a high-ranked salt or close analogue from
    being mistaken for the requested molecule.
    """
    out: Dict[str, Any] = {
        "chebi_ids": [], "chebi_label": "", "chebi_url": "",
        "parents": [], "parent_terms": [], "roles": [], "source_url": "",
        "warning": "",
    }
    base = "https://www.ebi.ac.uk/chebi/backend/api/public"
    candidates: List[Dict[str, Any]] = []
    search_terms = [inchikey] if inchikey else []
    if name and (not inchikey):
        search_terms.append(name)
    for term in search_terms:
        search_url = f"{base}/es_search/?term={q(term)}&size=8"
        result = get_json(search_url, timeout=20, retries=1)
        hits = result.get("results") if isinstance(result, dict) else []
        for hit in hits or []:
            source = hit.get("_source") if isinstance(hit, dict) else None
            accession = str((source or {}).get("chebi_accession") or "")
            if accession.startswith("CHEBI:") and accession not in {
                    str((item.get("_source") or {}).get("chebi_accession") or "")
                    for item in candidates}:
                candidates.append(hit)
        if candidates:
            break

    expected_name = str(name or "").strip().casefold()
    for hit in candidates[:8]:
        source = hit.get("_source") or {}
        accession = str(source.get("chebi_accession") or "")
        if not accession.startswith("CHEBI:"):
            continue
        detail_url = f"{base}/compound/{q(accession)}"
        detail = get_json(detail_url, timeout=25, retries=1)
        if not isinstance(detail, dict):
            continue
        canonical_key = str(((detail.get("default_structure") or {}).get(
            "standard_inchi_key")) or "").strip().upper()
        if inchikey:
            if canonical_key != inchikey.strip().upper():
                continue
        else:
            # Without a structure key, accept only an exact canonical name.
            # Search rank alone is not identity evidence (it can prefer salts).
            candidate_name = str(detail.get("name") or "").strip().casefold()
            if not expected_name or candidate_name != expected_name:
                continue

        label = str(detail.get("name") or source.get("name") or "")
        out["chebi_ids"] = [accession]
        out["chebi_label"] = label
        out["chebi_url"] = f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={accession}"
        out["source_url"] = detail_url
        role_meta = {
            str(item.get("chebi_accession") or ""): item
            for item in detail.get("roles_classification") or []
            if item.get("chebi_accession")
        }
        relation_block = detail.get("ontology_relations") or {}
        for relation in relation_block.get("outgoing_relations") or []:
            relation_type = str(relation.get("relation_type") or "").strip().lower()
            final_name = str(relation.get("final_name") or "").strip()
            final_id = relation.get("final_id")
            if not final_name:
                continue
            if relation_type in ("is a", "has functional parent"):
                item = {"label": final_name,
                        "chebi_id": f"CHEBI:{final_id}" if final_id else "",
                        "relation": relation_type}
                if item not in out["parent_terms"]:
                    out["parent_terms"].append(item)
                if final_name not in out["parents"]:
                    out["parents"].append(final_name)
            elif relation_type == "has role":
                chebi_role_id = f"CHEBI:{final_id}" if final_id else ""
                metadata = role_meta.get(chebi_role_id, {})
                categories = [key for key in ("application", "biological_role", "chemical_role")
                             if metadata.get(key) is True]
                item = {
                    "label": final_name,
                    "chebi_id": chebi_role_id,
                    "url": (f"https://www.ebi.ac.uk/chebi/searchId.do?chebiId={chebi_role_id}"
                            if chebi_role_id else ""),
                    "categories": categories,
                    "definition": str(metadata.get("definition") or ""),
                }
                if item not in out["roles"]:
                    out["roles"].append(item)
        return out

    out["warning"] = (
        "ChEBI 未找到可与输入 InChIKey 精确匹配的化合物记录；未采用名称搜索的近似命中"
        if inchikey else "ChEBI 未找到与输入名称完全一致且可验证的化合物记录")
    return out


def classyfire_lookup(inchikey: str) -> Dict[str, Any]:
    """Retrieve ClassyFire's structure-keyed taxonomy; never infer a class."""
    if not inchikey:
        return {"data": None, "url": "", "warning": "缺少 InChIKey，无法查询 ClassyFire"}
    path = f"/entities/{q(inchikey)}.json"
    secure_url = f"https://classyfire.wishartlab.com{path}"
    data = get_json(secure_url, timeout=20, retries=1)
    url = secure_url
    transport = "https"
    if not isinstance(data, dict):
        # The service's HTTPS endpoint has intermittently failed TLS from this
        # runtime while its documented entity endpoint remains reachable over
        # HTTP. Keep the fallback explicit so the report does not imply TLS.
        url = f"http://classyfire.wishartlab.com{path}"
        data = get_json(url, timeout=20, retries=1)
        transport = "http fallback (TLS unavailable)"
    if not isinstance(data, dict):
        return {"data": None, "url": url, "transport": transport,
                "warning": "ClassyFire 查询失败或未返回分类"}

    def value(key: str) -> str:
        raw = data.get(key)
        if isinstance(raw, dict):
            raw = raw.get("name") or raw.get("label")
        return str(raw or "").strip()

    taxonomy = {
        "kingdom": value("kingdom"),
        "superclass": value("superclass"),
        # UI schema uses `cls`; upstream ClassyFire calls this field `class`.
        "cls": value("class"),
        "subclass": value("subclass"),
        "direct_parent": value("direct_parent"),
        "molecular_framework": value("molecular_framework"),
        "ancestors": [str(x) for x in (data.get("ancestors") or []) if x],
        "classification_version": str(data.get("classification_version") or ""),
        "transport": transport,
    }
    if not any(taxonomy[k] for k in ("kingdom", "superclass", "cls", "subclass", "direct_parent")):
        return {"data": None, "url": url, "warning": "ClassyFire 响应无可识别的分类层级"}
    return {"data": taxonomy, "url": url, "warning": ""}


def _mesh_ref_items(raw: Any) -> List[str]:
    values = raw if isinstance(raw, list) else ([raw] if raw else [])
    return [str(item).strip() for item in values if str(item).strip()]


def _mesh_reference_label(uri: str) -> str:
    """Resolve one MeSH descriptor URI to its official preferred label."""
    if not uri.startswith("http://id.nlm.nih.gov/mesh/"):
        return ""
    data = get_json(f"https://id.nlm.nih.gov/mesh/lookup/label?resource={q(uri)}",
                    timeout=15, retries=1)
    return str(data[0]).strip() if isinstance(data, list) and data else ""


def mesh_lookup(name: str) -> Dict[str, Any]:
    """MeSH descriptor, descriptor-level tree numbers, and linked labels."""
    out: Dict[str, Any] = {
        "terms": [], "tree_numbers": [], "descriptors": [], "url": "",
        "warning": "",
    }
    if not name:
        out["warning"] = "缺少英文名称，跳过 MeSH 查询"
        return out
    hits = get_json("https://id.nlm.nih.gov/mesh/lookup/descriptor?"
                    f"label={q(name)}&match=exact&limit=3", timeout=20, retries=1)
    if not isinstance(hits, list) or not hits:
        hits = get_json("https://id.nlm.nih.gov/mesh/lookup/descriptor?"
                        f"label={q(name)}&match=contains&limit=3", timeout=20, retries=1)
    if not isinstance(hits, list):
        out["warning"] = "MeSH 查询失败或未返回 descriptor"
        return out
    for hit in hits[:2]:
        label = str(hit.get("label") or "").strip()
        resource = str(hit.get("resource") or "").strip()
        mesh_id = resource.rsplit("/", 1)[-1] if resource else ""
        if not mesh_id:
            continue
        detail = get_json(f"https://id.nlm.nih.gov/mesh/{mesh_id}.json",
                          timeout=20, retries=1)
        if not isinstance(detail, dict):
            continue
        if label and label not in out["terms"]:
            out["terms"].append(label)
        raw_trees = _mesh_ref_items(detail.get("treeNumber"))
        trees = [item.rsplit("/", 1)[-1] for item in raw_trees]
        for tree in trees:
            if tree and tree not in out["tree_numbers"]:
                out["tree_numbers"].append(tree)
        broader = _mesh_ref_items(detail.get("broaderDescriptor"))
        actions = _mesh_ref_items(detail.get("pharmacologicalAction"))
        descriptor = {
            "id": mesh_id,
            "label": label or str((detail.get("label") or {}).get("@value") or ""),
            "url": f"https://id.nlm.nih.gov/mesh/{mesh_id}.json",
            "tree_numbers": trees,
            "broader_descriptors": [
                {"id": uri.rsplit("/", 1)[-1],
                 "label": _mesh_reference_label(uri),
                 "url": "https://id.nlm.nih.gov/mesh/" + uri.rsplit("/", 1)[-1]}
                for uri in broader[:8]],
            "pharmacological_actions": [
                {"id": uri.rsplit("/", 1)[-1],
                 "label": _mesh_reference_label(uri),
                 "url": "https://id.nlm.nih.gov/mesh/" + uri.rsplit("/", 1)[-1]}
                for uri in actions[:12]],
        }
        out["descriptors"].append(descriptor)
    if out["terms"]:
        out["url"] = ("https://meshb.nlm.nih.gov/record/ui?name="
                      + q(out["terms"][0]))
    else:
        out["warning"] = f"MeSH 未返回可解析的 descriptor：{name}"
    return out


def atc_lookup(name: str) -> List[Dict[str, Any]]:
    """ATC codes and their hierarchy via RxNav's RxClass."""
    out: List[Dict[str, Any]] = []
    if not name:
        return out
    data = get_json("https://rxnav.nlm.nih.gov/REST/rxclass/class/byDrugName.json?"
                    f"drugName={q(name)}&relaSource=ATC")
    if not isinstance(data, dict):
        return out
    infos = ((data.get("rxclassDrugInfoList") or {}).get("rxclassDrugInfo")) or []
    seen = set()
    for info in infos:
        item = info.get("rxclassMinConceptItem") or {}
        code = str(item.get("classId") or "")
        if not code or code in seen:
            continue
        seen.add(code)
        out.append({
            "code": code,
            "meaning": str(item.get("className") or ""),
            "level": _atc_level(code),
            "url": ("https://www.whocc.no/atc_ddd_index/?code=" + code),
        })
    out.sort(key=lambda x: (x["level"], x["code"]))
    return out[:14]


def _atc_level(code: str) -> int:
    """ATC level from code length: 1 anatomy, 3 therapeutic, 5 chemical."""
    length = len(code)
    if length <= 1:
        return 1
    if length <= 3:
        return 2 if length == 3 else 1
    if length <= 4:
        return 3
    if length <= 5:
        return 4
    return 5


# --------------------------------------------------------------------------
# structural alerts
# --------------------------------------------------------------------------

def structural_alerts(mol) -> List[Dict[str, Any]]:
    """PAINS / Brenk / NIH filters from RDKit's own catalogues."""
    alerts: List[Dict[str, Any]] = []
    if mol is None:
        return alerts
    try:
        from rdkit.Chem import FilterCatalog
        from rdkit.Chem.FilterCatalog import FilterCatalogParams
    except Exception:
        return alerts

    catalogs = [
        ("PAINS", FilterCatalogParams.FilterCatalogs.PAINS, "high",
         "泛测定干扰化合物，命中通常意味着该结构在筛选实验中易产生假阳性"),
        ("Brenk", FilterCatalogParams.FilterCatalogs.BRENK, "warn",
         "含毒性/不稳定/反应性片段，需人工评估"),
        ("NIH", FilterCatalogParams.FilterCatalogs.NIH, "warn",
         "NIH 内部筛选排除列表中的结构警示"),
    ]
    for name, flag, level, note in catalogs:
        try:
            params = FilterCatalogParams()
            params.AddCatalog(flag)
            catalog = FilterCatalog.FilterCatalog(params)
        except Exception:
            continue
        try:
            matches = catalog.GetMatches(mol)
        except Exception:
            continue
        for match in matches:
            try:
                entry = next(iter(match.GetFilterMatches(0) for _ in [0]))
                description = str(match.GetDescription() or "")
            except Exception:
                description = str(getattr(match, "GetDescription", lambda: "")() or "")
            if not description:
                continue
            key = (name, description)
            if any((a["catalog"], a["name"]) == key for a in alerts):
                continue
            alerts.append({"catalog": name, "name": description,
                           "level": level, "note": note})
    return alerts[:20]


# --------------------------------------------------------------------------
# rings
# --------------------------------------------------------------------------

def ring_systems(mol) -> List[Dict[str, Any]]:
    """Ring inventory with size, aromaticity and heteroatoms."""
    out: List[Dict[str, Any]] = []
    if mol is None:
        return out
    try:
        from rdkit import Chem
        rings = mol.GetRingInfo().AtomRings()
        table = Chem.GetPeriodicTable()
        for ring in rings:
            atoms = mol.GetAtoms()
            hetero = sorted({
                table.GetElementSymbol(atoms[i].GetAtomicNum())
                for i in ring if atoms[i].GetAtomicNum() not in (6, 1)
            })
            aromatic = all(atoms[i].GetIsAromatic() for i in ring)
            out.append({
                "type": "aromatic" if aromatic else "aliphatic",
                "size": len(ring),
                "heteroatoms": hetero,
                "atoms": list(ring),
            })
        # ring systems (fused groups) via the ring-families count
        out.sort(key=lambda r: (-r["size"], r["type"]))
        # annotate fused/isolated by checking atom-set overlap
        for i, ring in enumerate(out):
            ring["fused"] = any(
                i != j and set(ring["atoms"]) & set(other["atoms"])
                for j, other in enumerate(out)
            )
    except Exception:
        pass
    return out[:20]


# --------------------------------------------------------------------------
# stage
# --------------------------------------------------------------------------

def _looks_like_registry_id(text: str) -> bool:
    """True for CAS numbers, numeric registry IDs, and identifier prefixes."""
    upper = text.upper().strip()
    if not upper:
        return True
    if re.fullmatch(r"[\d\s\-\.]+", upper):
        return True
    if re.fullmatch(r"(CAS|EC|EINECS|UNII|CHEBI|CHEMBL|DTXSID|NSC|HSDB|RN|ID)[\s:\-]?[\w\-\.]+", upper):
        return True
    return upper.startswith(("UNII:", "CHEBI:", "CHEMBL", "DTXSID", "NSC", "EINECS", "HSDB"))


def english_name_for(record: Dict[str, Any]) -> str:
    """A name the Western ontology services will actually match.

    OLS4, MeSH and RxClass index English labels; a Chinese query silently
    returns nothing, which looks like "the compound is not in ChEBI" when it
    means "we asked in the wrong language". Synonym lists and the local Chinese
    drug table are both consulted before falling back to the raw name.
    """
    name = str(record.get("name") or "").strip()
    if name and name.isascii():
        return name

    # 1. a Latin-looking synonym from PubChem
    for synonym in record.get("synonyms") or []:
        text = str(synonym).strip()
        if not text or not text.isascii():
            continue
        if _looks_like_registry_id(text):
            continue
        if len(text) >= 3:
            return text

    # 2. the local Chinese drug table
    try:
        from .m0_input import load_zh_dict
        entry = load_zh_dict().get(name.lower())
        if entry and entry.get("en"):
            return str(entry["en"])
    except Exception:
        pass

    # 3. whatever the query was
    return str(record.get("query") or name)


def run(record: Dict[str, Any], ctx: Dict[str, Any]) -> Any:
    """Identify functional groups, properties, druglikeness and ontology."""
    step = blank_step("functional")

    with StepClock(step):
        smiles = record.get("isomeric_smiles") or record.get("smiles") or ""
        cid = record.get("cid")
        name = record.get("name") or record.get("query") or ""
        # Western ontology services only index Latin labels
        en_name = english_name_for(record)

        mol = parse_smiles(smiles) if smiles else None
        if mol is None:
            step.fail("M0 没有给出可解析的 SMILES，无法做官能团与性质分析")
            step.data = {"functional_groups": [], "physchem": {},
                         "druglikeness": {}, "ontology": {}, "alerts": []}
            return step

        # ---- functional groups
        groups: List[Dict[str, Any]] = []
        try:
            from rdkit import Chem
            for key, zh, en, category, polarity, smarts, meaning in FUNCTIONAL_GROUPS:
                pattern = _compiled(smarts)
                if pattern is None:
                    step.warn(f"SMARTS 无法编译，已跳过：{zh} ({smarts})")
                    continue
                try:
                    matches = mol.GetSubstructMatches(pattern, uniquify=True)
                except Exception:
                    continue
                if not matches:
                    continue
                atoms: List[int] = []
                for match in matches:
                    for idx in match:
                        if idx not in atoms:
                            atoms.append(idx)

                # A substructure match is not the same as a "group". A pattern
                # that names only some substituents (e.g. a tertiary amine
                # pattern that spells out one carbon) matches once per named
                # substituent, inflating the count — imatinib reported
                # tertiary_amine count=6 for 2 actual amine nitrogens.
                #
                # The fix counts distinct *centre* atoms, but only where a centre
                # is meaningful. Pure-carbon ring entries (benzene, cyclohexane,
                # naphthalene, alkene...) have no heteroatom or carbonyl to anchor
                # on, and folding them through one representative atom
                # under-counts fused/cage systems badly: amantadine's four
                # cyclohexane rings collapsed to 2. Those keep the match count.
                centres: List[int] = []
                for match in matches:
                    centre = _centre_atom(mol, match)
                    if centre is None:
                        centres = []
                        break
                    if centre not in centres:
                        centres.append(centre)
                use_centre = bool(centres) and key not in PURE_CARBON_GROUPS
                count = len(centres) if use_centre else len(matches)

                groups.append({
                    "key": key, "name": zh, "name_en": en,
                    "category": category, "polarity": polarity,
                    "smarts": smarts, "count": count,
                    "count_basis": "centre" if use_centre else "match",
                    "match_count": len(matches),
                    "centres": sorted(centres) if use_centre else [],
                    "atoms": sorted(atoms), "description": meaning,
                })
        except Exception as exc:
            step.warn(f"官能团识别部分失败：{exc}")

        # ---- physchem, structured
        raw_phys = physchem(mol)
        measured = measured_properties(cid, en_name) if cid else {}
        if cid and not measured:
            step.warn("PubChem PUG-View 未返回可解析的实验物性（该化合物可能收录较少）")

        phys: Dict[str, Any] = {}
        # RDKit-computed values, each naming its algorithm
        computed = [
            ("mw", "分子量", "g/mol", "RDKit Descriptors.MolWt"),
            ("exact_mass", "精确质量", "Da", "RDKit ExactMolWt"),
            ("logp", "logP（Crippen）", "", "RDKit Crippen MolLogP"),
            ("tpsa", "TPSA", "Å²", "Ertl TPSA (RDKit)"),
            ("hbd", "氢键给体数", "", "RDKit Lipinski.NumHDonors"),
            ("hba", "氢键受体数", "", "RDKit Lipinski.NumHAcceptors"),
            ("rotatable_bonds", "可旋转键", "", "RDKit Lipinski.NumRotatableBonds"),
            ("rings", "环数", "", "RDKit CalcNumRings"),
            ("aromatic_rings", "芳香环数", "", "RDKit CalcNumAromaticRings"),
            ("heavy_atoms", "重原子数", "", "RDKit"),
            ("fraction_csp3", "sp³ 碳比例", "", "RDKit CalcFractionCSP3"),
            ("molar_refractivity", "摩尔折射率", "", "RDKit Crippen MolMR"),
            ("hbd_lipinski", "氢键给体数（Lipinski 口径）", "", "RDKit Lipinski.NHOHCount（N-H/O-H 键数）"),
            ("hba_lipinski", "氢键受体数（Lipinski 口径）", "", "RDKit Lipinski.NOCount（N+O 原子数）"),
        ]
        for key, label, unit, method in computed:
            value = raw_phys.get(key)
            if value is None:
                continue
            phys[key] = {
                "label": label, "value": round_sig(value, 4), "unit": unit,
                "basis": "predicted", "method": method, "source_url": "",
            }
        if raw_phys.get("charge") is not None:
            phys["charge"] = {
                "label": "形式电荷", "value": raw_phys["charge"], "unit": "",
                "basis": "predicted", "method": "RDKit GetFormalCharge", "source_url": "",
            }

        # measured values override / add
        for key, entry in measured.items():
            if key == "pka":
                phys["pka_measured"] = {**entry, "basis": "measured"}
            elif key == "logp_measured":
                phys["logp_measured"] = {**entry, "basis": "measured"}
            else:
                phys[key] = entry
        if not phys.get("pka_measured"):
            estimate = pka_estimate(mol, groups)
            if estimate.get("value") is not None:
                phys["pka_estimate"] = estimate

        # a ChEMBL cross-check for logP, if the record carries a ChEMBL id
        chembl_id = record.get("chembl_id")
        if chembl_id:
            detail = get_json(f"https://www.ebi.ac.uk/chembl/api/data/molecule/{q(chembl_id)}.json")
            if isinstance(detail, dict):
                props = detail.get("molecule_properties") or {}
                for label, key, method in (
                    ("ALOGP（ChEMBL）", "alogp", "ChEMBL 计算的 ALOGP"),
                    ("XLOGP3（ChEMBL）", "xlogp", "ChEMBL 计算的 XLOGP3"),
                ):
                    value = props.get(key)
                    if value in (None, ""):
                        continue
                    try:
                        phys["chembl_" + key] = {
                            "label": label, "value": float(value), "unit": "",
                            "basis": "predicted", "method": method,
                            "source_url": f"https://www.ebi.ac.uk/chembl/compound_report_card/{chembl_id}/",
                        }
                    except (TypeError, ValueError):
                        continue
                tpsa_chembl = props.get("tpsa")
                if tpsa_chembl not in (None, ""):
                    step.warn(
                        f"TPSA 有两个来源：RDKit Ertl {raw_phys.get('tpsa')} vs "
                        f"ChEMBL {tpsa_chembl}；控制台两者都列出，不做取舍")

        # heuristics
        heur = permeability_heuristics({
            "tpsa": raw_phys.get("tpsa"), "logp": raw_phys.get("logp"),
            "mw": raw_phys.get("mw"), "hbd": raw_phys.get("hbd"),
        })
        phys.update(heur)

        # ---- druglikeness
        dl = druglikeness(mol, raw_phys)
        verdict = _druglike_conclusion(dl)

        # ---- ontology. Each public source is independent: a failure in one
        # must not turn another source's class labels into a substitute.
        ontology: Dict[str, Any] = {
            "chebi_ids": [], "chebi_label": "", "chebi_url": "",
            "chebi_parents": [], "chebi_parent_terms": [], "chebi_roles": [],
            "mesh_terms": [], "mesh_tree_numbers": [], "mesh_descriptors": [],
            "atc": [], "classyfire": None, "classyfire_basis": "",
            "source_urls": {},
        }
        inchikey = str(record.get("inchikey") or "")
        chebi = chebi_lookup(inchikey, en_name)
        ontology.update({
            "chebi_ids": chebi["chebi_ids"],
            "chebi_label": chebi["chebi_label"],
            "chebi_url": chebi["chebi_url"],
            "chebi_parents": chebi["parents"][:12],
            "chebi_parent_terms": chebi["parent_terms"][:12],
            "chebi_roles": chebi["roles"],
        })
        if chebi["chebi_ids"]:
            step.add_evidence("ChEBI", chebi["chebi_url"],
                              chebi["chebi_label"] + "（InChIKey 精确核验）")
            ontology["source_urls"]["chebi"] = chebi["source_url"]
        elif chebi["warning"]:
            step.warn(chebi["warning"])

        classyfire = classyfire_lookup(inchikey)
        ontology["classyfire"] = classyfire["data"]
        ontology["classyfire_basis"] = (
            "ClassyFire 基于规范 InChIKey 的结构分类；分类层级按其原始响应映射，"
            "并非 ChEBI 祖先路径"
            + ("；HTTPS 不可用，本次结果经 HTTP 回退获取" if classyfire.get("transport", "").startswith("http ") else "")
            if classyfire["data"] else "ClassyFire 分类不可用，未用其他本体代填")
        if classyfire["data"]:
            ontology["source_urls"]["classyfire"] = classyfire["url"]
            step.add_evidence("ClassyFire", classyfire["url"],
                              "结构键查询返回化学分类层级")
        elif classyfire["warning"]:
            step.warn(classyfire["warning"])

        mesh = mesh_lookup(en_name)
        ontology["mesh_terms"] = mesh["terms"]
        ontology["mesh_tree_numbers"] = mesh["tree_numbers"]
        ontology["mesh_descriptors"] = mesh["descriptors"]
        if mesh["url"]:
            ontology["source_urls"]["mesh"] = mesh["url"]
            step.add_evidence("MeSH", mesh["url"], ", ".join(mesh["terms"][:2]))
        elif mesh["warning"]:
            step.warn(mesh["warning"])

        atc = atc_lookup(en_name)
        ontology["atc"] = atc
        if atc:
            ontology["source_urls"]["atc"] = atc[0]["url"]
            step.add_evidence("ATC / RxClass", atc[0]["url"],
                              f"{atc[0]['code']} {atc[0]['meaning']}")
        else:
            step.warn(f"RxClass 未返回 {en_name} 的 ATC 分类")

        # ---- alerts
        alerts = structural_alerts(mol)
        if alerts:
            step.warn(f"命中 {len(alerts)} 条结构警报，需人工判断")

        # ---- output
        step.data = {
            "functional_groups": groups,
            "ring_systems": ring_systems(mol),
            "physchem": phys,
            "druglikeness": dl,
            "druglikeness_conclusion": verdict,
            "ontology": ontology,
            "scaffold_smiles": scaffold(mol),
            "alerts": alerts,
            "smarts_library_size": len(FUNCTIONAL_GROUPS),
            "rdkit_version": RDKIT_VERSION,
            "notes": [
                "官能团由 SMARTS 子结构匹配，一个原子可能同时属于多个类别（如酯与醚）",
                "物化性质中 basis=measured 为 PubChem 收录的实验值，predicted 为算法计算值，"
                "heuristic 为按规则推断，unavailable 为数据源未提供",
                "pKa 无开源预测器；此处只给按官能团的近似区间，不冒充预测值",
            ],
        }
        if groups:
            step.add_evidence("local:rdkit", "",
                              f"命中 {len(groups)} 类官能团，SMARTS 库 {len(FUNCTIONAL_GROUPS)} 种")
        measured_count = sum(1 for v in phys.values() if v.get("basis") == "measured")
        step.add_evidence("local:rdkit", "",
                          f"{measured_count} 项实测值（PubChem），"
                          f"{sum(1 for v in phys.values() if v.get('basis') == 'predicted')} 项预测值（RDKit）")

    return step


def _druglike_conclusion(dl: Dict[str, Any]) -> str:
    """One honest sentence about the druglikeness verdict."""
    checks = [("Lipinski", dl.get("lipinski")), ("Veber", dl.get("veber")),
              ("Egan", dl.get("egan")), ("Ghose", dl.get("ghose")),
              ("Muegge", dl.get("muegge"))]
    passed = [name for name, rule in checks if rule and rule.get("pass")]
    failed = [(name, rule) for name, rule in checks if rule and not rule.get("pass")]
    qed = dl.get("qed")

    if not checks or all(rule is None for _, rule in checks):
        return "关键描述符不足，无法评估类药性"
    parts = []
    if passed:
        parts.append(f"满足 {'、'.join(passed)}")
    if failed:
        detail = "；".join(
            f"{name} 违反 {rule.get('violations')}/{rule.get('total')}"
            + (f"（{'、'.join(rule.get('failed') or [])}）" if rule.get("failed") else "")
            for name, rule in failed
        )
        parts.append(detail)
    if qed is not None:
        quality = "较高" if qed >= 0.6 else ("中等" if qed >= 0.4 else "偏低")
        parts.append(f"QED {qed:.3f}（综合类药性{quality}）")
    return "；".join(parts) + "。以上均为规则性判断，不代表实际可成药性。"


if __name__ == "__main__":  # pragma: no cover - manual smoke test
    from .molecule import empty_molecule

    cases = [
        ("阿司匹林", "CC(=O)Oc1ccccc1C(O)=O", 2244, "CHEMBL25"),
        ("二甲双胍", "CN(C)C(=N)NC(=N)N", 4091, "CHEMBL1431"),
        ("青蒿素", "CC1CCC2C(C)C(=O)OC3OC4(C)CCC1C23OO4", 68827, "CHEMBL77"),
    ]
    for name, smiles, cid, chembl in cases:
        record = empty_molecule(name, "")
        record.update({"smiles": smiles, "isomeric_smiles": smiles if name != "青蒿素"
                       else "CC1CCC2C(C)C(=O)OC3OC4(C)CCC1C23OO4",
                       "cid": cid, "chembl_id": chembl, "name": name,
                       "inchikey": "", "formula": ""})
        result = run(record, {"options": {}})
        data = result.data or {}
        print(f"\n{'=' * 60}\n{name}")
        print(f"  ok={result.ok}  警告={len(result.warnings)}  耗时={result.duration_ms}ms")
        groups = data.get("functional_groups") or []
        print(f"  官能团 {len(groups)} 类：")
        for g in groups:
            print(f"    {g['name']:<12} ×{g['count']:<2} {g['category']}")
        print(f"  骨架 {data.get('scaffold_smiles')}")
        phys = data.get("physchem") or {}
        print(f"  物化：{len(phys)} 项")
        for key in ("mw", "logp", "tpsa", "hbd", "hba", "pka_measured", "pka_estimate"):
            if key in phys:
                e = phys[key]
                print(f"    {e.get('label', key):<20} {e.get('value')} {e.get('unit', '')} [{e.get('basis')}]")
        print(f"  类药性：{data.get('druglikeness_conclusion')}")
        onto = data.get("ontology") or {}
        print(f"  ChEBI {onto.get('chebi_ids')}  MeSH {onto.get('mesh_terms')}")
        print(f"  ATC {[(a['code'], a['meaning'][:24]) for a in (onto.get('atc') or [])[:4]]}")
        print(f"  警报 {[a['name'][:30] for a in (data.get('alerts') or [])[:4]]}")
        for warning in result.warnings[:3]:
            print(f"    ! {warning}")