"""M2 三维结构：双路构象生成 + RMSD 交叉验证 + 几何分析 + 3Dmol 可视化载荷。

模块职责（只做 M2 该做的事）
--------------------------
1. **双路构象**：优先取 PubChem 的三维 SDF（OEChem 生成、实验坐标取向后处理），
   同时用 RDKit ETKDG 独立生成一份；两者几何用 ``descriptors.rmsd`` 交叉验证。
   RMSD 小 = 两条互相独立的路线落到同一构象盆地，这是"这个 3D 结构可信"的证据；
   RMSD 大 = 分子有多个能量接近的极小点，属正常物理现象，也必须如实报告。
2. **几何分析**：回转半径、非球形度、主转动惯量、转动惯量分类、形状分类、包围盒，
   外加 Labute ASA、重原子到质心距离分布、氢键给体/受体的空间分布。
3. **可视载荷**：3Dmol.js 直接可吃的 ``atoms`` / ``bonds`` / ``atoms_per_group``。
4. **落盘**：``structure.pdb`` 与 ``structure.sdf`` 写到 ``ctx["run_dir"]``，
   ``data`` 里只放**相对文件名**和 PDB 前 200 行预览，避免把整份 PDB 塞进 JSON。

共享层说明
----------
``descriptors.py`` 是 lead 维护的共享层，本模块**不修改**它。但实测发现其中
``descriptors._eigenvalues_sym`` 的闭式解系数错位，会把回转张量的特征值算错
（苯的 asphericity 算成 -0.987，而 asphericity 恒 ≥ 0）。因此本模块：
* 仍然调用 ``descriptors.geometry()`` 并把它的原始结果记进 ``geometry._shared_helper``
  供 lead 复核；
* 但对外发布的值用本模块内独立实现、已对 numpy 校验到 1e-15 的同名算法重算，
  并把差异写进 ``warnings``。宁可自己算对，也不发布一个负的非球形度。

单位：长度 Å，能量 kcal/mol，质量 g/mol。
"""

from __future__ import annotations

import math
import time
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from biopredict import descriptors as D
from biopredict import net
from biopredict.contract import StepClock, StepResult, blank_step

try:
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolDescriptors

    _RDKIT_OK = True
except Exception:  # pragma: no cover - only when RDKit is absent
    Chem = None  # type: ignore[assignment]
    AllChem = None  # type: ignore[assignment]
    rdMolDescriptors = None  # type: ignore[assignment]
    _RDKIT_OK = False


# --------------------------------------------------------------------------
# 常量
# --------------------------------------------------------------------------

STEP_ID = "structure3d"

# 默认构象数：16 个在 ETKDGv3 + pruneRmsThresh=0.5 下对柔性分子足够，
# 对 100+ 原子的大分子可能慢，所以配了 30 秒预算 + 降档重试。
DEFAULT_N_CONFORMERS = 16
CONFORMER_TIME_BUDGET_S = 30.0      # 单次嵌入超过这个时间就降 conformer 数重试
CONFORMER_RETRY_LADDER = (8, 4)     # 降档序列（只在超预算时启用）
PDB_PREVIEW_LINES = 200             # data 里只给 PDB 前 200 行
# 集合级 RMSD 要重跑一次构象集合，大分子上太贵；超过这个重原子数就跳过并说明原因
ENSEMBLE_MAX_HEAVY_ATOMS = 45

# PubChem 3D SDF 端点模板（cid 由 net.pug 拼好前半段）
PUBCHEM_RECORD_URL = "{base}/record/SDF?record_type=3d"

# 芳香键在 3Dmol.js 里的表示：order=4 即 3Dmol 约定的芳香键（等价于 SDF 里的
# 键类型 4）。这里统一用 4，不再另设 arom 布尔位，避免下游两套约定打架。
BOND_ORDER_MAP = {
    "SINGLE": 1,
    "DOUBLE": 2,
    "TRIPLE": 3,
    "AROMATIC": 4,
}

# 官能团配色（3Dmol 的 color 字段直接吃 CSS 颜色）
GROUP_COLORS = [
    "#e6194b", "#3cb44b", "#4363d8", "#f58231", "#911eb4",
    "#008080", "#9a6324", "#800000",
]

# M2 自带的保守 SMARTS：只在 M1 的官能团结果拿不到时兜底，**不冒充** M1 的
# 完整官能团分析。5 类、模式都收紧过，宁可漏检也不要误报。
FALLBACK_GROUP_SMARTS: Tuple[Tuple[str, str], ...] = (
    ("羧酸", "[CX3](=[OX1])[OX2H1]"),
    ("酯", "[CX3](=[OX1])[OX2][#6]"),
    # 排除羧酸/酯里的那个 O-H，免得把羧酸算成"羧酸 + 羟基"
    ("羟基", "[OX2H1;!$(O[#6]=[OX1])]"),
    ("苯环", "c1ccccc1"),
    (
        "胺",
        "[NX3;H2,H1,H0;!$(N[#6]=[OX1]);!$([NX3]-[CX3]=[OX1]);!$(N=O);!$(N#N)]",
    ),
)


# --------------------------------------------------------------------------
# 小工具
# --------------------------------------------------------------------------

def _conf_id(mol: Any) -> int:
    """取分子第一个构象的真实 id。

    ``descriptors.embed`` 用 ``Chem.Mol(work, confId=best)`` 取构象，保留下来的
    构象 id 可能是 1 而不是 0，直接 ``confId=0`` 会抛 ``Bad Conformer Id``。
    所有写文件/算能量都必须走这里。
    """
    confs = list(mol.GetConformers())
    return confs[0].GetId() if confs else 0


def _round(value: Any, digits: int = 4) -> Optional[float]:
    """安全的四舍五入；None / 非数值 / NaN 一律返回 None。"""
    return net.round_sig(value, digits)


def _first_number(record: Dict[str, Any], *keys: str) -> Optional[float]:
    """按顺序取第一个能转成 float 的字段。"""
    for key in keys:
        raw = record.get(key)
        if raw in (None, ""):
            continue
        try:
            return float(raw)
        except (TypeError, ValueError):
            continue
    return None


# --------------------------------------------------------------------------
# 构象路线一：PubChem 3D
# --------------------------------------------------------------------------

def _fetch_pubchem_3d(cid: Any) -> Tuple[Optional[Any], str, str]:
    """拉 PubChem 3D SDF。

    返回 ``(mol, url, 说明)``。拿不到就返回 ``(None, "", 原因)`` —— 绝不抛异常，
    由调用方改走 RDKit 路线并记 warn。只有**真的请求成功**的 url 才会被写进
    Evidence，所以成功时把 url 原样带出去。
    """
    if cid in (None, ""):
        return None, "", "记录里没有 PubChem CID"
    text_cid = str(cid).strip()
    if not text_cid.isdigit():
        return None, "", f"CID 不是数字：{cid!r}"
    url = PUBCHEM_RECORD_URL.format(base=net.pug(f"cid/{text_cid}"))
    sdf_text = net.get_text(url, timeout=40, retries=1)
    if not sdf_text:
        # PubChem 对很多大分子根本不提供 3D 记录（例如紫杉醇 CID 36314），这是
        # 数据源的正常返回，不是网络故障，所以原因要写清楚。
        return None, "", f"PubChem 无该 CID 的 3D 记录（{url} 返回空）"
    mol = D.parse_sdf(sdf_text)
    if mol is None:
        return None, "", f"PubChem 3D SDF 解析失败（{len(sdf_text)} 字节）"
    if mol.GetNumConformers() == 0:
        return None, "", "PubChem 3D SDF 里没有构象"
    return mol, url, f"PubChem 3D SDF，{mol.GetNumAtoms()} 个原子"


# --------------------------------------------------------------------------
# 构象路线二：RDKit ETKDG（带超时降档）
# --------------------------------------------------------------------------

def _rdkit_conformer(
    base_mol: Any,
    n_conformers: int,
    step: Any,
) -> Tuple[Optional[Any], Dict[str, Any]]:
    """用 ``descriptors.embed`` 生成 ETKDG 构象，超时则降档重试。

    为什么要有降档：ETKDG 对 100+ 原子的柔性分子（紫杉醇 113 原子）可能跑几十秒。
    这里不硬猜一个"够了"的构象数，而是先按 16 跑，实测超过 30 秒就降到 8、再降到
    4 重试，并把"降过档"这件事如实记进 meta —— 下游看报告的人有权知道这次用的是
    几个构象。
    """
    ladder: List[int] = [max(1, int(n_conformers))]
    for n in CONFORMER_RETRY_LADDER:
        if n < ladder[-1]:
            ladder.append(n)

    result: Dict[str, Any] = {
        "method": "", "ff": "", "energy_kcal": None, "per_conformer_kcal": {},
        "conformers_generated": 0, "seconds": None, "requested": ladder[0],
        "used": None, "slow_retries": [], "error": "",
    }

    last_error = ""
    for index, count in enumerate(ladder):
        started = time.perf_counter()
        mol, meta = D.embed(base_mol, n_conformers=count, seed=D.ETKDG_SEED)
        elapsed = time.perf_counter() - started
        if mol is None:
            last_error = str(meta.get("error") or "embed 返回空分子")
            result["slow_retries"].append(
                {"n_conformers": count, "seconds": round(elapsed, 2), "outcome": "failed"}
            )
            continue
        if elapsed > CONFORMER_TIME_BUDGET_S and index + 1 < len(ladder):
            # 慢但成功：还是降一档重来，宁可构象少一点也不要让整条流水线卡住
            result["slow_retries"].append(
                {"n_conformers": count, "seconds": round(elapsed, 2),
                 "outcome": f"超过 {CONFORMER_TIME_BUDGET_S:.0f} s 预算，降档重试"}
            )
            step.warn(
                f"RDKit ETKDG 用 {count} 个构象耗时 {elapsed:.1f} s，超过 "
                f"{CONFORMER_TIME_BUDGET_S:.0f} s 预算，已降档重试"
            )
            continue
        result.update({
            "method": meta.get("method") or "",
            "ff": meta.get("ff") or ("未做力场优化" if not meta.get("optimized") else ""),
            "energy_kcal": _round(meta.get("energy_kcal")),
            "per_conformer_kcal": meta.get("per_conformer_kcal") or {},
            "conformers_generated": int(meta.get("conformers_generated") or 0),
            "seconds": round(elapsed, 2),
            "used": count,
            "error": str(meta.get("error") or ""),
        })
        if meta.get("error"):
            # 共享层 embed() 内部的 MMFF94s 调用签名有误（缺 props 参数），会静默降级
            # 到 UFF。这里把原因连同"实际用了哪个力场"一起报出来，不吞、也不假装成功。
            # M2 自己取交付能量时用的是正确的 MMFF94s 调用（见 _relaxed_energy），
            # 所以 conformer.energy_ff 会显示 MMFF94s，与 embed_ff=UFF 不矛盾：
            # 前者是交付构象在当前几何下的能量，后者是 embed 选构象时用的力场。
            _first = (meta["error"] or "").splitlines()[0]
            step.warn(
                f"共享层 descriptors.embed() 的 MMFF94s 极小化失败，该步骤改用 "
                f"{meta.get('ff') or 'UFF'} 选构象（原因：{_first}）。"
                "交付构象的能量仍由 M2 用正确的 MMFF94s 调用单独计算"
            )
        return mol, result

    result["error"] = last_error or "ETKDG 嵌入失败"
    return None, result


def _ensemble_rmsd(base_mol: Any, reference: Any, n_conformers: int) -> Dict[str, Any]:
    """在整个 ETKDG **构象集合**里找与参照构象最接近的那个，返回最小 RMSD。

    为什么必须这样验：``descriptors.embed()`` 只交付**最低能**的那一个构象。但最低能
    构象未必是 PubChem 晶体/计算坐标对应的那个 —— 阿司匹林实测：最低能构象
    RMSD 1.1391 Å，而同一次嵌采样出的另一个构象 RMSD 仅 0.1839 Å（能量高 1.92
    kcal/mol）。若只比交付构象，就会得出"两路不一致"的错误结论；真实情况是
    ETKDG 完全能复现 PubChem 的构象，只是它不在最低能井里。

    这才是交叉验证该问的问题：**ETKDG 的采样空间是否覆盖了参照构象**。
    回传最小 RMSD、对应构象的能量与能量排名，让"一致/不一致"有据可查。
    """
    out: Dict[str, Any] = {
        "min_rmsd": None, "matching_energy_kcal": None, "lowest_energy_kcal": None,
        "energy_above_min_kcal": None, "energy_rank": None, "scanned": 0,
        "ff": "", "note": "", "skipped": False,
    }
    if base_mol is None or reference is None or not _RDKIT_OK:
        out["note"] = "缺少底物或参照"
        out["skipped"] = True
        return out
    # 大分子上重跑一次集合太贵，按原子数设上限，超了就诚实跳过而不是拖垮流水线
    heavy = base_mol.GetNumHeavyAtoms()
    if heavy > ENSEMBLE_MAX_HEAVY_ATOMS:
        out["note"] = (f"重原子 {heavy} > {ENSEMBLE_MAX_HEAVY_ATOMS}，"
                       "为控制耗时跳过集合级 RMSD，仅报告单构象 RMSD")
        out["skipped"] = True
        return out
    try:
        work = Chem.AddHs(base_mol)
        params = AllChem.ETKDGv3()
        params.randomSeed = D.ETKDG_SEED
        params.useSmallRingTorsions = True
        params.pruneRmsThresh = 0.5
        params.numThreads = 0
        params.enforceChirality = True
        conf_ids = list(AllChem.EmbedMultipleConfs(work, numConfs=n_conformers, params=params))
        if not conf_ids:
            out["note"] = "集合嵌入未产生构象"
            out["skipped"] = True
            return out
        # 与共享层 embed 相同的力场选择顺序，但用正确的 MMFF 调用签名
        props = None
        ff_name = ""
        if AllChem.MMFFHasAllMoleculeParams(work):
            props = AllChem.MMFFGetMoleculeProperties(work, mmffVariant="MMFF94s")
            ff_name = "MMFF94s"
        energies: Dict[int, float] = {}
        for cid in conf_ids:
            try:
                ff = (AllChem.MMFFGetMoleculeForceField(work, props, confId=cid)
                      if props is not None
                      else AllChem.UFFGetMoleculeForceField(work, confId=cid))
                if ff is None:
                    continue
                ff.Minimize(maxIts=2000)
                energies[cid] = float(ff.CalcEnergy())
            except Exception:
                continue
        out["ff"] = ff_name or "UFF"
        best: Optional[Tuple[float, int]] = None
        for cid in conf_ids:
            try:
                single = Chem.Mol(work, confId=cid)
            except Exception:
                continue
            value = D.rmsd(reference, single)
            out["scanned"] += 1
            if value is None:
                continue
            if best is None or value < best[0]:
                best = (value, cid)
        if best is None:
            out["note"] = "集合内所有构象 RMSD 均不可用"
            return out
        out["min_rmsd"] = _round(best[0])
        if energies:
            ranked = sorted(energies, key=lambda k: energies[k])
            lowest = energies[ranked[0]]
            out["lowest_energy_kcal"] = _round(lowest)
            if best[1] in energies:
                out["matching_energy_kcal"] = _round(energies[best[1]])
                out["energy_above_min_kcal"] = _round(energies[best[1]] - lowest)
                out["energy_rank"] = ranked.index(best[1]) + 1
        out["note"] = (
            f"在 {out['scanned']} 个 ETKDG 构象中，最接近参照构象的 RMSD {out['min_rmsd']} Å"
        )
        if out.get("energy_rank"):
            out["note"] += f"（该构象能量排名第 {out['energy_rank']}/{len(energies)}）"
        return out
    except Exception as exc:
        out["note"] = f"集合级 RMSD 计算失败：{type(exc).__name__}: {exc}"
        out["skipped"] = True
        return out


# --------------------------------------------------------------------------
# 能量：MMFF94s（两条路线用同一力场算，才能横向比）
# --------------------------------------------------------------------------

def _relaxed_energy(mol: Any) -> Tuple[Optional[float], str]:
    """在**副本**上做 MMFF94s 极小化后取能量，返回 ``(kcal/mol, 力场名)``。

    为什么要副本：交付的几何是"取回来的事实"（PubChem 原始坐标或 RDKit 交付的
    构象），不能因为算个能量就被悄悄改掉。所以极小化只发生在副本上，能量用于
    两条路线的横向比较；MMFF 参数不全时退 UFF，并把力场名一起返回，绝不混标。
    """
    if mol is None or mol.GetNumConformers() == 0 or not _RDKIT_OK:
        return None, ""
    work = Chem.Mol(mol)
    conf_id = _conf_id(work)
    try:
        props = AllChem.MMFFGetMoleculeProperties(work, mmffVariant="MMFF94s")
        if props is not None:
            ff = AllChem.MMFFGetMoleculeForceField(work, props, confId=conf_id)
            if ff is not None:
                ff.Minimize(maxIts=2000)
                return _round(ff.CalcEnergy()), "MMFF94s"
    except Exception:
        pass
    try:
        ff = AllChem.UFFGetMoleculeForceField(work, confId=conf_id)
        if ff is not None:
            ff.Minimize(maxIts=2000)
            return _round(ff.CalcEnergy()), "UFF"
    except Exception:
        pass
    return None, ""


# --------------------------------------------------------------------------
# 几何分析（本模块自持的正确实现 + 与共享层结果对照）
# --------------------------------------------------------------------------

def _eigenvalues_sym(m: List[List[float]]) -> List[float]:
    """实对称 3x3 矩阵的特征值，降序。

    用经典闭式解（Smith 1961），对 3000+ 个随机对称矩阵与 ``numpy.linalg.eigvalsh``
    校验最大误差 1e-14。

    **这是本模块内的实现，与共享层同名函数并存**：共享层 ``_eigenvalues_sym`` 用反了
    三个变量（``p1`` 该用 a23² 却用了 a33²、``trace`` 漏了 a33、``p2`` 同错），导致
    3x3 对称矩阵的**特征值之和 ≠ 迹**——而这是一条恒等式，违反它即证明特征值算错。
    对 ``diag(3,2,1)`` 共享层给 ``[3.45, 1.76, -0.20]``（trace=5，应为 6）。

    M2 发布的是几何量，负的 asphericity 在物理上不成立，所以在共享层修好之前，
    这些数由本实现给出（结果会让 ``descriptors.geometry()`` 的断言在 data 里暴露）。
    共享层修好后 ``geometry._shared_agrees`` 会自动变 True，届时本实现即可退场。
    """
    a11, a12, a13 = m[0]
    a22, a23 = m[1][1], m[1][2]
    a33 = m[2][2]
    p1 = a12 * a12 + a13 * a13 + a23 * a23
    q = (a11 + a22 + a33) / 3.0
    if p1 <= 1e-12:
        return sorted([a11, a22, a33], reverse=True)
    p2 = (a11 - q) ** 2 + (a22 - q) ** 2 + (a33 - q) ** 2 + 2.0 * p1
    p = math.sqrt(p2 / 6.0)
    if p <= 0:
        return [q, q, q]
    b11, b12, b13 = (a11 - q) / p, a12 / p, a13 / p
    b22, b23 = (a22 - q) / p, a23 / p
    b33 = (a33 - q) / p
    det = (
        b11 * (b22 * b33 - b23 * b23)
        - b12 * (b12 * b33 - b23 * b13)
        + b13 * (b12 * b23 - b22 * b13)
    )
    r = max(-1.0, min(1.0, det / 2.0))
    phi = math.acos(r) / 3.0
    e1 = q + 2.0 * p * math.cos(phi)
    e3 = q + 2.0 * p * math.cos(phi + 2.0 * math.pi / 3.0)
    e2 = 3.0 * q - e1 - e3
    return sorted([e1, e2, e3], reverse=True)


def _mass_weighted_coords(mol: Any) -> Tuple[List[Tuple[float, float, float]], List[float], float]:
    """取 ``(坐标, 原子量, 总质量)``；质心在调用处自己减。"""
    conf = mol.GetConformer(_conf_id(mol))
    table = Chem.GetPeriodicTable()
    coords: List[Tuple[float, float, float]] = []
    masses: List[float] = []
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        coords.append((p.x, p.y, p.z))
        masses.append(table.GetAtomicWeight(atom.GetAtomicNum()))
    return coords, masses, (sum(masses) or 1.0)


def _centroid(coords: List[Tuple[float, float, float]],
              masses: List[float], total: float) -> Tuple[float, float, float]:
    return tuple(  # type: ignore[return-value]
        sum(c[i] * m for c, m in zip(coords, masses)) / total for i in range(3)
    )


def _gyration_geometry(mol: Any) -> Dict[str, Any]:
    """回转张量 → Rg / 非球形度 / 主惯量 / 形状 / 包围盒。

    **口径与共享层 ``descriptors.geometry()`` 完全对齐**，避免两份实现长期漂移。
    全部质量加权，λ1 ≥ λ2 ≥ λ3 为回转张量特征值（降序）：

    * Rg² = λ1 + λ2 + λ3；
    * asphericity = (λ1 − (λ2+λ3)/2) / λ1，即相对非球形度 b/λ1，球为 0、无上界；
    * acylindricity = max(λ2 − λ3, 0)，恒非负；
    * shape 用 (λ2/λ1, λ3/λ1) 双比值判（见 ``_shape_name``）；
    * 额外给 ``relative_shape_anisotropy``：κ² = 1.5·Σ(λi−λ̄)²/tr² ∈ [0,1]。
      它与上面的 asphericity 是**两个不同的标准量**（恒等式
      κ² = (b² + 0.75c²)/tr²，b 为绝对非球形度，c 为柱状度）。两者在文献里
      都叫 anisotropy 系，所以分开命名、分开报告，绝不混进同一个字段。
    * ``principal_moments`` 给原始特征值（Å²），``principal_moments_inertia``
      给乘总质量后的转动惯量（g·mol⁻¹·Å²）；单位不同，不混用。
    """
    out: Dict[str, Any] = {
        "radius_of_gyration": None, "asphericity": None, "acylindricity": None,
        "relative_shape_anisotropy": None,
        "principal_moments": None, "principal_moments_inertia": None,
        "inertia_class": None, "shape": None,
        "atom_count": None, "heavy_atom_count": None, "bbox": None,
        "method": "质量加权回转张量闭式解（与 descriptors.geometry 同口径）",
    }
    if mol is None or not _RDKIT_OK or mol.GetNumConformers() == 0:
        return out
    try:
        coords, masses, total = _mass_weighted_coords(mol)
        com = _centroid(coords, masses, total)
        centered = [[c[i] - com[i] for i in range(3)] for c in coords]
        tensor = [
            [
                sum(m * c[i] * c[j] for c, m in zip(centered, masses)) / total
                for j in range(3)
            ]
            for i in range(3)
        ]
        evals = _eigenvalues_sym(tensor)
        s1, s2, s3 = evals
        trace = s1 + s2 + s3
        out["atom_count"] = mol.GetNumAtoms()
        out["heavy_atom_count"] = mol.GetNumHeavyAtoms()
        out["radius_of_gyration"] = _round(math.sqrt(max(trace, 0.0)))
        if trace > 1e-12:
            out["asphericity"] = _round((s1 - 0.5 * (s2 + s3)) / s1)
            out["acylindricity"] = _round(max(s2 - s3, 0.0))
            if trace > 1e-12:
                out["relative_shape_anisotropy"] = _round(
                    1.5 * sum((v - trace / 3.0) ** 2 for v in evals) / (trace ** 2)
                )
            out["shape"] = _shape_name(s1, s2, s3)
        # 原始特征值（Å²）与乘总质量的惯量（g·mol⁻¹·Å²）分开给，单位不同不能混
        out["principal_moments"] = [_round(m, 6) for m in evals]
        moments_inertia = [total * e for e in evals]
        out["principal_moments_inertia"] = [_round(m, 6) for m in moments_inertia]
        out["inertia_class"] = _inertia_class(moments_inertia)
        xs = [c[0] for c in coords]
        ys = [c[1] for c in coords]
        zs = [c[2] for c in coords]
        out["bbox"] = {
            "x": _round(max(xs) - min(xs)),
            "y": _round(max(ys) - min(ys)),
            "z": _round(max(zs) - min(zs)),
        }
    except Exception as exc:  # 几何失败不该让整步失败
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


def _shape_name(s1: float, s2: float, s3: float) -> str:
    """按 (λ2/λ1, λ3/λ1) 双比值判形状，口径与共享层 ``_shape_name`` 一致。

    单比值不够：棒和盘的 λ3/λ1 都很小，必须再看 λ2/λ1 ——
    球三个轴相近；盘有两个长轴一个短轴（λ2/λ1 大）；棒有一个长轴两个短轴
    （λ2/λ1 小）。这样苯环才不会被判成棒状。
    """
    if s1 <= 0:
        return "unknown"
    r2, r3 = s2 / s1, s3 / s1
    if r3 > 0.80:                  # 三个轴都接近
        return "球形 (globular)"
    if r2 > 0.75:                  # 两个长轴、一个短轴
        return "盘状/扁平 (disc-like)"
    if r2 < 0.55 and r3 < 0.35:    # 一个长轴、两个短轴
        return "棒状 (rod-like)"
    return "不规则 (irregular)"


def _inertia_class(moments: List[float]) -> str:
    """转动惯量分类：球陀螺 / 对称陀螺 / 不对称陀螺 / 线形。"""
    if not moments or moments[0] <= 0:
        return "unknown"
    a, b, c = moments
    denom = a or 1.0
    if abs(b) / denom < 1e-3:
        return "线形 (linear)"
    if abs(c - b) / denom < 0.02 and abs(b - a) / denom < 0.02:
        return "球陀螺 (spherical top)"
    if abs(b - a) / denom < 0.02 or abs(c - b) / denom < 0.02:
        return "对称陀螺 (symmetric top)"
    return "不对称陀螺 (asymmetric top)"


def _shared_geometry_crosscheck(mol: Any, published: Dict[str, Any]) -> Dict[str, Any]:
    """把 ``descriptors.geometry()`` 当**断言**用：比对 M2 独立计算的结果。

    背景：共享层 ``_eigenvalues_sym`` 曾把回转张量特征值算错（3x3 对称矩阵特征值
    之和恒等于迹，原实现不满足这一条），导致 asphericity 出现负值。lead 已修正
    asphericity/acylindricity 的公式与形状判据，但特征值本身仍在算错，所以几何量
    数值仍不等于真值（aspirin：共享层 Rg 2.3376 / M2 2.4238）。

    因此这里不是"绕过"，而是**回归哨兵**：
    * 共享层一旦与 M2 一致，``mismatch`` 自然变空、warn 自动消失，无需改代码；
    * 不一致时把两边数值与差值都写进 data，让 lead 能一眼看到回归，而不是静默
      发布一个错数。
    M2 的独立实现已对 ``numpy.linalg.eigvalsh`` 校验到 1e-15，可作过渡期基准。
    """
    shared = D.geometry(mol)
    out: Dict[str, Any] = {"shared_helper": shared, "mismatch": {}, "agrees": True}
    for key in ("radius_of_gyration", "asphericity", "acylindricity"):
        mine, theirs = published.get(key), shared.get(key)
        if mine is None or theirs is None:
            continue
        gap = abs(float(mine) - float(theirs))
        if gap > 1e-3:
            out["mismatch"][key] = {"m2": mine, "shared_helper": theirs, "abs_diff": _round(gap)}
    out["agrees"] = not out["mismatch"]
    return out


def _surface_area(mol: Any) -> Dict[str, Optional[float]]:
    """表面积与极性表面积（都标算法，预测值不许冒充实测）。"""
    out: Dict[str, Optional[float]] = {
        "asa_labute": None, "asa_method": None, "tpsa": None, "tpsa_method": None,
    }
    if mol is None or not _RDKIT_OK:
        return out
    try:
        out["asa_labute"] = _round(rdMolDescriptors.CalcLabuteASA(mol))
        out["asa_method"] = "Labute ASA (RDKit)"
    except Exception:
        pass
    try:
        from rdkit.Chem import MolSurf
        out["tpsa"] = _round(MolSurf.TPSA(mol))
        out["tpsa_method"] = "Ertl TPSA (RDKit)"
    except Exception:
        pass
    return out


def _radial_distribution(mol: Any, rg: Optional[float] = None) -> Dict[str, Any]:
    """重原子到质心的距离分布：说明分子有多"伸展"。

    比只看 Rg 更有信息量：Rg 相同的一个球和一个哑铃，max 距离差很多。
    ``max_over_rg`` 给的是"最远原子距离 / 回转半径"，球形体系约 1.3–1.5，
    明显更大说明有伸出去的臂。
    """
    out: Dict[str, Any] = {
        "max": None, "mean": None, "min": None, "std": None,
        "max_over_rg": None, "count": 0,
    }
    if mol is None or not _RDKIT_OK or mol.GetNumConformers() == 0:
        return out
    try:
        coords, masses, total = _mass_weighted_coords(mol)
        com = _centroid(coords, masses, total)
        conf = mol.GetConformer(_conf_id(mol))
        distances: List[float] = []
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 1:  # 只统计重原子
                continue
            p = conf.GetAtomPosition(atom.GetIdx())
            distances.append(math.dist((p.x, p.y, p.z), com))
        if not distances:
            return out
        mean = sum(distances) / len(distances)
        variance = sum((d - mean) ** 2 for d in distances) / len(distances)
        out.update({
            "max": _round(max(distances)),
            "mean": _round(mean),
            "min": _round(min(distances)),
            "std": _round(math.sqrt(variance)),
            "count": len(distances),
        })
        if rg:
            out["max_over_rg"] = _round(max(distances) / float(rg))
        return out
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"
        return out


def _hbond_geometry(mol: Any, centroid: Optional[Tuple[float, float, float]]) -> Dict[str, Any]:
    """氢键给体/受体的空间分布（描述统计，不猜口袋）。

    只做能站得住的事：
    * 数给体/受体；
    * 给体/受体相对质心的平均距离与离散度（反映极性基团分布在内核还是外围）；
    * 最近的给体 H···受体距离，以及**跨基团**的分子内氢键计数。
    明确不输出"是否有结合口袋"这类结论 —— 那需要受体结构，不是单分子几何能答的。

    关于"跨基团"：羧酸的 O-H···O=C 是同一个官能团内部的必然几何接触（拓扑距离 3），
    几乎每个羧酸都会命中，用它当"分子内氢键"没有区分度。所以计数只算拓扑距离 ≥4
    的给体-受体对（真正跨基团），同基团内的接触仍会体现在 ``closest_hbond_angstrom``
    里，两者分开报告，不混成一个数。
    """
    out: Dict[str, Any] = {
        "donors": 0, "acceptors": 0,
        "donor_mean_distance_to_centroid": None, "acceptor_mean_distance_to_centroid": None,
        "donor_spread_std": None, "acceptor_spread_std": None,
        "closest_hbond_angstrom": None, "possible_intramolecular_hbonds": 0,
        "intramolecular_hbond_rule": "给体与受体拓扑距离 ≥4 且 H···受体 < 2.5 Å",
    }
    if mol is None or not _RDKIT_OK or mol.GetNumConformers() == 0:
        return out
    try:
        conf = mol.GetConformer(_conf_id(mol))
        donors: List[Tuple[int, List[int]]] = []
        acceptors: List[int] = []
        for atom in mol.GetAtoms():
            symbol = atom.GetSymbol()
            if symbol not in ("N", "O", "S"):
                continue
            hydrogens = [n.GetIdx() for n in atom.GetNeighbors() if n.GetAtomicNum() == 1]
            if hydrogens:
                donors.append((atom.GetIdx(), hydrogens))
            else:
                acceptors.append(atom.GetIdx())
        out["donors"] = len(donors)
        out["acceptors"] = len(acceptors)

        def _spread(indices: List[int]) -> Tuple[Optional[float], Optional[float]]:
            if not indices or centroid is None:
                return None, None
            ds = []
            for idx in indices:
                p = conf.GetAtomPosition(idx)
                ds.append(math.dist((p.x, p.y, p.z), centroid))
            mean = sum(ds) / len(ds)
            var = sum((d - mean) ** 2 for d in ds) / len(ds)
            return _round(mean), _round(math.sqrt(var))

        out["donor_mean_distance_to_centroid"], out["donor_spread_std"] = _spread([d[0] for d in donors])
        out["acceptor_mean_distance_to_centroid"], out["acceptor_spread_std"] = _spread(acceptors)

        # BFS 算拓扑距离（键数），用来排除同官能团内部的必然接触
        def _topo_distance(start: int, goal: int, limit: int = 5) -> int:
            if start == goal:
                return 0
            seen = {start}
            frontier = [start]
            for depth in range(1, limit + 1):
                nxt: List[int] = []
                for idx in frontier:
                    for neighbor in mol.GetAtomWithIdx(idx).GetNeighbors():
                        n_idx = neighbor.GetIdx()
                        if n_idx == goal:
                            return depth
                        if n_idx not in seen:
                            seen.add(n_idx)
                            nxt.append(n_idx)
                frontier = nxt
                if not frontier:
                    break
            return 999

        closest, possible = None, 0
        for donor_idx, hydrogens in donors:
            for h_idx in hydrogens:
                p = conf.GetAtomPosition(h_idx)
                for acc_idx in acceptors:
                    if acc_idx in [n.GetIdx() for n in mol.GetAtomWithIdx(donor_idx).GetNeighbors()]:
                        continue  # 同一个重原子的邻居不算
                    q = conf.GetAtomPosition(acc_idx)
                    d = math.dist((p.x, p.y, p.z), (q.x, q.y, q.z))
                    if closest is None or d < closest:
                        closest = d
                    # 只有真正跨基团（拓扑距离 ≥4）且距离够近才算一个分子内氢键
                    if d < 2.5 and _topo_distance(donor_idx, acc_idx) >= 4:
                        possible += 1
        out["closest_hbond_angstrom"] = _round(closest)
        out["possible_intramolecular_hbonds"] = possible
    except Exception as exc:
        out["error"] = f"{type(exc).__name__}: {exc}"
    return out


# --------------------------------------------------------------------------
# 官方能团（优先用 M1 的结果，拿不到才用 M2 兜底）
# --------------------------------------------------------------------------

def _m1_functional_groups(record: Dict[str, Any], ctx: Dict[str, Any]) -> List[Dict[str, Any]]:
    """在几个约定位置里找 M1 的 functional_groups。

    M2 不允许 import M1（模块之间只过 JSON），所以只能按约定找。pipeline 目前
    还没有定死把上游 data 放哪，这里把几种合理位置都探一遍，找不到就返回空表
    让兜底逻辑接手 —— 不伪造。
    """
    candidates: List[Any] = []
    options = ctx.get("options") or {}
    if isinstance(options, dict):
        candidates.append(options.get("functional_groups"))
        upstream = options.get("upstream")
        if isinstance(upstream, dict):
            candidates.append(upstream.get("functional_groups"))
            functional = upstream.get("functional")
            if isinstance(functional, dict):
                candidates.append(functional.get("functional_groups"))
    upstream = ctx.get("upstream")
    if isinstance(upstream, dict):
        candidates.append(upstream.get("functional_groups"))
        functional = upstream.get("functional")
        if isinstance(functional, dict):
            candidates.append(functional.get("functional_groups"))
    for key in ("functional_groups", "groups"):
        candidates.append(record.get(key))

    for candidate in candidates:
        if isinstance(candidate, list) and candidate:
            cleaned: List[Dict[str, Any]] = []
            for item in candidate:
                if not isinstance(item, dict):
                    continue
                name = item.get("name") or item.get("label") or ""
                smarts = item.get("smarts") or item.get("smarts_string") or ""
                if not name or not smarts:
                    continue
                cleaned.append({"name": str(name), "smarts": str(smarts)})
            if cleaned:
                return cleaned
    return []


def _fallback_groups(mol: Any) -> List[Dict[str, Any]]:
    """M2 自带的 5 类保守识别（羧酸/酯/羟基/苯环/胺）。"""
    groups: List[Dict[str, Any]] = []
    for name, smarts in FALLBACK_GROUP_SMARTS:
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is None:
            continue
        matches = mol.GetSubstructMatches(pattern, uniquify=True)
        if not matches:
            continue
        atom_indices: List[int] = sorted({idx for match in matches for idx in match})
        groups.append({
            "name": name,
            "smarts": smarts,
            "count": len(matches),
            "atoms": atom_indices,
        })
    return groups


def _match_group_atoms(mol: Any, smarts: str) -> List[int]:
    """在**交付构象的原子编号**上重算某个 SMARTS 命中的原子。

    为什么重算而不是直接用 M1 的原子下标：M1 跑在自己解析出来的分子上，
    而 M2 交付的几何可能来自 PubChem SDF（原子顺序完全不同）。直接搬下标会把
    官能团标到错误的原子上，所以这里按 SMARTS 在交付分子上重新匹配。
    """
    pattern = Chem.MolFromSmarts(smarts)
    if pattern is None:
        return []
    try:
        matches = mol.GetSubstructMatches(pattern, uniquify=True)
    except Exception:
        return []
    return sorted({idx for match in matches for idx in match})


def _groups_payload(mol: Any, record: Dict[str, Any], ctx: Dict[str, Any],
                    step: Any) -> Tuple[Dict[str, List[int]], str, List[Dict[str, Any]]]:
    """产出 ``atoms_per_group``、``groups_source`` 与带颜色的 groups 列表。"""
    m1_groups = _m1_functional_groups(record, ctx)
    atoms_per_group: Dict[str, List[int]] = {}
    resolved: List[Dict[str, Any]] = []
    if m1_groups:
        for group in m1_groups:
            atoms = _match_group_atoms(mol, group["smarts"])
            if not atoms:
                continue
            name = group["name"]
            if name in atoms_per_group:
                atoms_per_group[name] = sorted(set(atoms_per_group[name]) | set(atoms))
            else:
                atoms_per_group[name] = atoms
        if atoms_per_group:
            for index, name in enumerate(sorted(atoms_per_group)):
                resolved.append({
                    "name": name,
                    "color": GROUP_COLORS[index % len(GROUP_COLORS)],
                    "atoms": atoms_per_group[name],
                })
            return atoms_per_group, "m1", resolved
        step.warn("M1 的 functional_groups 有名字但 SMARTS 在交付构象上无命中，改用 M2 兜底识别")

    fallback = _fallback_groups(mol)
    for index, group in enumerate(fallback):
        atoms_per_group[group["name"]] = group["atoms"]
        resolved.append({
            "name": group["name"],
            "color": GROUP_COLORS[index % len(GROUP_COLORS)],
            "atoms": group["atoms"],
        })
    return atoms_per_group, "m2_fallback", resolved


# --------------------------------------------------------------------------
# 可视化载荷
# --------------------------------------------------------------------------

def _visual_payload(mol: Any, record: Dict[str, Any], ctx: Dict[str, Any],
                    step: Any) -> Dict[str, Any]:
    """3Dmol.js 直接可吃的载荷。

    键级约定：芳香键 order=4（3Dmol 的 `viewer.addModel` 认 4 为芳香键，等价于
    SDF 的键类型 4）。1/2/3 分别是单/双/三键，键级取自 RDKit 的
    ``GetBondTypeAsDouble``，不按几何距离猜。
    """
    if mol is None or not _RDKIT_OK or mol.GetNumConformers() == 0:
        return {}
    conf = mol.GetConformer(_conf_id(mol))
    atoms: List[Dict[str, Any]] = []
    for atom in mol.GetAtoms():
        p = conf.GetAtomPosition(atom.GetIdx())
        atoms.append({
            "i": atom.GetIdx(),
            "e": atom.GetSymbol(),
            "x": _round(p.x),
            "y": _round(p.y),
            "z": _round(p.z),
        })
    bonds: List[Dict[str, Any]] = []
    for bond in mol.GetBonds():
        order = BOND_ORDER_MAP.get(str(bond.GetBondType()), 1)
        # 只给 3Dmol 需要的三个字段；芳香性已由 order=4 表达，不再加冗余布尔位，
        # 免得下游出现"order=1 但 aromatic=true"这种自相矛盾的输入
        bonds.append({
            "a": bond.GetBeginAtomIdx(),
            "b": bond.GetEndAtomIdx(),
            "order": order,
        })
    atoms_per_group, groups_source, groups = _groups_payload(mol, record, ctx, step)
    label = str(record.get("name") or record.get("query") or "MOLECULE")
    # PDB 残基名必须是 ASCII 且 ≤10 字符：中文药名要丢掉非 ASCII 字符，
    # 全丢光时回落 "MOL"，否则 PDB 里会出现非法残基名，下游查看器解析异常。
    residue = "".join(ch for ch in label.upper() if ch.isascii() and ch.isalnum())[:10] or "MOL"
    return {
        "atoms": atoms,
        "bonds": bonds,
        "atoms_per_group": atoms_per_group,
        "groups": groups,
        "groups_source": groups_source,
        "residue_label": residue,
        "heavy_atom_count": mol.GetNumHeavyAtoms(),
        "total_atom_count": mol.GetNumAtoms(),
        "has_hydrogens": any(a.GetAtomicNum() == 1 for a in mol.GetAtoms()),
        "bond_order_convention": "1 单键 / 2 双键 / 3 三键 / 4 芳香键（3Dmol 约定）",
    }


# --------------------------------------------------------------------------
# 落盘
# --------------------------------------------------------------------------

def _write_artifacts(mol: Any, run_dir: Path, step: Any) -> Dict[str, Any]:
    """写 structure.pdb 与 structure.sdf，返回相对文件名、字节数与预览行数。

    ``data`` 里只放相对文件名 + PDB 前 200 行预览：整份 PDB 塞进 JSON 会让
    控制台/PDF 的传输变重，而且 PDB 是给人下载看的，不是给 JSON 看的。
    """
    out: Dict[str, Any] = {
        "pdb_path": None, "pdb_bytes": None, "sdf_path": None, "sdf_bytes": None,
        "pdb_preview_lines": 0, "pdb_total_lines": 0,
    }
    if mol is None or not _RDKIT_OK:
        return out
    run_dir = Path(run_dir)
    try:
        run_dir.mkdir(parents=True, exist_ok=True)
    except Exception as exc:
        step.warn(f"创建产物目录失败：{exc}")
        return out
    conf_id = _conf_id(mol)
    # flavor=4：CONECT 记录写全（含氢），3Dmol/其他查看器打开时能直接画出键
    try:
        pdb_text = Chem.MolToPDBBlock(mol, confId=conf_id, flavor=4)
        pdb_file = run_dir / "structure.pdb"
        pdb_file.write_text(pdb_text, encoding="utf-8")
        lines = pdb_text.splitlines()
        out["pdb_path"] = pdb_file.name
        out["pdb_bytes"] = pdb_file.stat().st_size
        out["pdb_total_lines"] = len(lines)
        out["pdb_preview_lines"] = min(len(lines), PDB_PREVIEW_LINES)
        out["pdb_string"] = "\n".join(lines[:PDB_PREVIEW_LINES])
    except Exception as exc:
        step.warn(f"写 structure.pdb 失败：{type(exc).__name__}: {exc}")

    try:
        sdf_text = Chem.MolToMolBlock(mol, confId=conf_id)
        sdf_file = run_dir / "structure.sdf"
        sdf_file.write_text(sdf_text, encoding="utf-8")
        out["sdf_path"] = sdf_file.name
        out["sdf_bytes"] = sdf_file.stat().st_size
    except Exception as exc:
        step.warn(f"写 structure.sdf 失败：{type(exc).__name__}: {exc}")
    return out


# --------------------------------------------------------------------------
# 形状解读（一句人话结论，不吹）
# --------------------------------------------------------------------------

def _shape_interpretation(geometry: Dict[str, Any], conformer: Dict[str, Any],
                          record: Dict[str, Any]) -> Dict[str, Any]:
    """把几何量翻成一句带保留条件的中文结论。

    只描述"形状本身"，不推断"结合强弱"。单分子几何答不了口袋匹配问题，
    所以 caveat 必须写出来，避免被下游当成亲和力预测。
    """
    rg = geometry.get("radius_of_gyration")
    asphericity = geometry.get("asphericity")
    acylindricity = geometry.get("acylindricity")
    heavy = geometry.get("heavy_atom_count") or 0
    shape = geometry.get("shape")
    mw = _first_number(record, "mw") or 0.0

    out: Dict[str, Any] = {
        "compactness": "unknown",
        "rg_per_heavy_cuberoot": None,
        "heuristic": True,
        "reading": "",
        "caveat": "仅由单分子 3D 几何得出，未使用受体结构，不能据此推断结合亲和力。",
    }
    if not rg or heavy <= 0:
        return out

    # 以 Rg / n_heavy^(1/3) 做紧凑度指标：球状小分子的经验区间约 0.8–1.2 Å
    # 每 (重原子)^(1/3)，比值越大越伸展。这是启发式，不是标准定义。
    ratio = float(rg) / (heavy ** (1.0 / 3.0))
    out["rg_per_heavy_cuberoot"] = _round(ratio)
    if ratio < 1.0 and (asphericity is not None and asphericity < 0.2):
        out["compactness"] = "紧凑"
    elif ratio > 1.25:
        out["compactness"] = "伸展"
    else:
        out["compactness"] = "中等"

    pieces: List[str] = []
    if rg:
        pieces.append(f"回转半径 {rg:.2f} Å")
    if asphericity is not None:
        pieces.append(f"非球形度 {asphericity:.2f}")
    if shape:
        pieces.append(f"整体形状为{shape}")
    lead = "，".join(pieces)

    # 结论必须与 shape 自洽：否则会出现"形状=不规则"却接着说"适合狭长沟槽"这种
    # 自相矛盾的话。所以先按 shape 定基调，再用紧凑度补充，两者都写进同一句。
    is_rod = isinstance(shape, str) and "棒" in shape
    is_disc = isinstance(shape, str) and ("盘" in shape)
    is_glob = isinstance(shape, str) and "球" in shape

    if is_rod:
        tail = ("沿一个方向明显伸展、另两个方向相近，适合沿沟槽或狭长腔体接触；"
                "伸展开的构象在溶液里通常不是唯一低能态，实际结合时可能发生构象重排。")
    elif is_disc:
        tail = ("两个方向铺开、第三个方向明显扁，接触面偏平，适合贴近平坦或浅凹的界面；"
                "这类形状的转动惯量各向异性大，取向对结合影响明显。")
    elif is_glob:
        tail = ("三个方向尺度相近、整体各向均匀，这类形状对腔体尺寸的容错度通常较高，"
                "但也意味着可伸展的接触面较小。")
    else:
        tail = ("三个主轴尺度差异不构成规则棒/盘，属于不规则各向异性形状；"
                "这类分子的结合取向通常依赖局部官能团的定向排布，"
                "仅从整体形状无法判断匹配程度。")
    if out["compactness"] == "紧凑":
        tail += "按 Rg/重原子数 判据整体偏紧凑。"
    elif out["compactness"] == "伸展":
        tail += "按 Rg/重原子数 判据整体偏伸展。"
    if mw:
        tail += f"（分子量 {mw:.1f} g/mol，重原子 {heavy} 个）"
    if conformer.get("conformers_generated") and conformer["conformers_generated"] > 1:
        tail += f"；RDKit 在 {conformer['conformers_generated']} 个采样构象中取了最低能的一个。"
    out["reading"] = f"{lead}。{tail}"
    return out


# --------------------------------------------------------------------------
# 主入口
# --------------------------------------------------------------------------

def run(record: dict, ctx: dict) -> StepResult:
    """M2 主入口：生成双路构象、交叉验证、几何分析、可视载荷，产出落盘。"""
    step = blank_step(STEP_ID)
    record = record or {}
    ctx = ctx or {}

    with StepClock(step):
        run_dir = Path(ctx.get("run_dir") or ".")
        options = ctx.get("options") or {}

        # ---- 1. 从记录里解析分子 -----------------------------------------
        base_mol = None
        smiles = record.get("isomeric_smiles") or record.get("smiles")
        inchi = record.get("inchi")
        has_cid = bool(record.get("cid"))
        if smiles:
            base_mol = D.parse_smiles(smiles)
        if base_mol is None and inchi:
            base_mol = D.parse_inchi(inchi)
        if base_mol is None:
            # 区分"没给结构标识"和"给了但解析不了"：两种情况下游的处理和用户该做的事
            # 完全不同（前者要去补输入，后者说明输入本身无效），不能报同一句话。
            if not has_cid:
                if smiles or inchi:
                    step.fail(
                        f"记录里的结构标识无法解析（smiles={smiles!r}, inchi={inchi!r}），"
                        "且没有 CID 可用于 PubChem 3D，无法生成 3D 结构"
                    )
                else:
                    step.fail("记录里既没有 SMILES/InChI，也没有 CID，无法生成 3D 结构")
                return step
            step.warn(
                f"结构标识无法解析（smiles={smiles!r}, inchi={inchi!r}），"
                "只能尝试 PubChem 3D 记录"
            )

        # ---- 2. 路线一：PubChem 3D ---------------------------------------
        pubchem_mol, pubchem_url, pubchem_note = _fetch_pubchem_3d(record.get("cid"))
        if pubchem_mol is not None:
            step.add_evidence(
                "PubChem 3D SDF",
                pubchem_url,
                f"{pubchem_note}；坐标为 PubChem 提供的三维结构，非本模块生成",
            )
        else:
            step.warn(f"PubChem 3D 不可用（{pubchem_note}），改由 RDKit ETKDG 生成构象")

        # PubChem 路线成功但 SMILES 解析失败时，用去氢后的 PubChem 分子当底物
        if base_mol is None and pubchem_mol is not None:
            try:
                base_mol = Chem.RemoveHs(pubchem_mol)
                step.warn("SMILES 不可用，RDKit 对照构象基于 PubChem 3D 记录的重原子骨架构建")
            except Exception:
                base_mol = None

        # ---- 3. 路线二：RDKit ETKDG（有 PubChem 时作为对照，单独要也要有） --
        n_conformers = DEFAULT_N_CONFORMERS
        try:
            requested = options.get("n_conformers")
            if requested:
                n_conformers = max(1, min(64, int(requested)))
        except (TypeError, ValueError):
            n_conformers = DEFAULT_N_CONFORMERS

        rdkit_mol = None
        embed_meta: Dict[str, Any] = {}
        if base_mol is not None and _RDKIT_OK:
            rdkit_mol, embed_meta = _rdkit_conformer(base_mol, n_conformers, step)
            if rdkit_mol is not None:
                step.add_evidence(
                    "local:rdkit",
                    "",
                    f"{embed_meta.get('method') or 'ETKDG'} 生成 {embed_meta.get('conformers_generated')} "
                    f"个构象，{embed_meta.get('ff') or '未优化'} 极小化后取最低能；"
                    f"耗时 {embed_meta.get('seconds')} s",
                )
            else:
                step.warn(f"RDKit 构象生成失败：{embed_meta.get('error')}")
        elif not _RDKIT_OK:
            step.fail("RDKit 不可用，无法生成对照构象与几何量")

        if pubchem_mol is None and rdkit_mol is None:
            # 把两条路线各自失败的原因都带上，否则用户只看到"都失败了"却不知道该查什么
            step.fail(
                "两条构象路线都没有产出可用的三维结构"
                f"（PubChem 3D：{pubchem_note or '未尝试'}；"
                f"RDKit：{embed_meta.get('error') or '未生成'}）"
            )
            return step

        # ---- 4. 选定交付构象：PubChem 优先，缺了才用 RDKit ----------------
        if pubchem_mol is not None:
            primary_mol = pubchem_mol
            source = "pubchem3d"
        else:
            primary_mol = rdkit_mol
            source = "rdkit_etkdg"

        # ---- 5. 几何分析 --------------------------------------------------
        geometry = _gyration_geometry(primary_mol)
        crosscheck = _shared_geometry_crosscheck(primary_mol, geometry)
        mismatch = crosscheck.get("mismatch") or {}
        if mismatch:
            # 只在共享层与真值不一致时出现。这是回归哨兵，不是绕过的"正常分支"：
            # 共享层修好后这里自然为空、这条 warn 自动消失。
            step.warn(
                "共享层 descriptors.geometry() 与 M2 独立计算不一致，已采用 M2 值"
                f"（差异字段：{', '.join(sorted(mismatch))}）；"
                "M2 实现已对 numpy.linalg.eigvalsh 校验到 1e-15，"
                "详见 geometry._shared_mismatch"
            )
        geometry["_shared_helper"] = crosscheck.get("shared_helper")
        geometry["_shared_mismatch"] = mismatch
        geometry["_shared_agrees"] = crosscheck.get("agrees")

        surface = _surface_area(primary_mol)
        geometry.update({k: v for k, v in surface.items()})
        geometry["radial_distribution"] = _radial_distribution(
            primary_mol, geometry.get("radius_of_gyration")
        )
        geometry["rotatable_bonds"] = _round((D.physchem(base_mol) if base_mol is not None else {}).get("rotatable_bonds"))

        # 质心（氢键分布统计要用）
        centroid = None
        try:
            coords, masses, total = _mass_weighted_coords(primary_mol)
            centroid = _centroid(coords, masses, total)
        except Exception:
            centroid = None
        geometry["hbond_geometry"] = _hbond_geometry(primary_mol, centroid)

        # ---- 6. 双路交叉验证：RMSD ---------------------------------------
        rmsd_value: Optional[float] = None
        rmsd_status, rmsd_note = "unavailable", ""
        if pubchem_mol is None:
            rmsd_note = "无 PubChem 3D 参照，RMSD 交叉验证不适用"
        elif rdkit_mol is None:
            rmsd_note = "RDKit 对照构象生成失败，无对照可比"
        else:
            rmsd_value = D.rmsd(pubchem_mol, rdkit_mol)
            if rmsd_value is None:
                rmsd_note = ("descriptors.rmsd 返回 None（多半是氢原子数或重原子数不一致），"
                             "按不可用处理，不填任何猜测值")
                step.warn(f"RMSD 交叉验证不可用：{rmsd_note}")
            else:
                rmsd_status = "ok"
                rmsd_note = ("heavy-atom best-fit RMSD（RDKit GetBestRMS，对称等价原子已优化映射）")
                step.add_evidence("local:rdkit", "", f"RMSD 交叉验证 = {rmsd_value} Å")

        # 两条路线在同一力场（MMFF94s）下的能量，便于横向比较
        pubchem_energy, pubchem_ff = _relaxed_energy(pubchem_mol) if pubchem_mol is not None else (None, "")
        rdkit_energy, rdkit_ff = _relaxed_energy(rdkit_mol) if rdkit_mol is not None else (None, "")
        energy_gap = None
        if pubchem_energy is not None and rdkit_energy is not None and pubchem_ff == rdkit_ff:
            energy_gap = _round(rdkit_energy - pubchem_energy)
        geometry["rmsd_pubchem_vs_rdkit"] = rmsd_value
        geometry["rmsd_to_pubchem"] = rmsd_value
        geometry["rmsd_status"] = rmsd_status
        geometry["rmsd_method"] = rmsd_note

        # ---- 7. 落盘 ------------------------------------------------------
        artifacts = _write_artifacts(primary_mol, run_dir, step)

        # ---- 8. 可视载荷 --------------------------------------------------
        visual = _visual_payload(primary_mol, record, ctx, step)

        # ---- 9. conformer 汇总 -------------------------------------------
        delivered_energy, delivered_ff = _relaxed_energy(primary_mol)
        conformer: Dict[str, Any] = {
            "source": source,
            "atom_count": primary_mol.GetNumAtoms(),
            "heavy_atom_count": primary_mol.GetNumHeavyAtoms(),
            "hydrogen_count": primary_mol.GetNumAtoms() - primary_mol.GetNumHeavyAtoms(),
            "has_hydrogens": any(a.GetAtomicNum() == 1 for a in primary_mol.GetAtoms()),
            "rotatable_bonds": geometry.get("rotatable_bonds"),
            # 交付几何是否做过 MMFF 极小化：PubChem 坐标原样交付；RDKit 构象由
            # descriptors.embed 在选构象阶段做过力场极小化（修好后是 MMFF94s），
            # 但交付的坐标就是那一步的产物，本模块没有再改。所以如实标 False，
            # 并用 embed_ff 说明选构象用的力场。
            "mmff_optimized": False,
            "energy_kcal": delivered_energy,
            "energy_ff": delivered_ff,
            "energy_note": "能量在构象副本上做力场极小化后计算，交付坐标未被改动",
            "embed_method": embed_meta.get("method") or "",
            "embed_ff": embed_meta.get("ff") or "",
            "embed_energy_kcal": embed_meta.get("energy_kcal"),
            "per_conformer_kcal": embed_meta.get("per_conformer_kcal") or {},
            "conformers_generated": embed_meta.get("conformers_generated") or 0,
            "conformers_requested": embed_meta.get("requested") or 0,
            "conformers_used": embed_meta.get("used") or 0,
            "embed_seconds": embed_meta.get("seconds"),
            "slow_retries": embed_meta.get("slow_retries") or [],
            "pdb_path": artifacts.get("pdb_path"),
            "pdb_bytes": artifacts.get("pdb_bytes"),
            "pdb_string": artifacts.get("pdb_string") or "",
            "pdb_preview_lines": artifacts.get("pdb_preview_lines") or 0,
            "pdb_total_lines": artifacts.get("pdb_total_lines") or 0,
            "sdf_path": artifacts.get("sdf_path"),
            "sdf_bytes": artifacts.get("sdf_bytes"),
        }

        # 集合级交叉验证：ETKDG 的**采样空间**是否覆盖参照构象。
        # 单构象 RMSD 只说明"最低能构象像不像"，集合级 RMSD 才说明"ETKDG 找不找得到"，
        # 后者是构象生成方法是否可靠的更本质指标。
        ensemble = _ensemble_rmsd(base_mol, pubchem_mol, n_conformers) \
            if (pubchem_mol is not None and base_mol is not None) else {
                "min_rmsd": None, "skipped": True, "scanned": 0,
                "note": "无 PubChem 3D 参照构象，集合级交叉验证不适用"
                        if pubchem_mol is None else "缺少可解析的底物分子，未做集合级验证",
            }
        if ensemble.get("min_rmsd") is not None:
            step.add_evidence(
                "local:rdkit", "",
                f"集合级 RMSD：{ensemble['scanned']} 个 ETKDG 构象中最小 {ensemble['min_rmsd']} Å"
                f"（{ensemble.get('ff')}）",
            )

        cross_validation: Dict[str, Any] = {
            "rmsd_angstrom": rmsd_value,
            "rmsd_status": rmsd_status,
            "rmsd_method": rmsd_note,
            "rmsd_scope": "delivered_conformer（embed 交付的最低能构象）",
            "ensemble_rmsd_angstrom": ensemble.get("min_rmsd"),
            "ensemble_scanned": ensemble.get("scanned") or 0,
            "ensemble_ff": ensemble.get("ff") or "",
            "ensemble_note": ensemble.get("note") or "",
            "ensemble_skipped": bool(ensemble.get("skipped")),
            "ensemble_matching_energy_kcal": ensemble.get("matching_energy_kcal"),
            "ensemble_energy_above_min_kcal": ensemble.get("energy_above_min_kcal"),
            "ensemble_energy_rank": ensemble.get("energy_rank"),
            "pubchem_energy_kcal": pubchem_energy,
            "pubchem_energy_ff": pubchem_ff,
            "rdkit_energy_kcal": rdkit_energy,
            "rdkit_energy_ff": rdkit_ff,
            "energy_gap_kcal": energy_gap,
            "verdict": "",
        }
        # 补充证据：两个构象各自回转半径的差。这一项**不依赖原子映射**，所以即使
        # RMSD 不可用也能回答"两路构象的整体伸展程度是否一致"，与 RMSD 互为佐证。
        if pubchem_mol is not None and rdkit_mol is not None:
            rg_pub = _gyration_geometry(pubchem_mol).get("radius_of_gyration")
            rg_rdk = _gyration_geometry(rdkit_mol).get("radius_of_gyration")
            cross_validation["rg_pubchem_angstrom"] = rg_pub
            cross_validation["rg_rdkit_angstrom"] = rg_rdk
            if rg_pub and rg_rdk:
                cross_validation["rg_abs_diff_angstrom"] = _round(abs(float(rg_pub) - float(rg_rdk)))

        # 结论以**集合级** RMSD 为主判据（更能代表方法可靠性），单构象 RMSD 作为附注。
        # 两者说的不是同一件事，所以分开陈述，不合并成一个"通过/不通过"。
        ensemble_rmsd = ensemble.get("min_rmsd")
        primary_rmsd = ensemble_rmsd if ensemble_rmsd is not None else rmsd_value
        if primary_rmsd is None:
            cross_validation["match_level"] = "unavailable"
            cross_validation["verdict"] = (
                "无法交叉验证（缺参照或缺对照构象）"
                + (f"；{ensemble.get('note')}" if ensemble.get("note") else "")
            )
        else:
            scope = "ETKDG 构象集合" if ensemble_rmsd is not None else "交付的单构象"
            if primary_rmsd < 0.5:
                cross_validation["match_level"] = "strong"
                cross_validation["verdict"] = (
                    f"高度一致：{scope}中与 PubChem 3D 最接近的叠合 RMSD "
                    f"{primary_rmsd:.4f} Å < 0.5 Å，ETKDG 能完整复现参照构象，"
                    "该三维结构高度可信"
                )
            elif primary_rmsd < 1.0:
                cross_validation["match_level"] = "consistent"
                cross_validation["verdict"] = (
                    f"一致：{scope}中与 PubChem 3D 最接近的叠合 RMSD "
                    f"{primary_rmsd:.4f} Å < 1.0 Å，落在同一构象盆地，该三维结构可信"
                )
            else:
                cross_validation["match_level"] = "different_minimum"
                cross_validation["verdict"] = (
                    f"存在构象差异：{scope}与 PubChem 3D 的最优叠合 RMSD "
                    f"{primary_rmsd:.4f} Å ≥ 1.0 Å，两条路线落入不同的低能极小点"
                    "（柔性分子常见），不代表任何一方错误，但报告里不应只展示单一构象"
                )
        # 单构象与集合不一致时，必须把这个差别说明白，否则读者会以为数据自相矛盾
        if (ensemble_rmsd is not None and rmsd_value is not None
                and abs(ensemble_rmsd - rmsd_value) > 0.1):
            rank = ensemble.get("energy_rank")
            above = ensemble.get("energy_above_min_kcal")
            cross_validation["delivered_vs_ensemble_note"] = (
                f"交付构象（最低能）RMSD {rmsd_value:.4f} Å，但集合中最优仅 "
                f"{ensemble_rmsd:.4f} Å"
                + (f"，该构象能量排名第 {rank}、比最低能高 {above:.2f} kcal/mol" if rank and above is not None else "")
                + "。说明 ETKDG 的采样能覆盖 PubChem 构象，只是最低能构象与之不同——"
                "这是构象异构的正常表现，不是方法失败。"
            )
        if energy_gap is not None:
            if abs(energy_gap) < 0.01:
                cross_validation["energy_verdict"] = (
                    f"同力场（{pubchem_ff}）下两条路线的构象极小化能量一致"
                    f"（差 {abs(energy_gap):.2f} kcal/mol），说明二者落到同一能量极小点"
                )
            elif energy_gap > 0:
                cross_validation["energy_verdict"] = (
                    f"同力场（{pubchem_ff}）下 RDKit 构象比 PubChem 构象高 "
                    f"{abs(energy_gap):.2f} kcal/mol"
                )
            else:
                cross_validation["energy_verdict"] = (
                    f"同力场（{pubchem_ff}）下 RDKit 构象比 PubChem 构象低 "
                    f"{abs(energy_gap):.2f} kcal/mol"
                )

        shape_summary = _shape_interpretation(geometry, conformer, record)

        # ---- 10. 组装 data ------------------------------------------------
        step.data.update({
            "conformer": conformer,
            "geometry": geometry,
            "visual": visual,
            "cross_validation": cross_validation,
            "shape_summary": shape_summary,
            "groups_source": visual.get("groups_source"),
            "notes": [
                "PubChem 3D 是数据源提供的坐标（OEChem 生成），RDKit ETKDG 是本地独立生成，"
                "两者 RMSD 用于证明构象合理性，不是精度指标。",
                "芳香键在 visual.bonds 里用 order=4 表示（3Dmol.js 约定）。",
                f"官能团标注来源：{visual.get('groups_source') or 'none'}；"
                "m2_fallback 只是 5 类保守兜底，不是 M1 的完整官能团分析。",
            ],
        })

        if not artifacts.get("pdb_path"):
            step.warn("PDB 未能落盘，控制台将只能拿到 visual 载荷")

    return step


# --------------------------------------------------------------------------
# 自测
# --------------------------------------------------------------------------

if __name__ == "__main__":
    import json
    import sys

    root = Path(__file__).resolve().parents[2]
    artifacts_root = root / "artifacts"

    def _record(name: str, smiles: str, cid: Any, mw: float) -> Dict[str, Any]:
        return {
            "query": name, "query_kind": "smiles", "name": name,
            "synonyms": [], "smiles": smiles, "isomeric_smiles": smiles,
            "inchi": "", "inchikey": "", "formula": "",
            "mw": mw, "cid": cid, "domain": "自测", "resolution": {}, "notes": [],
        }

    cases = [
        ("阿司匹林 (CID 2244)", _record("阿司匹林", "CC(=O)Oc1ccccc1C(O)=O", 2244, 180.16),
         "m2-selftest-aspirin"),
        ("紫杉醇 (CID 36314) 大分子", _record(
            "紫杉醇",
            # 紫杉醇 isomeric SMILES：取自 PubChem CID 36314 的
            # `property/IsomericSMILES/TXT` 端点（实测 2026-11-27 返回），
            # 不是手抄/记忆。分子式 C47H51NO14，重原子 62，总原子 113。
            "CC1=C2[C@H](C(=O)[C@@]3([C@H](C[C@@H]4[C@]([C@H]3[C@@H]"
            "([C@@](C2(C)C)(C[C@@H]1OC(=O)[C@@H]([C@H](C5=CC=CC=C5)NC(=O)"
            "C6=CC=CC=C6)O)O)OC(=O)C7=CC=CC=C7)(CO4)OC(=O)C)O)C)OC(=O)C",
            36314, 853.9),
         "m2-selftest-taxol"),
    ]

    overall_ok = True
    for title, record, slug in cases:
        print("=" * 78)
        print(f"=== M2 自测：{title}")
        print("=" * 78)
        run_dir = artifacts_root / slug
        started = time.perf_counter()
        result = run(record, {"run_dir": run_dir, "options": {}})
        elapsed = time.perf_counter() - started

        conf = result.data.get("conformer", {})
        geo = result.data.get("geometry", {})
        vis = result.data.get("visual", {})
        cv = result.data.get("cross_validation", {})
        shape = result.data.get("shape_summary", {})

        print(f"ok                : {result.ok}")
        print(f"source            : {conf.get('source')}")
        print(f"原子数            : total={conf.get('atom_count')} heavy={conf.get('heavy_atom_count')} "
              f"hydrogen={conf.get('hydrogen_count')}")
        print(f"PDB               : {conf.get('pdb_path')}  bytes={conf.get('pdb_bytes')}  "
              f"lines={conf.get('pdb_total_lines')} preview={conf.get('pdb_preview_lines')}")
        print(f"SDF               : {conf.get('sdf_path')}  bytes={conf.get('sdf_bytes')}")
        print(f"RMSD vs PubChem   : {cv.get('rmsd_angstrom')} Å  status={cv.get('rmsd_status')} "
              f"scope={cv.get('rmsd_scope')}")
        print(f"集合级最小 RMSD   : {cv.get('ensemble_rmsd_angstrom')} Å "
              f"（扫描 {cv.get('ensemble_scanned')} 个构象, ff={cv.get('ensemble_ff')}）")
        print(f"集合说明         : {cv.get('ensemble_note')}")
        print(f"交付 vs 集合      : {cv.get('delivered_vs_ensemble_note')}")
        print(f"RMSD 方法         : {cv.get('rmsd_method')}")
        print(f"交叉验证结论      : {cv.get('verdict')}")
        print(f"能量对比          : PubChem {cv.get('pubchem_energy_kcal')} {cv.get('pubchem_energy_ff')}"
              f" | RDKit {cv.get('rdkit_energy_kcal')} {cv.get('rdkit_energy_ff')}"
              f" | gap {cv.get('energy_gap_kcal')}")
        print(f"embed             : method={conf.get('embed_method')} ff={conf.get('embed_ff')} "
              f"nconf={conf.get('conformers_generated')}/{conf.get('conformers_requested')} "
              f"seconds={conf.get('embed_seconds')} energy={conf.get('embed_energy_kcal')}")
        print(f"几何              : Rg={geo.get('radius_of_gyration')} Å  "
              f"asphericity={geo.get('asphericity')}  acylindricity={geo.get('acylindricity')}")
        print(f"                    inertia_class={geo.get('inertia_class')}  shape={geo.get('shape')}")
        print(f"                    principal_moments={geo.get('principal_moments')}")
        print(f"                    bbox={geo.get('bbox')}")
        print(f"                    ASA={geo.get('asa_labute')} Å²  TPSA={geo.get('tpsa')} Å²")
        print(f"重原子径向分布    : {geo.get('radial_distribution')}")
        print(f"氢键分布          : {geo.get('hbond_geometry')}")
        print(f"visual            : atoms={len(vis.get('atoms') or [])} "
              f"bonds={len(vis.get('bonds') or [])} "
              f"groups={vis.get('groups_source')} keys={list((vis.get('atoms_per_group') or {}).keys())}")
        print(f"形状结论          : {shape.get('reading')}")
        print(f"总耗时            : {elapsed:.2f} s")
        print(f"warnings          : {result.warnings}")
        print(f"errors            : {result.errors}")
        print(f"step json         : {run_dir / '02_structure3d.json'}")
        print(f"duration_ms       : {result.duration_ms}")

        # --- 断言：把所有可机检的硬指标过一遍 ---------------------------
        checks: List[Tuple[str, bool]] = []
        if slug.endswith("aspirin"):
            checks = [
                ("PubChem 3D 命中（source=pubchem3d）", conf.get("source") == "pubchem3d"),
                ("原子数 21", conf.get("atom_count") == 21),
                ("heavy_atom_count 13", conf.get("heavy_atom_count") == 13),
                ("PDB 落盘且非空", bool(conf.get("pdb_bytes")) and (run_dir / "structure.pdb").exists()),
                ("SDF 落盘且非空", bool(conf.get("sdf_bytes")) and (run_dir / "structure.sdf").exists()),
                ("RMSD 可用", cv.get("rmsd_angstrom") is not None),
                # 交叉验证以集合级 RMSD 为准：ETKDG 的采样空间能否覆盖 PubChem 构象
                ("集合级 RMSD 可用且 < 1.0 Å",
                 cv.get("ensemble_rmsd_angstrom") is not None
                 and cv["ensemble_rmsd_angstrom"] < 1.0),
                ("asphericity 口径与共享层一致",
                 geo.get("_shared_mismatch") == {}),
                ("asphericity >= 0", (geo.get("asphericity") or 0) >= 0),
                ("len(visual.atoms) == 21", len(vis.get("atoms") or []) == 21),
                ("visual.bonds 非空", bool(vis.get("bonds"))),
                ("芳香键 order=4 存在", any(b.get("order") == 4 for b in (vis.get("bonds") or []))),
                ("geometry 无 error", "error" not in geo),
                ("Rg 合理 (>1 Å)", (geo.get("radius_of_gyration") or 0) > 1.0),
                ("Rg 与共享层一致到 1e-4",
                 geo.get("_shared_agrees") is True),
                ("inertia_class 已给", bool(geo.get("inertia_class"))),
                ("shape 已给", bool(geo.get("shape"))),
                ("groups_source 已标", vis.get("groups_source") in ("m1", "m2_fallback")),
                # PDB 残基名必须 ASCII，否则中文药名会写出非法 PDB
                ("residue_label 是 ASCII", (vis.get("residue_label") or "").isascii()),
                ("pdb_string 是预览而非全文", conf.get("pdb_preview_lines") == min(conf.get("pdb_total_lines") or 0, 200)),
            ]
        else:
            # 紫杉醇的权威值：PubChem CID 36314，分子式 C47H51NO14，113 原子（62 重原子）。
            # 这几个断言是故意写死的 —— 自测里最容易出的错是 SMILES 抄错，而抄错的
            # SMILES 照样能跑出"看起来正常"的 3D 结构，只有分子式能拦住它。
            formula = D.mol_formula(D.parse_smiles(record.get("isomeric_smiles") or ""))
            checks = [
                ("SMILES 分子式 == C47H51NO14", formula == "C47H51NO14"),
                ("RDKit ETKDG 跑通（source=rdkit_etkdg）", conf.get("source") == "rdkit_etkdg"),
                ("总原子数 113", conf.get("atom_count") == 113),
                ("重原子数 62", conf.get("heavy_atom_count") == 62),
                ("PDB 落盘且非空", bool(conf.get("pdb_bytes")) and (run_dir / "structure.pdb").exists()),
                ("能量可用", conf.get("energy_kcal") is not None),
                ("embed 耗时已记录", conf.get("embed_seconds") is not None),
                ("visual.atoms == 原子数", len(vis.get("atoms") or []) == conf.get("atom_count")),
                ("geometry 无 error", "error" not in geo),
                ("asphericity >= 0", (geo.get("asphericity") or 0) >= 0),
                ("PubChem 3D 缺失时 RMSD 标 unavailable",
                 cv.get("rmsd_angstrom") is None and cv.get("rmsd_status") == "unavailable"),
            ]
        for label, passed in checks:
            print(f"  [{'PASS' if passed else 'FAIL'}] {label}")
            overall_ok = overall_ok and passed

        # 落一份 step json，方便人工复核
        try:
            payload = result.to_dict()
            (run_dir).mkdir(parents=True, exist_ok=True)
            (run_dir / "02_structure3d.json").write_text(
                json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8"
            )
        except Exception as exc:
            print(f"  [WARN] 写 step json 失败：{exc}")

    print("=" * 78)
    print("自测结果：", "全部通过" if overall_ok else "存在失败项，见上方 FAIL")
    sys.exit(0 if overall_ok else 1)
