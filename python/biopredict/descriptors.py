"""Shared RDKit helpers.

One place for molecule parsing and descriptor maths so M0, M1 and M2 agree on
what "the molecule" is. Anything that would need a third-party model file is
built from RDKit's own bundled data: no downloads at import time, no silent
network dependency inside a computation.

Every function degrades instead of raising when RDKit cannot answer, because a
missing descriptor must not take the pipeline down.
"""

from __future__ import annotations

import math
from typing import Any, Dict, List, Optional, Tuple

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import (
        AllChem,
        Crippen,
        Descriptors,
        Lipinski,
        MolSurf,
        rdFMCS,
        rdMolDescriptors,
    )
    from rdkit.Chem.rdMolDescriptors import GetMorganFingerprintAsBitVect

    RDLogger.DisableLog("rdApp.*")  # warnings are recorded by the stages instead
    RDKIT_AVAILABLE = True
    RDKIT_VERSION = ".".join(str(p) for p in Chem.rdBase.rdkitVersion.split("."))
except Exception as _exc:  # pragma: no cover - only when RDKit is absent
    Chem = None  # type: ignore[assignment]
    RDKIT_AVAILABLE = False
    RDKIT_VERSION = ""
    _RDKIT_IMPORT_ERROR = str(_exc)


# --------------------------------------------------------------------------
# parsing
# --------------------------------------------------------------------------

def parse_smiles(smiles: str) -> Optional["Chem.Mol"]:
    """Parse a SMILES string, tolerating loose whitespace and none-vs-empty."""
    if not RDKIT_AVAILABLE or not smiles:
        return None
    text = str(smiles).strip()
    if not text:
        return None
    for candidate in (text, text.replace(" ", "")):
        mol = Chem.MolFromSmiles(candidate)
        if mol is not None:
            return mol
    return None


def parse_inchi(inchi: str) -> Optional["Chem.Mol"]:
    """Parse a standard InChI string."""
    if not RDKIT_AVAILABLE or not inchi:
        return None
    text = str(inchi).strip()
    if not text.upper().startswith("INCHI="):
        return None
    try:
        return Chem.MolFromInchi(text)
    except Exception:
        return None


def parse_sdf(sdf_text: str) -> Optional["Chem.Mol"]:
    """Parse an SDF record, keeping the supplied 3D coordinates."""
    if not RDKIT_AVAILABLE or not sdf_text:
        return None
    try:
        supplier = Chem.SDMolSupplier()
        supplier.SetData(sdf_text, sanitize=True, removeHs=False)
        for mol in supplier:
            if mol is not None:
                return mol
    except Exception:
        pass
    try:
        mol = Chem.MolFromMolBlock(sdf_text, sanitize=True, removeHs=False)
        return mol
    except Exception:
        return None


def with_hydrogens(mol: "Chem.Mol") -> "Chem.Mol":
    """Add explicit hydrogens (needed before embedding a conformer)."""
    return Chem.AddHs(mol, addCoords=mol.GetNumConformers() > 0)


def to_smiles(mol: "Chem.Mol", isomeric: bool = True) -> str:
    """Canonical SMILES, empty string when it cannot be written."""
    if mol is None:
        return ""
    try:
        return Chem.MolToSmiles(mol, isomericSmiles=isomeric, canonical=True)
    except Exception:
        return ""


def to_inchi(mol: "Chem.Mol") -> Tuple[str, str]:
    """(standard InChI, InChIKey); ("", "") when unavailable."""
    if mol is None:
        return "", ""
    try:
        inchi = Chem.MolToInchi(mol)
        key = Chem.InchiToInchiKey(inchi) if inchi else ""
        return inchi or "", key or ""
    except Exception:
        return "", ""


def mol_formula(mol: "Chem.Mol") -> str:
    if mol is None:
        return ""
    try:
        return rdMolDescriptors.CalcMolFormula(mol)
    except Exception:
        return ""


# --------------------------------------------------------------------------
# descriptors
# --------------------------------------------------------------------------

def physchem(mol: "Chem.Mol") -> Dict[str, Optional[float]]:
    """The descriptor block M1 publishes.

    Values come from RDKit's own implementations; the console labels each one
    with the algorithm that produced it (Crippen for logP, Ertl for TPSA), so a
    predicted number is never mistaken for a measured one.
    """
    out: Dict[str, Optional[float]] = {
        "mw": None, "exact_mass": None, "logp": None, "logp_method": None,
        "tpsa": None, "tpsa_method": None, "hbd": None, "hba": None,
        "rotatable_bonds": None, "rings": None, "aromatic_rings": None,
        "heavy_atoms": None, "fraction_csp3": None, "molar_refractivity": None,
        "charge": None, "hba_lipinski": None, "hbd_lipinski": None,
    }
    if mol is None or not RDKIT_AVAILABLE:
        return out
    try:
        out["mw"] = round(Descriptors.MolWt(mol), 4)
        out["exact_mass"] = round(Descriptors.ExactMolWt(mol), 4)
    except Exception:
        pass
    try:
        out["logp"] = round(Crippen.MolLogP(mol), 4)
        out["logp_method"] = "RDKit Crippen"
    except Exception:
        pass
    try:
        out["tpsa"] = round(MolSurf.TPSA(mol), 4)
        out["tpsa_method"] = "Ertl TPSA (RDKit)"
    except Exception:
        pass
    for key, getter in (
        ("hbd", Lipinski.NumHDonors),
        ("hba", Lipinski.NumHAcceptors),
        # Lipinski's original counting: N-H/O-H bonds and N+O atoms. The
        # SMARTS-based NumHDonors/NumHAcceptors above use a different
        # pharmacophore definition (RDKit's own comment recommends NOCount
        # for traditional Rule-of-Five numbers).
        ("hbd_lipinski", Lipinski.NHOHCount),
        ("hba_lipinski", Lipinski.NOCount),
        ("rotatable_bonds", Lipinski.NumRotatableBonds),
        ("rings", rdMolDescriptors.CalcNumRings),
        ("aromatic_rings", rdMolDescriptors.CalcNumAromaticRings),
        ("heavy_atoms", lambda m: m.GetNumHeavyAtoms()),
        ("fraction_csp3", rdMolDescriptors.CalcFractionCSP3),
        ("molar_refractivity", Crippen.MolMR),
        ("charge", Chem.GetFormalCharge),
    ):
        try:
            value = getter(mol)
            out[key] = round(float(value), 4)
        except Exception:
            pass
    return out


def druglikeness(mol: "Chem.Mol", phys: Optional[Dict[str, Any]] = None) -> Dict[str, Any]:
    """Lipinski / Veber / Egan / Ghose / Muegge filters plus QED.

    Each rule reports whether it passes, how many of its criteria failed, and
    which ones — 'fails 1 of 4' is more useful than a bare False.
    """
    out: Dict[str, Any] = {"qed": None, "lipinski": None, "veber": None,
                           "egan": None, "ghose": None, "muegge": None}
    if mol is None or not RDKIT_AVAILABLE:
        return out
    p = phys or physchem(mol)

    def rule(name: str, criteria: List[Tuple[str, bool]]) -> Dict[str, Any]:
        failed = [label for label, ok in criteria if not ok]
        return {
            "name": name, "pass": len(failed) == 0, "violations": len(failed),
            "failed": failed, "criteria": [label for label, _ in criteria],
            "total": len(criteria),
        }

    def v(key: str) -> Optional[float]:
        raw = p.get(key)
        return None if raw is None else float(raw)

    mw, logp, hbd, hba, tpsa = v("mw"), v("logp"), v("hbd"), v("hba"), v("tpsa")
    # Lipinski original convention: N-H/O-H bonds and N+O atoms.
    hbd_lip, hba_lip = v("hbd_lipinski"), v("hba_lipinski")
    rot, heavy, mr, rings = (v("rotatable_bonds"), v("heavy_atoms"),
                             v("molar_refractivity"), v("rings"))

    if None not in (mw, logp, hbd_lip, hba_lip):
        # `pass` here means ZERO violations. Lipinski's own convention allows
        # one violation (poor absorption is flagged at >=2), which is why the
        # report shows `violations/N` and the conclusion spells out failures.
        out["lipinski"] = rule("Lipinski 五规则（pass=零违反；≤1 条违反仍属规则内）", [
            (f"MW {mw:.1f} ≤ 500", mw <= 500),
            (f"logP {logp:.2f} ≤ 5", logp <= 5),
            (f"HBD {hbd_lip:.0f} ≤ 5（N-H/O-H，Lipinski 口径）", hbd_lip <= 5),
            (f"HBA {hba_lip:.0f} ≤ 10（N+O，Lipinski 口径）", hba_lip <= 10),
        ])
    if None not in (rot, tpsa, hbd, hba):
        # Veber 2002: rotatable bonds ≤10 AND (TPSA ≤140 OR total H-bond
        # count ≤12). The old implementation required TPSA ≤140 alone.
        out["veber"] = rule("Veber 规则（TPSA≤140 或 HBD+HBA≤12）", [
            (f"可旋转键 {rot:.0f} ≤ 10", rot <= 10),
            (f"TPSA {tpsa:.1f} ≤ 140 Å² 或 HBD+HBA {hbd + hba:.0f} ≤ 12",
             tpsa <= 140 or (hbd + hba) <= 12),
        ])
    if None not in (tpsa, logp):
        out["egan"] = rule("Egan 口服吸收", [
            (f"TPSA {tpsa:.1f} ≤ 131.6 Å²", tpsa <= 131.6),
            (f"logP {logp:.2f} ≤ 5.88", logp <= 5.88),
        ])
    if None not in (mw, logp, mr, heavy):
        # Ghose 1999 standard filter (Ghose, Viswanadhan & Wendoloski, 1999):
        # MW 160–480, logP −0.4–5.6, molar refractivity 40–130, atoms 20–70.
        # `mr` was computed by physchem but previously unused, and the old
        # implementation wrongly borrowed Veber's rotatable-bond criterion.
        # The original count is TOTAL atoms (heavy + hydrogens); add explicit
        # hydrogens on a copy to count them (GetTotalNumHs() is 0 on a
        # hydrogen-suppressed mol, which would undercount aspirin as 13).
        try:
            total_atoms = float(Chem.AddHs(mol).GetNumAtoms())
        except Exception:
            total_atoms = heavy  # documented fallback
        out["ghose"] = rule("Ghose 类药性", [
            (f"MW {mw:.1f} 在 160–480", 160 <= mw <= 480),
            (f"logP {logp:.2f} 在 -0.4–5.6", -0.4 <= logp <= 5.6),
            (f"摩尔折射率 {mr:.1f} 在 40–130", 40 <= mr <= 130),
            (f"总原子数 {total_atoms:.0f} 在 20–70", 20 <= total_atoms <= 70),
        ])
    if None not in (mw, logp, tpsa, rot, rings, hbd, hba):
        # Muegge (Bayer) pharmacophore-point filter, 9 criteria (Muegge et al.
        # 2001). The old implementation only checked MW and rotatable bonds.
        # Carbon/heteroatom counts come from the molecule (heavy atoms only).
        try:
            carbon_count = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() == 6)
            hetero_count = sum(1 for a in mol.GetAtoms() if a.GetAtomicNum() != 6)
        except Exception:
            carbon_count = hetero_count = None
        if carbon_count is not None:
            out["muegge"] = rule("Muegge 类药性", [
                (f"MW {mw:.1f} 在 200–600", 200 <= mw <= 600),
                (f"logP {logp:.2f} 在 -2–5", -2 <= logp <= 5),
                (f"TPSA {tpsa:.1f} ≤ 150", tpsa <= 150),
                (f"环数 {rings:.0f} ≤ 7", rings <= 7),
                (f"碳原子数 {carbon_count:.0f} > 4", carbon_count > 4),
                (f"杂原子数 {hetero_count:.0f} > 1", hetero_count > 1),
                (f"可旋转键 {rot:.0f} ≤ 15", rot <= 15),
                (f"HBA {hba:.0f} ≤ 10", hba <= 10),
                (f"HBD {hbd:.0f} ≤ 5", hbd <= 5),
            ])
    try:
        from rdkit.Chem.QED import qed
        out["qed"] = round(float(qed(mol)), 4)
    except Exception:
        pass
    return out


def scaffold(mol: "Chem.Mol") -> str:
    """Murcko scaffold SMILES — the ring skeleton used to group analogues."""
    if mol is None or not RDKIT_AVAILABLE:
        return ""
    try:
        from rdkit.Chem.Scaffolds import MurckoScaffold
        return Chem.MolToSmiles(MurckoScaffold.GetScaffoldForMol(mol))
    except Exception:
        return ""


def mcs_smiles(mols: List["Chem.Mol"], timeout: int = 5) -> Tuple[str, int]:
    """Maximum common substructure across molecules: (SMILES, atom count)."""
    usable = [m for m in mols if m is not None]
    if len(usable) < 2 or not RDKIT_AVAILABLE:
        return "", 0
    try:
        res = rdFMCS.FindMCS(
            usable, timeout=timeout, completeRingsOnly=True,
            ringMatchesRingOnly=True, bondCompare=rdFMCS.BondCompare.CompareOrder,
        )
        if res is None or res.numAtoms == 0:
            return "", 0
        return res.smartsString, res.numAtoms
    except Exception:
        return "", 0


def morgan_fp(mol: "Chem.Mol", radius: int = 2, n_bits: int = 2048):
    """Morgan (ECFP4) fingerprint as a bit vector, or None."""
    if mol is None or not RDKIT_AVAILABLE:
        return None
    try:
        return GetMorganFingerprintAsBitVect(mol, radius, nBits=n_bits)
    except Exception:
        return None


def tanimoto(mol_a: "Chem.Mol", mol_b: "Chem.Mol") -> Optional[float]:
    """Tanimoto similarity on ECFP4, or None."""
    if mol_a is None or mol_b is None or not RDKIT_AVAILABLE:
        return None
    try:
        from rdkit import DataStructs
        fa, fb = morgan_fp(mol_a), morgan_fp(mol_b)
        if fa is None or fb is None:
            return None
        return round(float(DataStructs.TanimotoSimilarity(fa, fb)), 4)
    except Exception:
        return None


# --------------------------------------------------------------------------
# conformers
# --------------------------------------------------------------------------

ETKDG_ATTEMPTS = 8
ETKDG_SEED = 0xF00D


def embed(mol: "Chem.Mol", n_conformers: int = 8, seed: int = ETKDG_SEED,
          use_etkdg: bool = True) -> Tuple[Optional["Chem.Mol"], Dict[str, Any]]:
    """Generate and MMFF-optimise conformers, keeping the lowest-energy one.

    Returns the hydrogen-complete molecule with one conformer and a metadata
    dict. Tries ETKDGv3 first, then falls back to plain distance geometry, then
    reports failure — it never returns a molecule with no coordinates silently.
    """
    meta: Dict[str, Any] = {
        "attempted": 0, "conformers_generated": 0, "optimized": False,
        "energy_kcal": None, "method": "", "error": "",
    }
    if mol is None or not RDKIT_AVAILABLE:
        meta["error"] = "RDKit unavailable or molecule not parsed"
        return None, meta
    work = Chem.AddHs(mol)
    n_conformers = max(1, int(n_conformers))
    params = None
    for label, build in (
        ("ETKDGv3", lambda: _etkdg_params(work, seed, "v3")) if use_etkdg else ("skip", None),
        ("ETKDGv2", lambda: _etkdg_params(work, seed, "v2")),
        ("plain DG", lambda: AllChem.rdDistGeom.EmbedParameters()),
    ):
        if build is None:
            continue
        try:
            params = build()
        except Exception:
            continue
        try:
            cids = AllChem.EmbedMultipleConfs(work, numConfs=n_conformers, params=params)
        except Exception as exc:
            meta["error"] = f"{label}: {exc}"
            continue
        meta["attempted"] += 1
        if cids:
            meta["conformers_generated"] = len(cids)
            meta["method"] = label
            break
    if not meta["conformers_generated"]:
        if not meta["error"]:
            meta["error"] = "embedding produced no conformers"
        return None, meta

    # MMFF94s if the parameters exist, UFF otherwise: both are force fields the
    # user can name in the report, neither is a guess about the real geometry.
    # MMFFGetMoleculeForceField needs the property block, not just a confId —
    # without it RDKit raises a TypeError and the field is silently skipped,
    # which is how the pipeline ended up quietly reporting UFF energies.
    energies: Dict[int, float] = {}
    for ff_name in ("MMFF94s", "UFF"):
        try:
            if ff_name == "MMFF94s":
                if not AllChem.MMFFHasAllMoleculeParams(work):
                    meta["error"] = "MMFF94s: molecule has atoms without MMFF parameters"
                    continue
                props = AllChem.MMFFGetMoleculeProperties(work, mmffVariant="MMFF94s")
                if props is None:
                    meta["error"] = "MMFF94s: MMFFGetMoleculeProperties returned None"
                    continue
                build = lambda cid, _p=props: AllChem.MMFFGetMoleculeForceField(
                    work, _p, confId=cid)
            else:
                build = lambda cid: AllChem.UFFGetMoleculeForceField(work, confId=cid)

            local: Dict[int, float] = {}
            for cid in range(meta["conformers_generated"]):
                ff = build(cid)
                if ff is None:
                    continue
                ff.Minimize(maxIts=2000)
                local[cid] = float(ff.CalcEnergy())
            if local:
                energies = local
                meta["optimized"] = True
                meta["ff"] = ff_name
                meta["error"] = ""
                break
        except Exception as exc:
            meta["error"] = f"{ff_name} failed: {exc}"

    if not energies:
        meta["selected"] = 0
        return work, meta

    best = min(energies, key=lambda k: energies[k])
    meta["energy_kcal"] = round(energies[best], 4)
    meta["selected"] = best
    meta["per_conformer_kcal"] = {str(k): round(v, 4) for k, v in sorted(energies.items())}
    try:
        selected = Chem.Mol(work, confId=best)
    except Exception:
        selected = work
    return selected, meta


def _etkdg_params(mol: "Chem.Mol", seed: int, version: str):
    """Build ETKDG parameters for the RDKit version present."""
    params = AllChem.ETKDGv3() if version == "v3" else AllChem.ETKDGv2()
    params.randomSeed = seed
    params.useSmallRingTorsions = True
    params.pruneRmsThresh = 0.5
    params.numThreads = 0
    params.enforceChirality = True
    return params


# --------------------------------------------------------------------------
# geometry analysis (M2)
# --------------------------------------------------------------------------

def geometry(mol: "Chem.Mol") -> Dict[str, Any]:
    """Radius of gyration, asphericity, principal moments, moment-of-inertia class.

    A rod-like molecule and a compact one with the same formula behave very
    differently at a binding site, so these are worth computing rather than
    eyeballing from a picture.
    """
    out: Dict[str, Any] = {
        "radius_of_gyration": None, "asphericity": None, "acylindricity": None,
        "principal_moments": None, "inertia_class": None, "shape": None,
        "atom_count": None, "bbox": None,
    }
    if mol is None or not RDKIT_AVAILABLE or mol.GetNumConformers() == 0:
        return out
    try:
        conf = mol.GetConformer()
        coords, masses = [], []
        table = Chem.GetPeriodicTable()
        for atom in mol.GetAtoms():
            p = conf.GetAtomPosition(atom.GetIdx())
            coords.append((p.x, p.y, p.z))
            masses.append(table.GetAtomicWeight(atom.GetAtomicNum()))
        out["atom_count"] = len(coords)
        if not coords:
            return out
        total_mass = sum(masses) or 1.0
        com = [sum(c[i] * m for c, m in zip(coords, masses)) / total_mass for i in range(3)]
        centered = [[c[i] - com[i] for i in range(3)] for c in coords]

        # gyration tensor, then its invariants
        tensor = [[0.0] * 3 for _ in range(3)]
        for c, m in zip(centered, masses):
            for i in range(3):
                for j in range(3):
                    tensor[i][j] += m * c[i] * c[j]
        for i in range(3):
            for j in range(3):
                tensor[i][j] /= total_mass
        evals = _eigenvalues_sym(tensor)   # 降序：s1 >= s2 >= s3
        s1, s2, s3 = evals
        rg_sq = s1 + s2 + s3
        out["radius_of_gyration"] = round(math.sqrt(max(rg_sq, 0.0)), 4)
        if s1 > 1e-9:
            # Shape 描述符按升序定义（λ1 <= λ2 <= λ3），这里 evals 是降序，
            # 所以 λ3=s1, λ2=s2, λ1=s3。之前直接用 s3 当 λ3 会把公式算反，
            # 得出 -0.8097 这类负的 asphericity —— 而 asphericity 与
            # acylindricity 都非负。
            out["asphericity"] = round((s1 - 0.5 * (s2 + s3)) / s1, 4)
            out["acylindricity"] = round(max(s2 - s3, 0.0), 4)
            out["shape"] = _shape_name(s1, s2, s3)
        # principal moments here are the diagonalised gyration tensor scaled to
        # g·mol⁻¹·Å²; labelled as such in the console so nobody reads a moment
        # of inertia where a gyration eigenvalue is meant
        out["principal_moments"] = [round(m, 6) for m in evals]
        moments_inertia = [total_mass * e for e in evals]
        out["inertia_class"] = _inertia_class(moments_inertia)
        xs = [c[0] for c in coords]; ys = [c[1] for c in coords]; zs = [c[2] for c in coords]
        out["bbox"] = {
            "x": round(max(xs) - min(xs), 4),
            "y": round(max(ys) - min(ys), 4),
            "z": round(max(zs) - min(zs), 4),
        }
    except Exception as exc:
        out["error"] = str(exc)
    return out


def _eigenvalues_sym(m: List[List[float]]) -> List[float]:
    """Eigenvalues of a real symmetric 3x3, descending — closed form.

    The matrix is  [a b c / b d e / c e f], so the diagonal is (a, d, f) and the
    off-diagonal squares are b², c², e². Mixing e (a23) up with f (a33) looks
    harmless but breaks the invariant that the eigenvalues sum to the trace —
    which is what silently corrupted every shape descriptor downstream.
    """
    a, b, c = m[0][0], m[0][1], m[0][2]
    d, e, f = m[1][1], m[1][2], m[2][2]
    p1 = b * b + c * c + e * e          # b² + c² + e²：全部非对角元
    trace = a + d + f                    # a11 + a22 + a33
    if p1 <= 1e-12:
        return sorted([a, d, f], reverse=True)
    q = trace / 3.0
    p2 = (a - q) ** 2 + (d - q) ** 2 + (f - q) ** 2 + 2 * p1
    p = math.sqrt(p2 / 6.0)
    b_mat = [[(m[i][j] - (q if i == j else 0.0)) / p for j in range(3)] for i in range(3)]
    det = (
        b_mat[0][0] * (b_mat[1][1] * b_mat[2][2] - b_mat[1][2] * b_mat[2][1])
        - b_mat[0][1] * (b_mat[1][0] * b_mat[2][2] - b_mat[1][2] * b_mat[2][0])
        + b_mat[0][2] * (b_mat[1][0] * b_mat[2][1] - b_mat[1][1] * b_mat[2][0])
    )
    r = max(-1.0, min(1.0, det / 2.0))
    phi = math.acos(r) / 3.0
    e1 = q + 2 * p * math.cos(phi)
    e3 = q + 2 * p * math.cos(phi + 2 * math.pi / 3)
    e2 = 3 * q - e1 - e3
    return sorted([e1, e2, e3], reverse=True)


def _shape_name(s1: float, s2: float, s3: float) -> str:
    """Classify overall shape from the descending gyration eigenvalues s1>=s2>=s3.

    One ratio is not enough: a rod and a disc both have a small s3/s1, so the
    earlier version called benzene a rod. The pair (s2/s1, s3/s1) separates them:

        sphere   s2/s1 ≈ 1.0   s3/s1 ≈ 1.0
        disc     s2/s1 ≈ 1.0   s3/s1 small   (two long axes, one short)
        rod      s2/s1 small   s3/s1 small   (one long axis, two short)
    """
    if s1 <= 0:
        return "unknown"
    r2, r3 = s2 / s1, s3 / s1
    if r3 > 0.80:                      # all three similar
        return "球形 (globular)"
    if r2 > 0.75:                      # two long, one short
        return "盘状/扁平 (disc-like)"
    if r2 < 0.55 and r3 < 0.35:        # one long, two short
        return "棒状 (rod-like)"
    return "不规则 (irregular)"


def _inertia_class(moments: List[float]) -> str:
    """Rotor classification: linear / spherical / symmetric / asymmetric top."""
    if not moments or moments[0] <= 0:
        return "unknown"
    a, b, c = moments
    denom = a or 1.0
    if abs(c - b) / denom < 0.02 and abs(b - a) / denom < 0.02:
        return "球陀螺 (spherical top)"
    if abs(b - a) / denom < 0.02 or abs(c - b) / denom < 0.02:
        return "对称陀螺 (symmetric top)"
    return "不对称陀螺 (asymmetric top)"


def rmsd(mol_a: "Chem.Mol", mol_b: "Chem.Mol") -> Optional[float]:
    """Best-fit RMSD between two conformers of the same molecule, in Å."""
    if mol_a is None or mol_b is None or not RDKIT_AVAILABLE:
        return None
    try:
        if mol_a.GetNumConformers() == 0 or mol_b.GetNumConformers() == 0:
            return None
        from rdkit.Chem import rdMolAlign
        heavy_a = Chem.RemoveHs(mol_a)
        heavy_b = Chem.RemoveHs(mol_b)
        if heavy_a.GetNumAtoms() != heavy_b.GetNumAtoms():
            return None
        value = rdMolAlign.GetBestRMS(heavy_a, heavy_b)
        return round(float(value), 4) if value is not None else None
    except Exception:
        return None
