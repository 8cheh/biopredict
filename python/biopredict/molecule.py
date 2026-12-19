"""The canonical molecule record.

Every stage reads and writes this one shape. Getting it right once means the six
stage modules never need to know about each other's internals: M0 fills it in,
M1 adds descriptors, M2 adds a conformer, M3/M4 add pharmacology, M5 renders it.

All keys are stable. A stage that has nothing to say leaves a key absent rather
than putting a placeholder in it, so ``missing`` is always meaningful.
"""

from __future__ import annotations

import hashlib
import re
from typing import Any, Dict, List, Optional

MOLECULE_FIELDS = [
    "query", "query_kind",            # the raw input and how it was read
    "name", "synonyms",               # preferred name + aliases
    "smiles", "isomeric_smiles",      # canonical RDKit / PubChem smiles
    "inchi", "inchikey",              # standard identifiers
    "formula", "mw",                  # molecular formula, g/mol
    "cid", "chebi", "chembl_id", "rxcui", "drugbank_id", "unii",
    "charge", "stereocenters",
    "domain",                         # the therapeutic field the user supplied
    "resolution",                     # how many candidates were considered and why one won
    "notes",
]


def slugify(text: str, fallback: str = "molecule") -> str:
    """Filesystem-safe short id for a run directory."""
    cleaned = re.sub(r"[^0-9A-Za-z\u4e00-\u9fff._-]+", "-", str(text).strip())
    cleaned = cleaned.strip("-._").lower()
    if not cleaned:
        cleaned = "m-" + hashlib.sha1(str(text).encode("utf-8")).hexdigest()[:8]
    return cleaned[:64] or fallback


def empty_molecule(query: str, domain: str = "") -> Dict[str, Any]:
    """A blank record with only the caller's input filled in."""
    return {
        "query": query,
        "query_kind": "",
        "name": "",
        "synonyms": [],
        "smiles": "",
        "isomeric_smiles": "",
        "inchi": "",
        "inchikey": "",
        "formula": "",
        "mw": None,
        "cid": None,
        "chebi": "",
        "chembl_id": "",
        "rxcui": "",
        "drugbank_id": "",
        "unii": "",
        "charge": None,
        "stereocenters": None,
        "domain": domain,
        "resolution": {},
        "notes": [],
    }


def key_salt(record: Dict[str, Any]) -> str:
    """A stable short hash for caching a record's analysis."""
    basis = str(record.get("inchikey") or record.get("isomeric_smiles") or record.get("query") or "")
    return hashlib.sha1(basis.encode("utf-8")).hexdigest()[:12]


def merged(base: Dict[str, Any], extra: Dict[str, Any]) -> Dict[str, Any]:
    """Shallow merge where an empty value never overwrites a filled one."""
    out = dict(base)
    for key, value in extra.items():
        if value in (None, "", [], {}):
            continue
        out[key] = value
    return out


def display_name(record: Dict[str, Any]) -> str:
    """Best human label: name, else the query."""
    return str(record.get("name") or record.get("query") or "unknown molecule")


def is_resolved(record: Optional[Dict[str, Any]]) -> bool:
    """True when a stage downstream can actually do something with it."""
    if not record:
        return False
    return bool(record.get("smiles") or record.get("isomeric_smiles") or record.get("cid"))


def identifiers(record: Dict[str, Any]) -> List[Dict[str, str]]:
    """Every cross-reference the record carries, for the console's id table."""
    out: List[Dict[str, str]] = []
    pairs = [
        ("PubChem CID", record.get("cid"), "https://pubchem.ncbi.nlm.nih.gov/compound/{}"),
        ("ChEMBL", record.get("chembl_id"), "https://www.ebi.ac.uk/chembl/compound_report_card/{}/"),
        ("ChEBI", record.get("chebi"), "https://www.ebi.ac.uk/chebi/searchId.do?chebiId={}"),
        ("RxNorm", record.get("rxcui"), "https://mor.nlm.nih.gov/RxNav/search?searchBy=RXCUI&searchTerm={}"),
        ("DrugBank", record.get("drugbank_id"), "https://go.drugbank.com/drugs/{}"),
        ("UNII", record.get("unii"), "https://precision.fda.gov/uniisearch/srs/unii/{}"),
        ("InChIKey", record.get("inchikey"),
         "https://pubchem.ncbi.nlm.nih.gov/#query={}"),
    ]
    for label, value, template in pairs:
        if not value:
            continue
        url = template.format(value) if "{}" in template else template
        out.append({"label": label, "value": str(value), "url": url})
    return out
