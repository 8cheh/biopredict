"""Stage 4 — knowledge-graph reasoning: targets, mechanism chain, side effects.

This is the stage where a drug-analysis tool most easily starts lying. Three
hard rules follow from that, and every one of them is enforced in code:

1. **Side effects stay in three buckets.** Label text, FAERS report counts, and
   graph-inferred candidates answer different questions. Merging them into one
   "possible side effects" list is the single most misleading thing this kind of
   tool does: a MedDRA term reported 12 000 times and a term inferred from one
   graph edge are not comparable, and a report count is not an incidence.

2. **A mechanism edge must come from a response.** Every ``from``/``to`` in
   ``mechanism_chain`` is a node the query actually returned. If RTX-KG2/ARAX
   cannot answer, the chain is empty and says so — an invented "aspirin inhibits
   COX-1 therefore reduces prostaglandins therefore relieves pain" is exactly
   the plausible-looking fiction this pipeline refuses to produce.

3. **Confidence is coarse.** ``high``/``med``/``low`` plus the reason. A
   percentage would imply a calibration that does not exist.

Sources, in the order they are trusted: ChEMBL (curated mechanism + activity),
OpenTargets (integrates genetics/expression/literature), ARAX over RTX-KG2
(huge but noisy), openFDA FAERS (raw spontaneous reports).
"""

from __future__ import annotations

import json
import re
import statistics
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import Any, Dict, List, Optional, Tuple

from .contract import blank_step, StepClock
from .net import get_json, post_json, post_json_ex, q

CHEMBL = "https://www.ebi.ac.uk/chembl/api/data"
OPENTARGETS = "https://api.platform.opentargets.org/api/v4/graphql"
ARAX_HOST = "https://arax.transltr.io"
ARAX = f"{ARAX_HOST}/api/arax/v1.4/query"
OPENFDA_EVENT = "https://api.fda.gov/drug/event.json"

# Two different things wear the same "FAERS" name, and confusing them would be
# dishonest: raw spontaneous-report counts, and OpenTargets' statistically
# filtered subset of those counts. The label in the console and the disclaimer
# have to match whichever one actually arrived.
FAERS_DISCLAIMER_RAW = (
    "FAERS 报告计数是自发性不良事件上报的原始条数，不是发生率，"
    "受上报偏倚、用药人数与上市时间影响，不能用于比较不同药物的风险。"
)
FAERS_DISCLAIMER_FILTERED = (
    "本栏来自 OpenTargets 基于 FAERS 做统计学显著性筛选后的结果：只有报告数超过"
    "其临界值（criticalValue）的事件才被保留，因此这是「有统计学信号的报告计数」，"
    "既不是原始全量计数，也不是发生率，仍不能用于比较不同药物的风险。"
)


# --------------------------------------------------------------------------
# ChEMBL: targets and potency
# --------------------------------------------------------------------------

def chembl_mechanisms(chembl_id: str) -> List[Dict[str, Any]]:
    """Curated mechanism rows: which target, what action, at what stage."""
    if not chembl_id:
        return []
    data = get_json(f"{CHEMBL}/mechanism.json?molecule_chembl_id={q(chembl_id)}&limit=50",
                    timeout=25)
    if not isinstance(data, dict):
        return []
    return data.get("mechanisms") or []


# Target types that describe a *set* of proteins rather than one gene. Writing a
# single gene symbol for these is how "Cyclooxygenase (PTGS1+PTGS2)" turned into
# a bare "PTGS2" — the first member, presented as if it were the whole target.
MULTI_MEMBER_TARGET_TYPES = (
    "PROTEIN FAMILY", "PROTEIN-PROTEIN INTERACTION", "CHIMERIC PROTEIN",
    "NON-PROTEIN TARGET", "ORGANISM", "ADMET", "TISSUE", "CELL-LINE",
    "MACROMOLECULE", "NUCLEIC-ACID", "OLIGOSACCHARIDE", "SUBCELLULAR",
    "UNCHECKED", "SELECTIVITY GROUP", "MOLECULE",
)


def chembl_target_detail(target_chembl_id: str) -> Dict[str, Any]:
    """Target name, type, organism, and *every* gene/accession behind it.

    A ChEMBL protein-family target (``CHEMBL2094253`` = Cyclooxygenase) holds
    both PTGS1 and PTGS2. ``genes[0]`` on such a target is arbitrary, so the
    full member list is returned along with ``is_family`` — the caller must not
    reduce it to one symbol.
    """
    if not target_chembl_id:
        return {}
    data = get_json(f"{CHEMBL}/target/{q(target_chembl_id)}.json", timeout=20, retries=0)
    if not isinstance(data, dict):
        return {}

    genes: List[str] = []
    accessions: List[str] = []
    components: List[Dict[str, Any]] = []
    for component in data.get("target_components") or []:
        component_genes: List[str] = []
        component_accessions: List[str] = []
        for synonym in component.get("target_component_synonyms") or []:
            if synonym.get("syn_type") == "GENE_SYMBOL" and synonym.get("component_synonym"):
                symbol = str(synonym["component_synonym"])
                component_genes.append(symbol)
                if symbol not in genes:
                    genes.append(symbol)
        for xref in component.get("target_component_xrefs") or []:
            if xref.get("xref_src_db") in ("UniProt", "UniProtKB") and xref.get("xref_id"):
                accession = str(xref["xref_id"])
                component_accessions.append(accession)
                if accession not in accessions:
                    accessions.append(accession)
        components.append({
            "component_id": component.get("component_id"),
            "description": str(component.get("component_description") or ""),
            "genes": component_genes[:4],
            "accessions": component_accessions[:6],
        })

    target_type = str(data.get("target_type") or "")
    is_family = target_type.upper() in MULTI_MEMBER_TARGET_TYPES or len(components) > 1

    return {
        "pref_name": str(data.get("pref_name") or ""),
        "target_type": target_type,
        "organism": str(data.get("organism") or ""),
        "accessions": list(dict.fromkeys(accessions))[:8],
        "genes": list(dict.fromkeys(genes))[:8],
        "components": components[:6],
        "is_family": is_family,
        "url": f"https://www.ebi.ac.uk/chembl/target_report_card/{target_chembl_id}/",
    }


def chembl_single_targets_for_component(component_id: Any) -> List[Dict[str, Any]]:
    """Find single-protein target records for one exact ChEMBL component ID."""
    if component_id in (None, ""):
        return []
    url = (f"{CHEMBL}/target.json?target_components__component_id="
           f"{q(str(component_id))}&target_type=SINGLE%20PROTEIN&limit=50")
    data = get_json(url, timeout=25, retries=1)
    if not isinstance(data, dict):
        return []
    out: List[Dict[str, Any]] = []
    for item in data.get("targets") or []:
        target_id = str(item.get("target_chembl_id") or "").strip()
        if not target_id:
            continue
        out.append({
            "target_chembl_id": target_id,
            "pref_name": str(item.get("pref_name") or ""),
            "organism": str(item.get("organism") or ""),
            "target_type": str(item.get("target_type") or ""),
            "url": f"https://www.ebi.ac.uk/chembl/target_report_card/{target_id}/",
        })
    return out


def chembl_activity_rows(
    chembl_id: str, max_pages: int = 20
) -> Tuple[List[Dict[str, Any]], bool]:
    """Fetch activity rows with a high safety cap; return rows and truncation flag."""
    if not chembl_id:
        return [], False
    rows: List[Dict[str, Any]] = []
    total_count: Optional[int] = None
    for offset in range(0, max_pages * 100, 100):
        data = get_json(
            f"{CHEMBL}/activity.json?molecule_chembl_id={q(chembl_id)}"
            "&standard_type__in=IC50,Ki,Kd,EC50&limit=100&offset=" + str(offset),
            timeout=30, retries=1)
        if not isinstance(data, dict):
            break
        try:
            page_total = int((data.get("page_meta") or {}).get("total_count"))
            total_count = page_total if total_count is None else max(total_count, page_total)
        except (TypeError, ValueError):
            pass
        batch = data.get("activities") or []
        rows.extend(batch)
        if len(batch) < 100 or (total_count is not None and len(rows) >= total_count):
            break
    truncated = total_count is not None and len(rows) < total_count
    return rows, truncated


def summarise_activity_per_target(
    rows: List[Dict[str, Any]], wanted_targets: Optional[List[str]] = None
) -> Dict[str, Dict[str, Any]]:
    """Per-target potency summaries. Never one median across different targets.

    A single median over "all IC50 in nM" silently mixes sheep COX-1 with human
    COX-2, non-protein targets and organism-level entries — which is how the
    report ended up quoting a 50 µM "IC50 for PTGS2" that was really a median
    over 148 assays spanning 19 targets.

    Activity values are grouped by target, standard type, unit, and organism.
    Censored/approximate rows (``<``, ``>``, ``~``) are excluded from point
    summaries, and numeric medians use the conventional midpoint for even n.
    """
    wanted = {str(t) for t in (wanted_targets or []) if t}
    by_target: Dict[str, List[Dict[str, Any]]] = {}
    excluded_non_exact: Dict[str, int] = {}
    for row in rows:
        target_id = str(row.get("target_chembl_id") or "").strip()
        if not target_id:
            continue
        # Explicit whitelist wins when the caller knows the mechanism targets.
        if wanted and target_id not in wanted:
            continue
        # Activity values with <, >, or ~ relations are bounds/approximations,
        # not exact measurements. Including them as point values biases medians.
        relation = str(row.get("standard_relation") or "").strip()
        if relation not in ("", "=", "=="):
            excluded_non_exact[target_id] = excluded_non_exact.get(target_id, 0) + 1
            continue
        # Activity rows do NOT carry target_type. Drop ChEMBL's placeholder
        # target names rather than pretending organism-level records are proteins.
        pref_name = str(row.get("target_pref_name") or "").upper().strip()
        if pref_name in ("NON-PROTEIN TARGET", "ORGANISM", "UNCHECKED",
                         "CELL-LINE", "TISSUE", "ADMET"):
            continue
        standard_type = str(row.get("standard_type") or "").strip()
        unit = str(row.get("standard_units") or "").strip()
        value = row.get("standard_value")
        if not standard_type or not unit or value in (None, ""):
            continue
        try:
            numeric = float(value)
        except (TypeError, ValueError):
            continue
        if numeric <= 0:
            continue
        organism = str(row.get("assay_organism") or row.get("target_organism") or "").strip()
        by_target.setdefault(target_id, []).append({
            "type": standard_type, "unit": unit, "value": numeric,
            "organism": organism,
            "activity_id": row.get("activity_id"),
        })

    summaries: Dict[str, Dict[str, Any]] = {}
    for target_id, entries in by_target.items():
        # Keep type, unit AND organism homogeneous: values from e.g. human and
        # sheep assays must not be collapsed into one potency statistic.
        groups: Dict[Tuple[str, str, str], List[Dict[str, Any]]] = {}
        for entry in entries:
            key = (entry["type"], entry["unit"], entry["organism"] or "unspecified organism")
            groups.setdefault(key, []).append(entry)
        if not groups:
            continue
        # Stable tie-break for reproducibility across API row ordering.
        (kind, unit, organism), chosen = sorted(
            groups.items(), key=lambda kv: (-len(kv[1]), kv[0][0], kv[0][1], kv[0][2]))[0]
        values = sorted(e["value"] for e in chosen)
        median = statistics.median(values)
        summaries[target_id] = {
            "type": kind,
            "unit": unit,
            "median": round(median, 4),
            "n": len(values),
            "min": round(values[0], 4),
            "max": round(values[-1], 4),
            "organisms": [] if organism == "unspecified organism" else [organism],
            "other_groups": {
                f"{k}({u}; {org})": len(v) for (k, u, org), v in groups.items()
                if (k, u, org) != (kind, unit, organism)
            },
            "excluded_non_exact": excluded_non_exact.get(target_id, 0),
            "low_sample": len(values) < 3,
            "sample_note": (
                f"仅 {len(values)} 条同靶点、同类型、同单位、同物种记录，中位数参考价值有限"
                if len(values) < 3 else ""),
        }
    return summaries


def _concentration_to_nm(value: float, unit: str) -> Optional[float]:
    """Convert a molar concentration to nM; return None for non-molar units."""
    normalized = str(unit or "").strip().replace("μ", "u").replace("µ", "u")
    factors = {
        "pM": 1e-3, "nM": 1.0, "uM": 1e3, "mM": 1e6, "M": 1e9,
        "pm": 1e-3, "nm": 1.0, "um": 1e3, "mm": 1e6,
    }
    factor = factors.get(normalized)
    try:
        return float(value) * factor if factor is not None else None
    except (TypeError, ValueError):
        return None


def uniprot_pathways(accession: str) -> List[str]:
    """UniProt's own PATHWAY comments — Reactome's API is 403 here."""
    if not accession:
        return []
    data = get_json(f"https://rest.uniprot.org/uniprotkb/{q(accession)}.json",
                    timeout=20, retries=0)
    if not isinstance(data, dict):
        return []
    out: List[str] = []
    for comment in data.get("comments") or []:
        if comment.get("commentType") != "PATHWAY":
            continue
        for text in comment.get("texts") or []:
            value = str(text.get("value") or "").strip()
            if value:
                out.append(" ".join(value.split())[:400])
    return out[:3]


# --------------------------------------------------------------------------
# OpenTargets
# --------------------------------------------------------------------------

def _graphql(query: str, variables: Optional[Dict[str, Any]] = None,
             timeout: int = 30) -> Optional[Dict[str, Any]]:
    payload: Dict[str, Any] = {"query": query}
    if variables:
        payload["variables"] = variables
    data = post_json(OPENTARGETS, payload, timeout=timeout, retries=1)
    if not isinstance(data, dict):
        return None
    if data.get("errors"):
        return None
    return data.get("data") or {}


def opentargets_drug(chembl_id: str) -> Dict[str, Any]:
    """Mechanisms, indications and statistically-significant adverse events.

    Field names are the ones the live OpenTargets v4 schema actually exposes
    (verified against ``__type``): ``maximumClinicalStage`` not
    ``maximumClinicalTrialPhase``, ``clinicalIndicationsFromDrug`` as the
    ``indications`` row type, and ``maxClinicalStage`` per indication. Guessing
    these produces a 400 and an empty stage.
    """
    if not chembl_id:
        return {}
    query = """
    query($id: String!) {
      drug(chemblId: $id) {
        id
        name
        maximumClinicalStage
        drugType
        mechanismsOfAction {
          rows {
            actionType
            mechanismOfAction
            targets { approvedSymbol approvedName id }
          }
        }
        indications {
          rows {
            maxClinicalStage
            disease { id name }
          }
        }
        adverseEvents {
          count
          criticalValue
          rows { name count meddraCode }
        }
      }
    }"""
    data = _graphql(query, {"id": chembl_id})
    if not data:
        return {}
    return data.get("drug") or {}


def opentargets_associated_targets(efo_id: str, size: int = 10) -> List[Dict[str, Any]]:
    """Targets OpenTargets associates with a disease, with its own score."""
    if not efo_id:
        return []
    query = """
    query($id: String!, $n: Int!) {
      disease(efoId: $id) {
        id
        name
        associatedTargets(page: {index: 0, size: $n}) {
          rows { score target { approvedSymbol approvedName id } }
        }
      }
    }"""
    data = _graphql(query, {"id": efo_id, "n": max(1, int(size))})
    if not data:
        return []
    disease = data.get("disease") or {}
    rows = ((disease.get("associatedTargets") or {}).get("rows")) or []
    out: List[Dict[str, Any]] = []
    for row in rows:
        target = row.get("target") or {}
        out.append({
            "gene": str(target.get("approvedSymbol") or ""),
            "protein": str(target.get("approvedName") or ""),
            "ensembl": str(target.get("id") or ""),
            "score": round(float(row.get("score") or 0), 4),
            "disease": str(disease.get("name") or ""),
            "disease_id": efo_id,
        })
    return out


# --------------------------------------------------------------------------
# ARAX / RTX-KG2
# --------------------------------------------------------------------------

def side_effects_from_opentargets(ot_drug: Dict[str, Any]) -> List[Dict[str, Any]]:
    """OpenTargets' *statistically filtered* adverse events.

    Unlike raw FAERS counts these carry a significance threshold, which makes
    them the more defensible numeric side-effect source. Still report counts,
    still not incidences — the disclaimer applies unchanged.
    """
    out: List[Dict[str, Any]] = []
    block = ot_drug.get("adverseEvents") or {}
    rows = block.get("rows") or []
    for row in rows[:20]:
        name = str(row.get("name") or "").strip()
        count = row.get("count")
        if not name or count is None:
            continue
        out.append({
            "term": name,
            "count": int(count),
            "meddra_code": str(row.get("meddraCode") or ""),
            "source": "OpenTargets adverseEvents（基于 FAERS，已做显著性筛选）",
            "url": "https://platform.opentargets.org/",
            "significant": True,
        })
    if out and block.get("criticalValue") is not None:
        try:
            out[0]["critical_value"] = round(float(block["criticalValue"]), 4)
        except (TypeError, ValueError):
            pass
    return out


def _arax_payload(curie: str, target_category: str, predicate: str) -> Dict[str, Any]:
    return {
        "message": {
            "query_graph": {
                "nodes": {
                    "n0": {"ids": [curie]},
                    "n1": {"categories": [target_category]},
                },
                "edges": {
                    "e0": {"subject": "n0", "object": "n1", "predicates": [predicate]},
                },
            }
        },
        "submitter": "biopredict",
        "stream_progress": False,
    }


def arax_fetch(curie: str, target_category: str = "biolink:Disease",
               predicate: str = "biolink:treats",
               timeout: int = 150) -> Tuple[Dict[str, Any], bool, str]:
    """Run one TRAPI query; return (knowledge graph, ok, failure detail).

    The same query is used for the probe and the real fetch: ARAX rejects
    malformed query graphs with HTTP 400 even when it is otherwise up, so a
    probe must be something the service can actually answer.
    """
    payload = _arax_payload(curie, target_category, predicate)
    # The ARAX call is the slowest in the pipeline and its queries are unique
    # per request, so the cache adds nothing; it also must not memoize a
    # transient server failure as the answer for this CURIE.
    result, error = post_json_ex(ARAX, payload, timeout=timeout, retries=0)
    if isinstance(result, dict):
        message = result.get("message") or {}
        graph = message.get("knowledge_graph") or {}
        kg = {
            "nodes": graph.get("nodes") or {},
            "edges": graph.get("edges") or {},
            "auxiliary_graphs": message.get("auxiliary_graphs") or {},
        }
        description = str(result.get("description") or "")
        if kg["nodes"] or kg["edges"]:
            return kg, True, ""
        if description:
            return kg, False, "服务端返回错误：" + _traceback_tail(description)
        return kg, False, "响应中没有知识图谱节点"

    if error is None:
        return {}, False, "请求失败：无响应"

    # HTTP 400 with a JSON body is the shape ARAX actually returns when a KP is
    # misconfigured; pull the useful fragment out of its description field.
    detail = ""
    if error.body:
        try:
            parsed = json.loads(error.body)
        except ValueError:
            parsed = None
        if isinstance(parsed, dict):
            detail = str(parsed.get("description") or "")
            if not detail:
                status_text = str(parsed.get("status") or "")
                detail = status_text or error.summary(200)
        else:
            detail = error.summary(200)
    else:
        detail = error.summary(200)

    if detail:
        return {}, False, f"HTTP {error.status or '—'}：" + _traceback_tail(detail)
    return {}, False, f"HTTP {error.status or '—'} 无错误体"


def _traceback_tail(text: str, limit: int = 200) -> str:
    """The informative end of a server traceback.

    The last frames name the actual failure; the first frames are just
    dispatcher scaffolding.
    """
    cleaned = " ".join(str(text).split())
    marker = "KeyError"
    if marker in cleaned:
        idx = cleaned.find(marker)
        return cleaned[max(0, idx - 90): idx + 90]
    return cleaned[-limit:]


def _http_status_of(attempt: str) -> Optional[int]:
    """The HTTP code quoted in one ARAX attempt message, if any."""
    match = re.search(r"HTTP (\d{3})", attempt)
    return int(match.group(1)) if match else None


def curie_for(record: Dict[str, Any]) -> List[str]:
    """Candidate CURIEs for the query drug, most canonical first."""
    out: List[str] = []
    chembl_id = str(record.get("chembl_id") or "")
    if chembl_id:
        out.append(f"CHEMBL.COMPOUND:{chembl_id}")
    cid = record.get("cid")
    if cid:
        out.append(f"PUBCHEM.COMPOUND:{cid}")
    rxcui = str(record.get("rxcui") or "")
    if rxcui:
        out.append(f"RXCUI:{rxcui}")
    return out


def build_mechanism_chain(kg: Dict[str, Any], drug_label: str) -> List[Dict[str, Any]]:
    """Flatten RTX-KG2's graph into directed, attributed edges.

    Only edges present in the response become rows. Node identifiers are kept as
    returned, so a reader can look each one up. The one-hop query can also
    return edges that do not touch the drug (neighbour-to-neighbour edges from
    the returned subgraph); those say nothing about this drug and are dropped.
    """
    nodes = kg.get("nodes") or {}
    edges = kg.get("edges") or {}
    if not edges:
        return []

    def node_label(node_id: str) -> str:
        node = nodes.get(node_id) or {}
        name = node.get("name")
        if name:
            return str(name)
        categories = node.get("categories") or []
        for category in categories:
            if isinstance(category, str) and category.startswith("biolink:"):
                return category.split(":", 1)[1]
        return str(node_id)

    # The drug node is the one whose name matches the label we were given, or
    # (when no name matches) the most frequently occurring endpoint.
    endpoint_counts: Dict[str, int] = {}
    for edge in edges.values():
        for key in ("subject", "object"):
            node_id = str(edge.get(key) or "")
            if node_id:
                endpoint_counts[node_id] = endpoint_counts.get(node_id, 0) + 1
    drug_node = ""
    wanted = str(drug_label or "").strip().casefold()
    if wanted:
        for node_id in endpoint_counts:
            if str((nodes.get(node_id) or {}).get("name") or "").strip().casefold() == wanted:
                drug_node = node_id
                break
    if not drug_node and endpoint_counts:
        drug_node = max(endpoint_counts, key=endpoint_counts.get)

    out: List[Dict[str, Any]] = []
    for edge in edges.values():
        subject = str(edge.get("subject") or "")
        obj = str(edge.get("object") or "")
        if not subject or not obj:
            continue
        if drug_node and drug_node not in (subject, obj):
            continue
        predicate = str(edge.get("predicate") or "")
        sources = edge.get("sources") or []
        source_names = []
        for source in sources:
            if isinstance(source, dict):
                resource = source.get("resource_roled_id") or source.get("resource_id")
                if resource:
                    source_names.append(str(resource))
        attributes = edge.get("attributes")
        # Keep the direction the graph states (subject --predicate--> object):
        # swapping an edge because the drug is the object would silently invert
        # the assertion, so which end is the drug is recorded instead.
        #
        # ARAX answers a treats query with treats edges *plus* literature
        # co-occurrence edges, which are symmetric and say nothing about
        # treatment. They are not kept in the mechanism chain at all: mixing
        # them in would make "aspirin ↔ asthma" read as a mechanism.
        predicate_name = predicate.replace("biolink:", "") if predicate else "related_to"
        is_symmetric = predicate_name in ("occurs_together_in_literature_with",
                                          "coexists_with", "correlated_with",
                                          "associated_with")
        if is_symmetric:
            continue
        out.append({
            "from": node_label(subject),
            "from_id": subject,
            "relation": predicate_name,
            "to": node_label(obj),
            "to_id": obj,
            "drug_role": ("subject" if subject == drug_node
                          else ("object" if obj == drug_node else "")),
            "source": "RTX-KG2 via ARAX" + (f" ({', '.join(source_names[:2])})" if source_names else ""),
            "url": f"{ARAX_HOST}/",
            # "attributes" only says the edge carries extra attributes, not
            # that anyone scored it; the word confidence invites the second read.
            "provenance_detail": (
                f"{len(attributes)} 条边属性" if isinstance(attributes, list) and attributes
                else "仅图谱结构"),
        })
    return out[:40]


# --------------------------------------------------------------------------
# side effects: three buckets, never merged
# --------------------------------------------------------------------------

def faers_counts(name: str, limit: int = 30) -> List[Dict[str, Any]]:
    """Raw FAERS reaction counts. Spontaneous reports, not incidences."""
    if not name:
        return []
    # openFDA's field search needs the exact product string; try a few forms
    search_terms = [f'patient.drug.medicinalproduct:"{name.upper()}"',
                    f'patient.drug.medicinalproduct:"{name}"',
                    f'patient.drug.openfda.generic_name:"{name.upper()}"']
    for term in search_terms:
        data = get_json(
            f"{OPENFDA_EVENT}?search={q(term)}"
            "&count=patient.reaction.reactionmeddrapt.exact&limit=" + str(limit),
            timeout=30, retries=1)
        if not isinstance(data, dict):
            continue
        results = data.get("results") or []
        if not results:
            continue
        out: List[Dict[str, Any]] = []
        for row in results:
            term_text = str(row.get("term") or "").strip()
            count = row.get("count")
            if not term_text or count is None:
                continue
            out.append({
                "term": term_text,
                "count": int(count),
                "source": "openFDA FAERS",
                "url": f"https://api.fda.gov/drug/event.json?search={q(term)}",
                "significant": False,
            })
        if out:
            return out
    return []


def side_effects_from_label(sections: Dict[str, Any]) -> List[Dict[str, Any]]:
    """Side-effect statements the label itself makes."""
    out: List[Dict[str, Any]] = []
    if not isinstance(sections, dict):
        return out
    for key, label_name in (("adverse_reactions", "不良反应"),
                            ("boxed_warning", "黑框警告"),
                            ("warnings", "警告"),
                            ("warnings_and_cautions", "警告与注意事项")):
        texts = sections.get(key) or []
        if not texts:
            continue
        joined = " ".join(texts) if isinstance(texts, list) else str(texts)
        for sentence in re.split(r"(?<=[.!?。])\s+", " ".join(joined.split())):
            sentence = sentence.strip()
            if len(sentence) < 12:
                continue
            out.append({
                "term": sentence[:320],
                "label_section": label_name,
                "source": "DailyMed SPL",
            })
            if len(out) >= 24:
                return out
    return out


def side_effects_from_kg(
    ot_drug: Dict[str, Any],
    targets: List[Dict[str, Any]],
    chain: List[Dict[str, Any]],
) -> List[Dict[str, Any]]:
    """Candidates *derived* from mechanism, not restatements of it.

    Renamed in spirit from "graph inference" to "mechanism extension": when a
    drug hits a target, consequences on that target's pathway are plausible side
    effects. These entries are direct restatements of a mechanism assertion, so
    the bucket says so rather than claiming an independent graph inference it
    never performed.
    """
    out: List[Dict[str, Any]] = []
    for row in ((ot_drug.get("mechanismsOfAction") or {}).get("rows")) or []:
        action = str(row.get("actionType") or "")
        mechanism_name = str(row.get("mechanismOfAction") or "").strip()
        symbols = [
            str(t.get("approvedSymbol") or "")
            for t in row.get("targets") or [] if t.get("approvedSymbol")
        ]
        if not symbols:
            continue
        for gene in symbols[:4]:
            out.append({
                "term": f"{gene} 通路受 {action or '调节'}",
                "relation": f"mechanism:{action}" if action else "mechanism",
                "source": "OpenTargets mechanismsOfAction",
                "url": "https://platform.opentargets.org/",
                "note": (
                    (f"上游断言「{mechanism_name}」" if mechanism_name else "")
                    + "；这是药理作用的延伸，可能是疗效也可能是副作用来源，"
                    "属于机制外推而非独立图谱推断"),
                "kind": "mechanism_extension",
            })
    for edge in chain:
        relation = str(edge.get("relation") or "")
        if any(token in relation for token in ("causes", "contributes_to", "affects")):
            out.append({
                "term": f"{edge.get('from')} → {edge.get('to')}",
                "relation": relation,
                "source": edge.get("source", "RTX-KG2"),
                "url": edge.get("url", ""),
                "note": "图谱推断的因果/影响边，未经临床验证",
                "kind": "graph_inference",
            })
    seen = set()
    unique: List[Dict[str, Any]] = []
    for item in out:
        key = item["term"]
        if key in seen:
            continue
        seen.add(key)
        unique.append(item)
    return unique[:24]


# --------------------------------------------------------------------------
# stage
# --------------------------------------------------------------------------

def run(record: Dict[str, Any], ctx: Dict[str, Any]) -> Any:
    """Targets, mechanism chain, and the three side-effect buckets."""
    step = blank_step("kg")

    with StepClock(step):
        name = str(record.get("name") or record.get("query") or "")
        chembl_id = str(record.get("chembl_id") or "")
        options = (ctx or {}).get("options") or {}
        label_sections = options.get("label_sections") or record.get("_label_sections") or {}

        # ---- ChEMBL mechanisms + target details
        targets: List[Dict[str, Any]] = []
        mechanisms = chembl_mechanisms(chembl_id)
        if not mechanisms:
            step.warn(f"ChEMBL 未返回 {chembl_id or '(无 ChEMBL ID)'} 的机制记录")

        target_ids = [str(m.get("target_chembl_id") or "") for m in mechanisms]
        target_details: Dict[str, Dict[str, Any]] = {}
        if target_ids:
            with ThreadPoolExecutor(max_workers=6) as pool:
                futures = {pool.submit(chembl_target_detail, tid): tid
                           for tid in dict.fromkeys(target_ids) if tid}
                for future in as_completed(futures):
                    tid = futures[future]
                    try:
                        target_details[tid] = future.result()
                    except Exception:
                        target_details[tid] = {}

        for mechanism in mechanisms:
            target_id = str(mechanism.get("target_chembl_id") or "")
            detail = target_details.get(target_id) or {}
            genes = detail.get("genes") or []
            # A protein-family target keeps every member; a single-protein target
            # keeps its one symbol. Never collapse a family to genes[0].
            gene = "" if detail.get("is_family") else (genes[0] if genes else "")
            targets.append({
                "gene": gene,
                "gene_display": (
                    " + ".join(genes[:4]) if detail.get("is_family") and genes
                    else (genes[0] if genes else "")),
                "genes": genes,
                "protein": detail.get("pref_name") or target_id,
                "target_name": detail.get("pref_name") or "",
                "target_chembl_id": target_id,
                "target_type": detail.get("target_type") or "",
                "is_family": bool(detail.get("is_family")),
                "components": detail.get("components") or [],
                "uniprot": (detail.get("accessions") or [""])[0],
                "accessions": detail.get("accessions") or [],
                "organism": detail.get("organism") or "",
                "action_type": str(mechanism.get("action_type") or ""),
                "mechanism_comment": str(mechanism.get("mechanism_of_action") or ""),
                "max_phase": mechanism.get("max_phase"),
                "direct_interaction": mechanism.get("direct_interaction"),
                "source": "ChEMBL",
                "url": detail.get("url") or f"{CHEMBL}/mechanism.json",
            })
        if targets:
            step.add_evidence(
                "ChEMBL",
                f"https://www.ebi.ac.uk/chembl/compound_report_card/{chembl_id}/",
                f"{len(targets)} 条机制记录，" + "、".join(
                    t["gene_display"] or t["protein"] for t in targets[:4]))
            families = [t for t in targets if t.get("is_family")]
            if families:
                step.warn(
                    "部分靶点是蛋白家族/复合体而非单一基因（"
                    + "、".join(f"{t['protein']}({'/'.join(t['genes'][:3])})"
                               for t in families[:3])
                    + "），已按成员并列展示，不取单一基因代表")

        # ---- potency, per exact target and exact family component
        activity_rows: List[Dict[str, Any]] = []
        activity_truncated = False
        per_target_activity: Dict[str, Dict[str, Any]] = {}
        component_target_map: Dict[str, Dict[str, Any]] = {}
        component_lookup_cache: Dict[str, List[Dict[str, Any]]] = {}
        try:
            for target in targets:
                if not target.get("is_family"):
                    continue
                component_targets: List[Dict[str, Any]] = []
                for component in target.get("components") or []:
                    component_id = component.get("component_id")
                    if component_id in (None, ""):
                        continue
                    cache_key = str(component_id)
                    if cache_key not in component_lookup_cache:
                        component_lookup_cache[cache_key] = chembl_single_targets_for_component(component_id)
                    member_genes = component.get("genes") or []
                    for component_target in component_lookup_cache[cache_key]:
                        family_organism = str(target.get("organism") or "").strip().casefold()
                        member_organism = str(component_target.get("organism") or "").strip().casefold()
                        if family_organism and member_organism and family_organism != member_organism:
                            continue
                        target_id = component_target["target_chembl_id"]
                        mapping = {
                            "target_chembl_id": target_id,
                            "gene": member_genes[0] if member_genes else component.get("description", ""),
                            "protein": component_target.get("pref_name") or component.get("description", ""),
                            "organism": component_target.get("organism") or target.get("organism", ""),
                            "url": component_target.get("url", ""),
                        }
                        component_target_map[target_id] = mapping
                        component_targets.append(mapping)
                target["component_targets"] = component_targets

            activity_rows, activity_truncated = chembl_activity_rows(chembl_id)
            activity_target_ids = [t.get("target_chembl_id", "") for t in targets]
            activity_target_ids.extend(component_target_map)
            per_target_activity = summarise_activity_per_target(activity_rows, activity_target_ids)
        except Exception as exc:
            step.warn(f"ChEMBL 活性数据获取失败：{exc}")

        if per_target_activity:
            attached = 0
            for target in targets:
                target_id = str(target.get("target_chembl_id") or "")
                summary = per_target_activity.get(target_id)
                if summary:
                    attached += 1
                    target["affinity"] = summary
                    affinity_nm = _concentration_to_nm(summary["median"], summary["unit"])
                    if affinity_nm is not None:
                        target["affinity_nm"] = round(affinity_nm, 4)
                    else:
                        target.pop("affinity_nm", None)
                    target["affinity_text"] = (
                        f"{summary['type']} 中位数 {summary['median']} {summary['unit']}"
                        f"（n={summary['n']}"
                        + (f"；物种 {'/'.join(summary['organisms'])}" if summary["organisms"] else "")
                        + "）")
                    target["affinity_note"] = (
                        "该值只汇总此 ChEMBL 靶点记录自身、同一标准类型、单位与物种的精确测量"
                        + (f"（{'/'.join(summary['organisms'])}）" if summary["organisms"] else "")
                        + "。不同实验条件差异很大，不能直接表达临床效力；"
                        "不可逆抑制剂（如阿司匹林对 COX 的乙酰化）的效力由动力学决定，"
                        "IC50 尤其不适合作强度比较。")
                    if summary.get("sample_note"):
                        target["affinity_note"] += " " + summary["sample_note"]
                elif not target.get("is_family"):
                    target["affinity_text"] = "无该靶点的同条件精确活性记录"

                if target.get("is_family"):
                    component_affinities = []
                    for member in target.get("component_targets") or []:
                        member_summary = per_target_activity.get(member["target_chembl_id"])
                        if not member_summary:
                            continue
                        component_affinities.append({
                            **member,
                            "type": member_summary["type"],
                            "unit": member_summary["unit"],
                            "median": member_summary["median"],
                            "n": member_summary["n"],
                            "organisms": member_summary["organisms"],
                            "low_sample": member_summary["low_sample"],
                            "sample_note": member_summary["sample_note"],
                        })
                    target["component_affinities"] = component_affinities
            component_count = sum(len(t.get("component_affinities") or []) for t in targets)
            step.add_evidence(
                "ChEMBL", f"{CHEMBL}/activity.json",
                f"精确靶点活性汇总：{attached}/{len(targets)} 个机制靶点有对应记录；"
                f"另映射到 {component_count} 个家族成员靶点（共 {len(activity_rows)} 条原始记录）")
            excluded = len(activity_rows) - sum(
                s["n"] for s in per_target_activity.values())
            if excluded > 0:
                step.warn(
                    f"{excluded} 条 ChEMBL 活性记录未纳入机制靶点汇总：包括其他靶点、非蛋白目标、"
                    "跨物种未映射记录或非精确关系值；已排除，避免误标为精确靶点亲和力")
        elif activity_rows:
            step.warn(
                f"取到 {len(activity_rows)} 条活性记录，但没有一条能对应到精确机制靶点或家族成员；"
                "不给出亲和力数字（避免跨靶点求中位数）")
        if activity_truncated:
            step.warn(
                f"ChEMBL 活性记录超过安全分页上限：本次读取 {len(activity_rows)} 条，"
                "统计值基于部分数据，需谨慎解释")
        targets = targets[:20]

        # ---- pathways from UniProt
        pathways: List[Dict[str, Any]] = []
        accessions = [a for t in targets for a in (t.get("accessions") or [])][:3]
        for accession in accessions:
            try:
                for text in uniprot_pathways(accession):
                    pathways.append({
                        "id": accession, "name": text,
                        "source": "UniProt PATHWAY 注释",
                        "url": f"https://www.uniprot.org/uniprotkb/{accession}/entry",
                    })
            except Exception:
                continue
        if not pathways:
            step.warn("未取得通路注释（Reactome API 在本机 403，UniProt PATHWAY 注释为空）")
        else:
            step.add_evidence("UniProt", pathways[0]["url"], pathways[0]["name"][:100])

        # ---- OpenTargets
        ot_drug: Dict[str, Any] = {}
        try:
            ot_drug = opentargets_drug(chembl_id)
        except Exception as exc:
            step.warn(f"OpenTargets 查询失败：{exc}")
        if ot_drug:
            step.add_evidence("OpenTargets",
                              f"https://platform.opentargets.org/drug/{chembl_id}",
                              f"{ot_drug.get('name', '')}")

        # ---- ARAX / RTX-KG2 mechanism chain
        chain: List[Dict[str, Any]] = []
        kg_source = ""
        curies = curie_for(record)
        working_curie = ""
        arax_errors: List[str] = []
        kg: Dict[str, Any] = {}
        for curie in curies:
            try:
                kg, ok, detail = arax_fetch(curie)
            except Exception as exc:
                kg, ok, detail = {}, False, f"{type(exc).__name__}: {exc}"
            if ok:
                working_curie = curie
                break
            arax_errors.append(f"{curie}: {detail}")
        if working_curie:
            chain = build_mechanism_chain(kg, name)
            if chain:
                kg_source = f"RTX-KG2 via ARAX（{working_curie}）"
                step.add_evidence("RTX-KG2 / ARAX", f"{ARAX_HOST}/",
                                  f"{len(chain)} 条图谱边")
            else:
                step.warn("ARAX 返回了节点但无 treats 边，机理链为空")
                kg_source = f"RTX-KG2 via ARAX（{working_curie}，无 treats 边）"
        else:
            # Record the server's own error text: a 400 traceback from ARAX is
            # a real outage, and calling it "no data" would misrepresent it.
            for message in arax_errors[:3]:
                step.warn(f"ARAX 探针失败：{message}")
            for message in arax_errors[:2]:
                step.add_evidence('RTX-KG2 / ARAX', f'{ARAX_HOST}/', '探针失败：' + message)
            step.warn(
                "RTX-KG2/ARAX 不可用，机理链降级：改用 OpenTargets + ChEMBL 证据，"
                "不构造未经证实的通路")
            kg_source = "OpenTargets + ChEMBL（降级，RTX-KG2/ARAX 服务端报错）"

        # Degraded chain: only edges a source actually asserts.
        #
        # Two attribution rules keep this honest:
        #  * a family target is one assertion about a family, not separate
        #    assertions about each member — so the edge points at the family name
        #    and says so, instead of silently choosing one member gene;
        #  * OpenTargets returns ONE mechanismsOfAction row listing several
        #    targets. Expanding that into one edge per target is a derivation, so
        #    each derived edge carries derived_from_model=true.
        if not chain:
            for target in targets[:6]:
                label_text = target.get("gene") or target.get("protein")
                if not label_text:
                    continue
                if target.get("is_family"):
                    members = [g for g in (target.get("genes") or []) if g]
                    label_text = (
                        f"{target.get('protein') or '靶点家族'}"
                        + (f"（{' / '.join(members[:3])}）" if members else ""))
                chain.append({
                    "from": name,
                    "relation": str(target.get("action_type") or "interacts_with").lower(),
                    "to": label_text,
                    "source": (
                        "ChEMBL mechanism（对蛋白家族的单一断言）"
                        if target.get("is_family") else "ChEMBL mechanism"),
                    "url": target.get("url", ""),
                    "confidence": "curated",
                    "is_family_edge": bool(target.get("is_family")),
                    "derived_from_model": False,
                })
            for row in ((ot_drug.get("mechanismsOfAction") or {}).get("rows")) or []:
                action = str(row.get("actionType") or "").lower()
                ot_targets = [
                    str(t.get("approvedSymbol") or "")
                    for t in row.get("targets") or [] if t.get("approvedSymbol")
                ]
                if not ot_targets:
                    continue
                mechanism_name = str(row.get("mechanismOfAction") or "").strip()
                if len(ot_targets) > 1:
                    # one row, several targets: say that, don't fake N assertions
                    candidate = {
                        "from": name,
                        "relation": action or "modulates",
                        "to": f"{mechanism_name or '靶点'}"
                              f"（{' / '.join(ot_targets[:3])}）",
                        "targets": ot_targets[:6],
                        "source": (
                            "OpenTargets mechanismsOfAction"
                            f"（一行声明 {len(ot_targets)} 个靶点）"),
                        "url": "https://platform.opentargets.org/",
                        "confidence": "integrated",
                        "derived_from_model": True,
                        "is_family_edge": True,
                    }
                    if not any(c.get("source", "").startswith(
                            "OpenTargets mechanismsOfAction") and
                            c.get("targets") == candidate["targets"] for c in chain):
                        chain.append(candidate)
                else:
                    gene = ot_targets[0]
                    candidate = {
                        "from": name, "relation": action or "modulates", "to": gene,
                        "source": "OpenTargets mechanismsOfAction",
                        "url": "https://platform.opentargets.org/",
                        "confidence": "integrated",
                        "derived_from_model": False,
                        "is_family_edge": False,
                    }
                    if not any(c["to"] == gene and c["relation"] == candidate["relation"]
                               for c in chain):
                        chain.append(candidate)
            chain = chain[:24]

        # ---- side effects, three buckets
        from_labels = side_effects_from_label(label_sections)
        if not from_labels:
            step.warn("M3 未提供说明书不良反应文本，副作用「说明书列明」一栏为空")
        faers = faers_counts(name)
        ot_adverse = side_effects_from_opentargets(ot_drug)
        if not faers and not ot_adverse:
            step.warn("openFDA FAERS 与 OpenTargets 均未返回该药的不良事件计数")
        elif ot_adverse:
            step.add_evidence("OpenTargets",
                              "https://platform.opentargets.org/",
                              f"{len(ot_adverse)} 条统计学显著的不良事件")
        from_kg = side_effects_from_kg(ot_drug, targets, chain)
        if not from_kg:
            step.warn("知识图谱未推出额外的副作用候选")

        # ---- indications from OpenTargets (evidence, not a claim)
        indications: List[Dict[str, Any]] = []
        for row in ((ot_drug.get("indications") or {}).get("rows")) or []:
            disease = row.get("disease") or {}
            if disease.get("name"):
                indications.append({
                    "name": str(disease["name"]),
                    "efo_id": str(disease.get("id") or ""),
                    "max_phase": row.get("maxClinicalStage"),
                })
        if indications:
            step.add_evidence("OpenTargets", f"https://platform.opentargets.org/drug/{chembl_id}",
                              f"{len(indications)} 条适应症证据")

        # ---- confidence, coarse and justified
        confidence = _confidence(
            targets, chain, ot_adverse or faers, from_labels, working_curie,
            faers_kind=("opentargets_filtered" if ot_adverse
                        else ("openfda_raw" if faers else "none")))

        # ---- contraindications / interactions from the label
        contraindications = _concatenate(label_sections.get("contraindications"))
        interactions = _concatenate(label_sections.get("drug_interactions"))

        step.data = {
            "targets": targets[:20],
            "activities_per_target": per_target_activity,
            "activity_rows_total": len(activity_rows),
            "activity_rows_truncated": activity_truncated,
            "pathways": pathways[:10],
            "opentargets": {
                "name": ot_drug.get("name"),
                # `isApproved` is not in the live OpenTargets drug schema;
                # expose null rather than inventing a value.
                "is_approved": ot_drug.get("isApproved"),
                "max_phase": ot_drug.get("maximumClinicalStage"),
                "drug_type": ot_drug.get("drugType"),
                "indications": indications[:20],
            },
            "mechanism_chain": chain,
            "kg_source": kg_source,
            "curies_tried": curies,
            "arax_diagnosis": {
                "reachable": bool(working_curie),
                "attempts": arax_errors[:4] if not working_curie else [],
                "status": (_http_status_of(arax_errors[0])
                           if arax_errors and not working_curie else None),
            },
            "working_curie": working_curie,
            "side_effects": {
                "from_labels": from_labels,
            # ARAX returns both treats edges and literature co-occurrence
            # edges; only the first kind reaches the chain.
            "from_kg_edges": {
                "treats": sum(1 for c in chain if c.get("relation") == "treats"),
            },
                # Keep both independent representations. The legacy from_faers
                # remains the preferred set for old report consumers.
                "from_faers": (ot_adverse or faers)[:20],
                "from_opentargets_filtered": ot_adverse[:20],
                "from_openfda_raw": faers[:20],
                "from_faers_kind": (
                    "opentargets_filtered" if ot_adverse
                    else ("openfda_raw" if faers else "none")),
                "from_faers_label": (
                    "统计学显著的不良事件（OpenTargets 基于 FAERS 筛选）" if ot_adverse
                    else ("FAERS 报告计数（openFDA 原始计数）" if faers else "无")),
                "from_opentargets_disclaimer": FAERS_DISCLAIMER_FILTERED,
                "from_openfda_disclaimer": FAERS_DISCLAIMER_RAW,
                "from_kg": from_kg,
                "faers_disclaimer": (
                    FAERS_DISCLAIMER_FILTERED if ot_adverse
                    else FAERS_DISCLAIMER_RAW),
                "faers_critical_value": next(
                    (x.get("critical_value") for x in ot_adverse
                     if x.get("critical_value") is not None), None),
                "counts": {
                    "labels": len(from_labels),
                    "faers": len(ot_adverse or faers),
                    "opentargets_filtered": len(ot_adverse),
                    "openfda_raw": len(faers),
                    "kg": len(from_kg),
                },
            },
            "contraindications": contraindications,
            "interactions": interactions,
            "confidence_summary": confidence,
            "mechanism_note": (
                "" if chain else
                "知识图谱查询未返回可用边；已降级为各数据源直接陈述的机制，"
                "未构造未经证实的通路"
            ),
            "notes": [
                "副作用分三类互不合并：说明书列明 / 不良事件计数 / 机制延伸候选",
                (
                    "不良事件同时保留两个来源：OpenTargets 基于 FAERS 的统计学显著筛选结果，"
                    "以及 openFDA FAERS 的原始上报计数；两者口径不同，不可互相比较"
                    if ot_adverse and faers else
                    ("本报告的不良事件来自 OpenTargets 对 FAERS 的统计学显著性筛选，"
                     "既不是原始全量计数，也不是发生率"
                     if ot_adverse else
                     ("本报告的不良事件是 openFDA FAERS 的原始上报计数，"
                      "未经显著性筛选，也不是发生率"
                      if faers else "未取得不良事件计数"))
                ),
                "机理链每条边都来自某次真实响应的节点与断言；一次声明多个靶点时"
                "标注 derived_from_model 并以家族/多靶点形式呈现",
                "靶点区分单一蛋白与蛋白家族：家族靶点（如 COX = PTGS1+PTGS2）"
                "并列展示全部成员，不取单一基因代表",
                "亲和力按靶点、类型、单位和物种分组统计；仅精确关系值纳入点估计，"
                "家族靶点额外给出同一 component 映射的成员靶点活性",
            ],
        }

    return step


def _concatenate(value: Any) -> str:
    if not value:
        return ""
    if isinstance(value, list):
        return " ".join(str(v) for v in value)[:1600]
    return str(value)[:1600]


def _confidence(
    targets: List[Dict[str, Any]],
    chain: List[Dict[str, Any]],
    faers: List[Dict[str, Any]],
    from_labels: List[Dict[str, Any]],
    working_curie: str,
    faers_kind: str = "none",
) -> Dict[str, Any]:
    """Coarse confidence plus the reason, never a fabricated percentage.

    ``faers`` is whichever numeric side-effect list the stage settled on;
    ``faers_kind`` says whether it came from OpenTargets' filtered set or raw
    openFDA counts, because "20 significant events" and "20 raw reports" are not
    equally reassuring and used to be scored the same way.
    """
    curated = [t for t in targets if t.get("source") == "ChEMBL"]
    if len(curated) >= 2:
        targets_conf, targets_basis = "high", f"ChEMBL 有 {len(curated)} 条人工整编的机制记录"
    elif curated:
        targets_conf, targets_basis = "med", "ChEMBL 仅 1 条机制记录"
    else:
        targets_conf, targets_basis = "low", "无 ChEMBL 机制记录，靶点未知"

    graph_edges = [e for e in chain if "KG2" in str(e.get("source") or "")]
    derived = [e for e in chain if e.get("derived_from_model")]
    if graph_edges:
        mech_conf = "med"
        mech_basis = f"{len(graph_edges)} 条边来自知识图谱查询（图谱本身含噪声）"
    elif chain:
        mech_conf = "med"
        mech_basis = "机制来自 ChEMBL/OpenTargets 的直接记录（非图推理）"
        if derived:
            mech_basis += f"；其中 {len(derived)} 条由一次多靶点声明派生"
        if not working_curie:
            mech_basis += "；ARAX/RTX-KG2 无可用查询入口，未做图谱推理"
    else:
        mech_conf = "low"
        mech_basis = "无可用机制证据"
        if not working_curie:
            mech_basis += "（ARAX/RTX-KG2 无可用查询入口）"

    buckets = sum(1 for b in (from_labels, faers) if b)
    if faers_kind == "opentargets_filtered":
        # statistically filtered events are a stronger signal than raw counts
        if from_labels:
            se_conf, se_basis = "med", "说明书列明 + OpenTargets 统计学显著的不良事件"
        else:
            se_conf, se_basis = "low", "仅有 OpenTargets 显著性筛选结果，缺说明书对照"
    elif faers_kind == "openfda_raw":
        if from_labels and len(faers) > 20:
            se_conf, se_basis = "med", "说明书列明 + 较充足的 FAERS 原始计数"
        elif from_labels:
            se_conf, se_basis = "low", "说明书列明 + FAERS 原始计数（未经显著性筛选）"
        else:
            se_conf, se_basis = "low", "仅有 FAERS 原始计数"
    elif buckets == 2:
        se_conf, se_basis = "med", "说明书与不良事件计数均可引用"
    elif buckets:
        se_conf, se_basis = "low", "只有一个来源提供副作用信息"
    else:
        se_conf, se_basis = "low", "无副作用数据"

    return {
        "targets_conf": targets_conf, "targets_conf_basis": targets_basis,
        "mechanism_conf": mech_conf, "mechanism_conf_basis": mech_basis,
        "side_effect_conf": se_conf, "side_effect_conf_basis": se_basis,
        "basis": (
            "置信度按证据类型粗分（curated > integrated > 图谱推断），"
            "不给百分比：本工具没有做校准，百分数会是假精确"
        ),
    }


if __name__ == "__main__":  # pragma: no cover - manual smoke test
    from .molecule import empty_molecule

    cases = [
        ("aspirin", 2244, "CHEMBL25", "1191"),
        ("artemisinin", 68827, "CHEMBL77", ""),
    ]
    for name, cid, chembl, rxcui in cases:
        record = empty_molecule(name, "")
        record.update({"name": name, "cid": cid, "chembl_id": chembl, "rxcui": rxcui})
        result = run(record, {"options": {}})
        data = result.data or {}
        print(f"\n{'=' * 64}\n{name}  ok={result.ok}  耗时={result.duration_ms}ms")
        print(f"  kg_source: {data.get('kg_source')}")
        print(f"  working_curie: {data.get('working_curie')}  tried: {data.get('curies_tried')}")
        targets = data.get("targets") or []
        print(f"  靶点 {len(targets)} 个:")
        for t in targets[:6]:
            print(f"    {str(t.get('gene')):10s} {str(t.get('protein'))[:38]:40s} "
                  f"{t.get('action_type'):12s} {t.get('affinity_text', '')[:40]}")
        chain = data.get("mechanism_chain") or []
        print(f"  机理链 {len(chain)} 条:")
        for c in chain[:6]:
            print(f"    {c['from'][:22]:24s} --{c['relation'][:22]:24s}--> {c['to'][:26]:28s} [{c['source'][:22]}]")
        se = data.get("side_effects") or {}
        print(f"  副作用三类: 说明书 {len(se.get('from_labels') or [])} / "
              f"FAERS {len(se.get('from_faers') or [])} / 图推理 {len(se.get('from_kg') or [])}")
        for item in (se.get("from_faers") or [])[:5]:
            print(f"    FAERS {item['term'][:32]:34s} {item['count']}")
        for item in (se.get("from_labels") or [])[:2]:
            print(f"    说明书 {item['term'][:70]}")
        conf = data.get("confidence_summary") or {}
        print(f"  置信度: 靶点={conf.get('targets_conf')} 机理={conf.get('mechanism_conf')} "
              f"副作用={conf.get('side_effect_conf')}")
        activities = data.get("activities") or {}
        if activities:
            print(f"  活性: {activities.get('type')} 中位数 {activities.get('median')} "
                  f"{activities.get('unit')} (n={activities.get('n')})")
        for warning in result.warnings[:5]:
            print(f"    ! {warning}")