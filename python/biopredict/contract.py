"""Pipeline contracts.

Every stage emits a :class:`StepResult`. Nothing in this package mutates the
result of an earlier stage: stage N reads stage N-1's ``data`` and appends its
own. That makes every step individually re-runnable and reviewable, which is
the point of the module split.

Layout on disk, per run (``artifacts/<slug>/``)::

    00_input.json 01_functional.json 02_structure3d.json
    03_labels.json 04_kg.json 05_report.json
    report.html report.pdf structure.pdb run.json

``run.json`` is the aggregate every consumer (HTML console, PDF, DSH tool)
actually reads.
"""

from __future__ import annotations

import json
import time
import traceback
from dataclasses import dataclass, field, asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Dict, List, Optional

from . import __version__


# --------------------------------------------------------------------------
# evidence
# --------------------------------------------------------------------------

@dataclass
class Evidence:
    """One retrieved fact's provenance.

    ``url`` must be a real, fetchable link the user can click. If a value was
    computed locally (RDKit, Vina, a formula) use ``source="local:<tool>"`` and
    leave ``url`` empty — never invent a link.
    """

    source: str
    url: str = ""
    note: str = ""
    retrieved: str = ""

    def __post_init__(self) -> None:
        if not self.retrieved:
            self.retrieved = datetime.now(timezone.utc).isoformat(timespec="seconds")

    def to_dict(self) -> Dict[str, str]:
        return asdict(self)


# --------------------------------------------------------------------------
# step result
# --------------------------------------------------------------------------

@dataclass
class StepResult:
    """Envelope for one pipeline stage."""

    id: str
    index: int
    title: str
    ok: bool = True
    data: Dict[str, Any] = field(default_factory=dict)
    evidence: List[Evidence] = field(default_factory=list)
    warnings: List[str] = field(default_factory=list)
    errors: List[str] = field(default_factory=list)
    started_at: str = ""
    duration_ms: int = 0
    skipped: bool = False

    def warn(self, message: str) -> None:
        self.warnings.append(str(message))

    def fail(self, message: str) -> None:
        self.ok = False
        self.errors.append(str(message))

    def add_evidence(self, source: str, url: str = "", note: str = "") -> Evidence:
        ev = Evidence(source=source, url=url, note=note)
        self.evidence.append(ev)
        return ev

    def to_dict(self) -> Dict[str, Any]:
        out = asdict(self)
        out["evidence"] = [e.to_dict() for e in self.evidence]
        return out

    @classmethod
    def from_dict(cls, raw: Dict[str, Any]) -> "StepResult":
        raw = dict(raw)
        raw["evidence"] = [Evidence(**e) for e in raw.get("evidence", [])]
        known = {f for f in cls.__dataclass_fields__}
        return cls(**{k: v for k, v in raw.items() if k in known})


# --------------------------------------------------------------------------
# timing helper
# --------------------------------------------------------------------------

class StepClock:
    """Context manager that fills a StepResult's timing and traps exceptions.

    A stage that raises is recorded as failed but the pipeline keeps going:
    later stages can still contribute, and the console shows which step broke.
    """

    def __init__(self, result: StepResult) -> None:
        self.result = result
        self._t0 = 0.0

    def __enter__(self) -> StepResult:
        self._t0 = time.perf_counter()
        self.result.started_at = datetime.now(timezone.utc).isoformat(timespec="seconds")
        return self.result

    def __exit__(self, exc_type, exc, tb) -> bool:
        self.result.duration_ms = int((time.perf_counter() - self._t0) * 1000)
        if exc is not None:
            self.result.ok = False
            self.result.errors.append(f"{exc_type.__name__}: {exc}")
            self.result.data.setdefault("_traceback", traceback.format_exc()[-4000:])
            return True  # swallow: recorded, not fatal
        return False


# --------------------------------------------------------------------------
# run aggregate
# --------------------------------------------------------------------------

@dataclass
class Run:
    """The whole analysis for one input molecule."""

    slug: str
    query: str
    domain: str
    out_dir: Path
    steps: List[StepResult] = field(default_factory=list)
    created_at: str = field(
        default_factory=lambda: datetime.now(timezone.utc).isoformat(timespec="seconds")
    )

    # -- disk ------------------------------------------------------------
    def step_path(self, step: StepResult) -> Path:
        return self.out_dir / f"{step.index:02d}_{step.id}.json"

    def write_step(self, step: StepResult) -> Path:
        path = self.step_path(step)
        path.write_text(
            json.dumps(step.to_dict(), ensure_ascii=False, indent=2), encoding="utf-8"
        )
        return path

    def write_run(self) -> Path:
        payload = {
            "slug": self.slug,
            "query": self.query,
            "domain": self.domain,
            "created_at": self.created_at,
            "version": __version__,
            "steps": [s.to_dict() for s in self.steps],
        }
        path = self.out_dir / "run.json"
        path.write_text(json.dumps(payload, ensure_ascii=False, indent=2), encoding="utf-8")
        return path

    # -- access ----------------------------------------------------------
    def get(self, step_id: str) -> Optional[StepResult]:
        for step in self.steps:
            if step.id == step_id:
                return step
        return None

    def data(self, step_id: str) -> Dict[str, Any]:
        step = self.get(step_id)
        return step.data if step and step.ok else {}

    @classmethod
    def load(cls, run_dir: Path) -> "Run":
        raw = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
        return cls(
            slug=raw["slug"],
            query=raw["query"],
            domain=raw.get("domain", ""),
            out_dir=run_dir,
            steps=[StepResult.from_dict(s) for s in raw["steps"]],
            created_at=raw.get("created_at", ""),
        )


# --------------------------------------------------------------------------
# stage registry
# --------------------------------------------------------------------------

STEPS: List[Dict[str, Any]] = [
    {"id": "input", "index": 0, "title": "输入解析：名称 / SMILES / InChI / PDF → 唯一分子"},
    {"id": "functional", "index": 1, "title": "官能团与化学本体：官能团识别 + 物化性质"},
    {"id": "structure3d", "index": 2, "title": "三维结构：构象生成与可视化"},
    {"id": "labels", "index": 3, "title": "说明书与类似药物：功能与机制检索"},
    {"id": "kg", "index": 4, "title": "知识图谱推理：靶点、机理与副作用"},
    {"id": "report", "index": 5, "title": "报告输出：HTML 控制台与 PDF"},
]


def blank_step(step_id: str) -> StepResult:
    """Create an unstarted StepResult from the registry entry."""
    for spec in STEPS:
        if spec["id"] == step_id:
            return StepResult(id=spec["id"], index=spec["index"], title=spec["title"])
    raise KeyError(f"unknown step id: {step_id}")
