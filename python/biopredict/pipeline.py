"""Pipeline orchestrator - legacy compatibility layer.

This module maintains backward compatibility with the old Pipeline class
while delegating to the new stages-based architecture.
"""

from __future__ import annotations

import traceback
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional

from .contract import Run, StepResult, STEPS, blank_step
from .molecule import display_name, is_resolved, slugify, key_salt
from .stages import PipelineExecutor, get_registry, rerun_stage as _rerun_stage


def default_out_root() -> Path:
    """artifacts/ next to the package, regardless of the caller's cwd."""
    here = Path(__file__).resolve().parent          # .../python/biopredict
    return here.parent.parent / "artifacts"          # .../Biopredict/artifacts


class Pipeline:
    """Legacy Pipeline class - delegates to PipelineExecutor."""
    
    def __init__(
        self,
        query: str,
        domain: str = "",
        *,
        out_root: Optional[Path] = None,
        options: Optional[Dict[str, Any]] = None,
        on_step: Optional[Callable[[StepResult], None]] = None,
        only: Optional[List[str]] = None,
    ) -> None:
        self.query = query
        self.domain = domain
        self.out_root = Path(out_root) if out_root else default_out_root()
        self.options = dict(options or {})
        self.on_step = on_step
        self.only = only
        self.slug = slugify(query)
        self.out_dir = self.out_root / self.slug
        self.run = Run(slug=self.slug, query=query, domain=domain, out_dir=self.out_dir)
        self._executor = PipelineExecutor(
            services={},
            checkpoint=True,
        )
        if on_step:
            self._executor.add_progress_callback(on_step)

    def _emit(self, step: StepResult) -> None:
        self.run.steps.append(step)
        self.run.write_step(step)
        if self.on_step is not None:
            try:
                self.on_step(step)
            except Exception:
                pass

    def _skip(self, step_id: str, reason: str) -> StepResult:
        step = blank_step(step_id)
        step.skipped = True
        step.ok = False
        step.warn(f"跳过：{reason}")
        return step

    def _rename_to(self, new_slug: str) -> None:
        """Rename the run directory once the molecule's real name is known."""
        if not new_slug or new_slug == self.run.slug:
            return
        target = self.out_root / new_slug
        if target.exists() and target != self.out_dir:
            target = self.out_root / f"{new_slug}-{key_salt({'query': self.query})}"
        try:
            self.out_dir.rename(target)
        except OSError:
            return
        self.out_dir = target
        self.run.out_dir = target
        self.run.slug = new_slug
        self.slug = new_slug

    def run_all(self) -> Run:
        """Execute every stage that has an implementation, in order."""
        result = self._executor.execute(
            self.query,
            self.domain,
            out_root=self.out_root,
            options=self.options,
            only=self.only,
        )
        # Copy results back to self.run for compatibility
        self.run.steps = result.steps
        self.run.slug = result.slug
        self.run.out_dir = result.out_dir
        self.out_dir = result.out_dir
        return self.run


def run_query(
    query: str,
    domain: str = "",
    *,
    out_root: Optional[Path] = None,
    options: Optional[Dict[str, Any]] = None,
    on_step: Optional[Callable[[StepResult], None]] = None,
    only: Optional[List[str]] = None,
) -> Run:
    """Convenience wrapper: analyse one query and return the finished Run."""
    from .stages import run_pipeline
    return run_pipeline(
        query, domain, out_root=out_root, options=options, on_step=on_step, only=only
    )


def rerun_step(run_dir: Path, step_id: str) -> StepResult:
    """Re-execute one stage of an existing run, replacing its result on disk."""
    return _rerun_stage(run_dir, step_id)
