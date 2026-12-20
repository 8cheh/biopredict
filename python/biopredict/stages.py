"""Plugin architecture for BioPredict stages.

Defines the stage interface, registry, and pipeline execution framework
that allows stages to be developed, tested, and replaced independently.
"""

from __future__ import annotations

import abc
import importlib
import inspect
import threading
import time
import traceback
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Dict, List, Optional, Protocol, Type, Union

from .contract import Run, StepResult, STEPS, blank_step
from .molecule import display_name, is_resolved, slugify


# --------------------------------------------------------------------------
# Stage interface
# --------------------------------------------------------------------------

class StageContext:
    """Context passed to each stage during execution.
    
    Immutable after construction - stages should not modify it directly.
    Use the returned StepResult to communicate changes.
    """
    
    def __init__(
        self,
        run_dir: Path,
        run: Run,
        options: Dict[str, Any],
        record: Dict[str, Any],
        services: Optional[Dict[str, Any]] = None,
    ):
        self.run_dir = run_dir
        self.run = run
        self.options = options
        self.record = record
        self.services = services or {}
        self.start_time = time.monotonic()
    
    @property
    def duration_ms(self) -> int:
        return int((time.monotonic() - self.start_time) * 1000)


class Stage(Protocol):
    """Protocol for a pipeline stage.
    
    Each stage must implement a run() method that takes a record and context,
    and returns a StepResult. Stages should be stateless and idempotent.
    """
    
    id: str
    title: str
    index: int
    dependencies: List[str]  # stage ids that must run before this one
    
    def run(self, record: Dict[str, Any], ctx: StageContext) -> StepResult:
        """Execute the stage and return its result."""
        ...


class BaseStage:
    """Base implementation of a stage with common functionality."""
    
    id: str = ""
    title: str = ""
    index: int = 0
    dependencies: List[str] = field(default_factory=list)
    
    def __init__(self, services: Optional[Dict[str, Any]] = None):
        self._services = services or {}
    
    def run(self, record: Dict[str, Any], ctx: StageContext) -> StepResult:
        """Execute the stage. Override in subclasses."""
        step = blank_step(self.id)
        step.fail(f"Stage {self.id} not implemented")
        return step
    
    def _emit_warning(self, step: StepResult, message: str) -> None:
        step.warn(message)
    
    def _emit_error(self, step: StepResult, message: str) -> None:
        step.fail(message)
    
    def _add_evidence(self, step: StepResult, source: str, url: str = "", note: str = "") -> None:
        step.add_evidence(source, url, note)
    
    def get_service(self, name: str, default: Any = None) -> Any:
        """Get a service from the context."""
        return self._services.get(name, default)


# --------------------------------------------------------------------------
# Stage registry
# --------------------------------------------------------------------------

@dataclass
class StageRegistration:
    """Registration info for a stage."""
    stage_class: Type[BaseStage]
    id: str
    title: str
    index: int
    dependencies: List[str] = field(default_factory=list)
    factory: Callable[[], BaseStage] = field(default_factory=lambda: lambda: None)
    enabled: bool = True


class StageRegistry:
    """Registry of available pipeline stages.
    
    Supports dynamic registration, enabling/disabling, and dependency resolution.
    """
    
    def __init__(self):
        self._stages: Dict[str, StageRegistration] = {}
        self._execution_order: List[str] = []
    
    def register(
        self,
        stage_class: Type[BaseStage],
        id: Optional[str] = None,
        title: Optional[str] = None,
        index: Optional[int] = None,
        dependencies: Optional[List[str]] = None,
        factory: Optional[Callable[[], BaseStage]] = None,
    ) -> None:
        """Register a stage class."""
        sid = id or getattr(stage_class, "id", stage_class.__name__.lower())
        stitle = title or getattr(stage_class, "title", sid)
        sindex = index if index is not None else getattr(stage_class, "index", 0)
        
        # Handle dependencies carefully - getattr on class may return Field object
        sdeps = dependencies
        if sdeps is None:
            dep_attr = getattr(stage_class, "dependencies", None)
            if isinstance(dep_attr, list):
                sdeps = dep_attr
            else:
                sdeps = []
        
        sfactory = factory or (lambda: stage_class())
        
        self._stages[sid] = StageRegistration(
            stage_class=stage_class,
            id=sid,
            title=stitle,
            index=sindex,
            dependencies=sdeps,
            factory=sfactory,
        )
        self._recompute_order()
    
    def _recompute_order(self) -> None:
        """Compute topological order based on dependencies."""
        # Kahn's algorithm. Disabled stages are removed before computing the
        # order; their dependants are still scheduled (the executor marks
        # missing upstream as warnings) but keep index-based ordering.
        active = {sid: reg for sid, reg in self._stages.items() if reg.enabled}
        in_degree = {sid: 0 for sid in active}
        # in_degree[X] counts X's prerequisites (edges dep -> reg.id). The old
        # code incremented in_degree[dep] instead, so every graph with a real
        # dependency chain fell into the "cycle" fallback and ordering was
        # silently index-based; a dependency that contradicts the index was
        # ignored.
        for reg in active.values():
            for dep in dict.fromkeys(reg.dependencies):
                if dep in in_degree:
                    in_degree[reg.id] += 1

        queue = [sid for sid, deg in in_degree.items() if deg == 0]
        queue.sort(key=lambda sid: active[sid].index)
        order = []

        while queue:
            sid = queue.pop(0)
            order.append(sid)
            for reg in active.values():
                if sid in dict.fromkeys(reg.dependencies):
                    in_degree[reg.id] -= 1
                    if in_degree[reg.id] == 0:
                        queue.append(reg.id)
            queue.sort(key=lambda sid: active[sid].index)

        if len(order) != len(active):
            # Cycle detected - fall back to index-based order
            order = [r.id for r in sorted(active.values(), key=lambda x: x.index)]

        self._execution_order = order
    
    def unregister(self, stage_id: str) -> bool:
        """Unregister a stage."""
        if stage_id in self._stages:
            del self._stages[stage_id]
            self._recompute_order()
            return True
        return False
    
    def enable(self, stage_id: str) -> bool:
        """Enable a stage."""
        if stage_id in self._stages:
            self._stages[stage_id].enabled = True
            self._recompute_order()
            return True
        return False
    
    def disable(self, stage_id: str) -> bool:
        """Disable a stage."""
        if stage_id in self._stages:
            self._stages[stage_id].enabled = False
            self._recompute_order()
            return True
        return False
    
    def get(self, stage_id: str) -> Optional[StageRegistration]:
        """Get stage registration by ID."""
        return self._stages.get(stage_id)
    
    def create(self, stage_id: str) -> Optional[BaseStage]:
        """Create an instance of a stage."""
        reg = self._stages.get(stage_id)
        if reg and reg.enabled:
            return reg.factory()
        return None
    
    def execution_order(self) -> List[str]:
        """Get the computed execution order."""
        return self._execution_order.copy()
    
    def list_stages(self) -> List[Dict[str, Any]]:
        """List all registered stages."""
        return [
            {
                "id": reg.id,
                "title": reg.title,
                "index": reg.index,
                "dependencies": reg.dependencies,
                "enabled": reg.enabled,
                "class": reg.stage_class.__name__,
            }
            for reg in self._stages.values()
        ]


# Global registry
_global_registry: Optional[StageRegistry] = None
_registry_lock = threading.Lock()


def get_registry() -> StageRegistry:
    """Get or create the global stage registry."""
    global _global_registry
    with _registry_lock:
        if _global_registry is None:
            _global_registry = StageRegistry()
            _register_builtin_stages(_global_registry)
        return _global_registry


def _register_builtin_stages(registry: StageRegistry) -> None:
    """Register built-in stages using lazy imports."""

    def make_factory(module_name: str, func_name: str = "run"):
        def factory():
            module = importlib.import_module(module_name)
            runner = getattr(module, func_name)

            class FunctionStage(BaseStage):
                def run(self, record: Dict[str, Any], ctx: StageContext) -> StepResult:
                    return runner(record, {
                        "run_dir": ctx.run_dir,
                        "run": ctx.run,
                        "options": ctx.options,
                        "record": ctx.record,
                    })
            return FunctionStage()
        return factory
    
    # Register each built-in stage
    builtin_stages = [
        ("input", "biopredict.m0_input", "输入解析：名称 / SMILES / InChI / PDF → 唯一分子", 0, []),
        ("functional", "biopredict.m1_functional", "官能团与化学本体：官能团识别 + 物化性质", 1, ["input"]),
        ("structure3d", "biopredict.m2_structure3d", "三维结构：构象生成与可视化", 2, ["input", "functional"]),
        ("labels", "biopredict.m3_labels", "说明书与类似药物：功能与机制检索", 3, ["input", "functional"]),
        ("kg", "biopredict.m4_kg", "知识图谱推理：靶点、机理与副作用", 4, ["input", "functional", "labels"]),
        ("report", "biopredict.m5_report", "报告输出：HTML 控制台与 PDF", 5, ["input", "functional", "structure3d", "labels", "kg"]),
    ]
    
    for sid, module, title, index, deps in builtin_stages:
        registry.register(
            stage_class=type(f"{sid.title()}Stage", (BaseStage,), {}),
            id=sid,
            title=title,
            index=index,
            dependencies=deps,
            factory=make_factory(module),
        )


# --------------------------------------------------------------------------
# Pipeline executor
# --------------------------------------------------------------------------

class PipelineExecutor:
    """Executes a pipeline with the registered stages.
    
    Features:
    - Parallel execution where dependencies allow
    - Checkpointing (save after each stage)
    - Resume from failure
    - Progress callbacks
    - Service injection
    """
    
    def __init__(
        self,
        registry: Optional[StageRegistry] = None,
        services: Optional[Dict[str, Any]] = None,
        max_workers: int = 4,
        checkpoint: bool = True,
    ):
        self.registry = registry or get_registry()
        self.services = services or {}
        self.max_workers = max_workers
        self.checkpoint = checkpoint
        self._progress_callbacks: List[Callable[[StepResult], None]] = []
    
    def add_progress_callback(self, callback: Callable[[StepResult], None]) -> None:
        self._progress_callbacks.append(callback)
    
    def _emit_progress(self, step: StepResult) -> None:
        for cb in self._progress_callbacks:
            try:
                cb(step)
            except Exception:
                pass
    
    def execute(
        self,
        query: str,
        domain: str = "",
        out_root: Optional[Path] = None,
        options: Optional[Dict[str, Any]] = None,
        only: Optional[List[str]] = None,
        skip: Optional[List[str]] = None,
    ) -> Run:
        """Execute the full pipeline."""
        from .pipeline import default_out_root

        out_root = Path(out_root) if out_root else default_out_root()
        options = dict(options or {})
        skip_set = set(skip or [])
        only_set = set(only) if only else None

        # Apply the process-local cache switch once, so CLI/config options are
        # honoured by every stage and by background threads.
        from .cache import set_cache_enabled
        if "use_cache" in options:
            set_cache_enabled(bool(options["use_cache"]))

        # Create run
        slug = slugify(query)
        out_dir = out_root / slug
        out_dir.mkdir(parents=True, exist_ok=True)
        
        run = Run(slug=slug, query=query, domain=domain, out_dir=out_dir)
        record: Dict[str, Any] = {"query": query, "domain": domain}
        
        # Get execution order
        order = self.registry.execution_order()
        if only_set:
            order = [s for s in order if s in only_set]
        order = [s for s in order if s not in skip_set]
        
        # Execute stages
        for stage_id in order:
            if stage_id == "input" and not is_resolved(record):
                # M0 must run first
                pass
            elif not is_resolved(record):
                step = blank_step(stage_id)
                step.skipped = True
                step.ok = False
                step.warn("上游未解析出分子")
                run.steps.append(step)
                run.write_step(step)
                self._emit_progress(step)
                continue
            
            stage = self.registry.create(stage_id)
            if stage is None:
                step = blank_step(stage_id)
                step.skipped = True
                step.ok = False
                step.warn(f"阶段 {stage_id} 未注册或已禁用")
                run.steps.append(step)
                run.write_step(step)
                self._emit_progress(step)
                continue
            
            # Inject services into stage
            stage._services = self.services
            
            # Create context
            ctx = StageContext(out_dir, run, options, record, self.services)
            
            # Run stage
            step = blank_step(stage_id)
            try:
                produced = stage.run(dict(record), ctx)
            except Exception as exc:
                produced = blank_step(stage_id)
                produced.fail(f"{type(exc).__name__}: {exc}")
                produced.data["_traceback"] = traceback.format_exc()[-4000:]
            
            # Normalize
            produced.id = stage_id
            produced.index = self.registry.get(stage_id).index if self.registry.get(stage_id) else 0
            produced.title = produced.title or stage.title
            produced.data = produced.data or {}
            
            # Update record for next stage
            if stage_id == "input":
                molecule = (produced.data or {}).get("molecule") or {}
                if molecule:
                    record = dict(molecule)
                    record["query"] = query
                    record["domain"] = domain
                if is_resolved(record):
                    new_slug = slugify(display_name(record))
                    if new_slug != run.slug:
                        try:
                            target = out_root / new_slug
                            if target.exists() and target != out_dir:
                                from .molecule import key_salt
                                target = out_root / f"{new_slug}-{key_salt({'query': query})}"
                            out_dir.rename(target)
                            out_dir = target
                            run.out_dir = target
                            run.slug = new_slug
                        except OSError:
                            pass
            elif produced.ok:
                self._absorb(stage_id, produced.data or {}, record)
            
            run.steps.append(produced)
            run.write_step(produced)
            self._emit_progress(produced)
            
            if self.checkpoint:
                run.write_run()
        
        run.write_run()
        return run
    
    def _absorb(self, stage_id: str, data: Dict[str, Any], record: Dict[str, Any]) -> None:
        """Forward stage output to record for next stages."""
        if stage_id == "labels":
            keywords = data.get("indication_keywords") or []
            if keywords:
                record["_indication_keywords"] = keywords
                self.registry._stages.get("labels")  # touch
            sections = (data.get("label") or {}).get("sections") or {}
            if sections:
                record["_label_sections"] = sections


# --------------------------------------------------------------------------
# Convenience functions
# --------------------------------------------------------------------------

def run_pipeline(
    query: str,
    domain: str = "",
    *,
    out_root: Optional[Path] = None,
    options: Optional[Dict[str, Any]] = None,
    on_step: Optional[Callable[[StepResult], None]] = None,
    only: Optional[List[str]] = None,
    skip: Optional[List[str]] = None,
    services: Optional[Dict[str, Any]] = None,
) -> Run:
    """Execute the pipeline with default settings."""
    executor = PipelineExecutor(services=services)
    if on_step:
        executor.add_progress_callback(on_step)
    return executor.execute(query, domain, out_root=out_root, options=options, only=only, skip=skip)


def rerun_stage(
    run_dir: Path,
    stage_id: str,
    services: Optional[Dict[str, Any]] = None,
) -> StepResult:
    """Re-execute a single stage of an existing run.

    Rebuild the same small record the executor hands to every stage: the
    canonical molecule plus the two cross-stage values _absorb forwards from
    M3. Without these a re-run of M4 loses the label bucket even though the
    original run had it, making a repair look like data loss.
    """
    run = Run.load(run_dir)
    record: Dict[str, Any] = {}
    for step in run.steps:
        if step.id == "input":
            record.update((step.data or {}).get("molecule") or {})
        elif step.id == "labels":
            data = step.data or {}
            keywords = data.get("indication_keywords") or []
            if keywords:
                record["_indication_keywords"] = keywords
            sections = (data.get("label") or {}).get("sections") or {}
            if sections:
                record["_label_sections"] = sections
        elif step.id == stage_id:
            break
    
    registry = get_registry()
    stage = registry.create(stage_id)
    if stage is None:
        raise RuntimeError(f"Stage {stage_id} not available")
    
    stage._services = services or {}
    ctx = StageContext(run.out_dir, run, {}, record, services or {})

    produced = stage.run(dict(record), ctx)
    produced.id = stage_id
    produced.index = registry.get(stage_id).index if registry.get(stage_id) else 0
    produced.title = produced.title or stage.title
    produced.data = produced.data or {}
    
    # Replace in run
    for i, existing in enumerate(run.steps):
        if existing.id == stage_id:
            run.steps[i] = produced
            break
    else:
        run.steps.append(produced)
    
    run.write_step(produced)
    run.write_run()
    return produced


# --------------------------------------------------------------------------
# Testing support
# --------------------------------------------------------------------------

class StageTestHarness:
    """Test harness for individual stages."""
    
    def __init__(self, stage_id: str, services: Optional[Dict[str, Any]] = None):
        self.stage_id = stage_id
        self.services = services or {}
        self.registry = get_registry()
        self.stage = self.registry.create(stage_id)
        if not self.stage:
            raise ValueError(f"Stage {stage_id} not found")
        self.stage._services = self.services
    
    def run(self, record: Dict[str, Any], options: Optional[Dict[str, Any]] = None) -> StepResult:
        """Run the stage with a test record."""
        import tempfile
        with tempfile.TemporaryDirectory() as tmpdir:
            run_dir = Path(tmpdir)
            run = Run(slug="test", query="test", domain="test", out_dir=run_dir)
            ctx = StageContext(run_dir, run, options or {}, record, self.services)
            return self.stage.run(record, ctx)
    
    def assert_ok(self, result: StepResult) -> None:
        assert result.ok, f"Stage failed: {result.errors}"
    
    def assert_has_data(self, result: StepResult, *keys: str) -> None:
        self.assert_ok(result)
        for key in keys:
            assert key in (result.data or {}), f"Missing data key: {key}"


if __name__ == "__main__":
    # Demo: list stages and run pipeline
    registry = get_registry()
    print("Registered stages:")
    for stage in registry.list_stages():
        status = "enabled" if stage["enabled"] else "disabled"
        deps = ", ".join(stage["dependencies"]) if stage["dependencies"] else "none"
        print(f"  {stage['id']} ({stage['index']}): {stage['title']} [{status}] deps: {deps}")
    
    print("\nExecution order:", registry.execution_order())