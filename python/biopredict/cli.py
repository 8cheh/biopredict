"""Command line entry point.

Enhanced commands for the BioPredict drug analysis pipeline:

    biopredict run --query "阿司匹林" --domain 心血管
    biopredict step --run-dir artifacts/aspirin --step functional
    biopredict show --run-dir artifacts/aspirin
    biopredict config --init              # create default config file
    biopredict stages list                # list available stages
    biopredict cache stats                # show cache statistics
    biopredict validate                   # run self-check

Output is plain text on purpose: it is also the format the DSH plugin tool
returns, so what a human sees in a terminal and what the agent sees agree.
"""

from __future__ import annotations

import argparse
import configparser
import json
import sys
import time
from pathlib import Path
from typing import List, Optional

from biopredict import __version__ as PKG_VERSION

from .contract import STEPS, StepResult
from .pipeline import rerun_step, run_query
from .molecule import display_name, identifiers
from .cache import get_cache, set_cache_enabled
from .stages import get_registry

STEPS_IDS = [s["id"] for s in STEPS]


# --------------------------------------------------------------------------
# Configuration
# --------------------------------------------------------------------------

CONFIG_PATH = Path.home() / ".biopredict" / "config.ini"
DEFAULT_CONFIG = """
[general]
cache_dir = ~/.biopredict/cache
artifacts_dir = ./artifacts
max_concurrent_requests = 6
default_timeout = 30
enable_cache = true

[apis]
pubchem_rate = 20
chembl_rate = 10
opentargets_rate = 5
openfda_rate = 10
dailymed_rate = 5
arax_rate = 2

[report]
generate_pdf = true
generate_html = true
pdf_font_fallback = true
"""

def load_config() -> configparser.ConfigParser:
    """Load configuration from file, creating default if needed."""
    config = configparser.ConfigParser()
    config.read_string(DEFAULT_CONFIG)
    if CONFIG_PATH.exists():
        config.read(CONFIG_PATH)
    return config

def save_config(config: configparser.ConfigParser) -> None:
    """Save configuration to file."""
    CONFIG_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(CONFIG_PATH, "w") as f:
        config.write(f)


# --------------------------------------------------------------------------
# Progress display
# --------------------------------------------------------------------------

def _status(step: StepResult) -> str:
    if step.skipped:
        return "跳过"
    if not step.ok:
        return "失败"
    if step.warnings:
        return "警告"
    return "成功"


class ProgressDisplay:
    """Enhanced progress display with timing and ETA."""
    
    def __init__(self, total_steps: int = 6):
        self.total_steps = total_steps
        self.start_time = time.monotonic()
        self.step_times: List[float] = []
    
    def on_step(self, step: StepResult) -> None:
        mark = {"成功": "✔", "警告": "!", "失败": "✘", "跳过": "-"}[_status(step)]
        elapsed = time.monotonic() - self.start_time
        self.step_times.append(step.duration_ms / 1000.0)
        
        # ETA based on average step time so far
        avg_time = sum(self.step_times) / len(self.step_times) if self.step_times else 0
        remaining = self.total_steps - step.index - 1
        eta = avg_time * remaining
        
        print(
            f"  [{mark}] {step.index+1}/{self.total_steps} {step.title}"
            f"  ({step.duration_ms} ms, 证据 {len(step.evidence)} 条)"
            f"  已用 {elapsed:.1f}s  预计剩余 {eta:.1f}s",
            file=sys.stderr,
            flush=True,
        )
        for warning in step.warnings[:3]:
            print(f"       ! {warning}", file=sys.stderr, flush=True)
        for error in step.errors[:3]:
            print(f"       ✘ {error}", file=sys.stderr, flush=True)


def _summary(run) -> str:
    """The human-facing end-of-run block."""
    lines: List[str] = []
    molecule = {}
    input_step = run.get("input")
    if input_step and input_step.ok:
        molecule = (input_step.data or {}).get("molecule") or {}

    lines.append("=" * 66)
    lines.append(f"BioPredict 分析完成：{display_name(molecule) if molecule else run.query}")
    lines.append("=" * 66)
    if molecule:
        lines.append(f"  查询输入   : {run.query}  （领域：{run.domain or '未指定'}）")
        lines.append(
            f"  规范分子   : {molecule.get('formula') or '?'}"
            f"  MW {molecule.get('mw') or '?'} g/mol"
        )
        if molecule.get("isomeric_smiles"):
            lines.append(f"  SMILES     : {molecule['isomeric_smiles']}")
        if molecule.get("inchikey"):
            lines.append(f"  InChIKey   : {molecule['inchikey']}")
        ids = identifiers(molecule)
        if ids:
            lines.append("  交叉引用   : " + "  ".join(f"{i['label']}={i['value']}" for i in ids[:6]))

    lines.append("")
    lines.append("  步骤状态：")
    for step in run.steps:
        lines.append(
            f"    {step.index+1}. {step.title:<34} {_status(step):<4}"
            f" {step.duration_ms:>6} ms  证据 {len(step.evidence):>2}"
        )
        if step.skipped:
            continue
        for warning in step.warnings[:2]:
            lines.append(f"         ! {warning}")
        for error in step.errors[:2]:
            lines.append(f"         ✘ {error}")

    lines.append("")
    lines.append(f"  产物目录   : {run.out_dir}")
    report = run.get("report")
    if report and report.ok:
        lines.append(f"  HTML 控制台: {run.out_dir / 'report.html'}")
        lines.append(f"  PDF 报告   : {run.out_dir / 'report.pdf'}")
    lines.append(f"  运行记录   : {run.out_dir / 'run.json'}")
    return "\n".join(lines)


# --------------------------------------------------------------------------
# Commands
# --------------------------------------------------------------------------

def cmd_run(args: argparse.Namespace) -> int:
    options = {}
    if args.interactive:
        try:
            input("按回车开始分析…")
        except EOFError:
            pass

    config = load_config()
    enable_cache = config.getboolean("general", "enable_cache", fallback=True)
    if getattr(args, "no_cache", False):
        enable_cache = False
    set_cache_enabled(enable_cache)
    options["use_cache"] = enable_cache

    only = None
    if args.only:
        only = [s.strip() for s in args.only.split(",") if s.strip()]
        unknown = [s for s in only if s not in STEPS_IDS]
        if unknown:
            print(f"--only 含未知步骤：{', '.join(unknown)}；可选：{', '.join(STEPS_IDS)}",
                  file=sys.stderr)
            return 2

    progress = ProgressDisplay()
    print(f"BioPredict：正在分析 {args.query!r} …", file=sys.stderr, flush=True)
    run = run_query(
        args.query,
        args.domain,
        out_root=Path(args.out) if args.out else None,
        options=options,
        on_step=progress.on_step,
        only=only,
    )
    print(_summary(run))
    failed = [s for s in run.steps if not s.ok and not s.skipped]
    return 1 if len(failed) == len([s for s in run.steps if not s.skipped]) else 0


def cmd_step(args: argparse.Namespace) -> int:
    run_dir = Path(args.run_dir)
    if not (run_dir / "run.json").exists():
        print(f"找不到 {run_dir / 'run.json'}", file=sys.stderr)
        return 2
    try:
        step = rerun_step(run_dir, args.step)
    except Exception as exc:
        print(f"重跑 {args.step} 失败：{type(exc).__name__}: {exc}", file=sys.stderr)
        return 2
    print(f"{step.index+1}. {step.title} → {_status(step)}  ({step.duration_ms} ms)")
    for warning in step.warnings:
        print(f"  ! {warning}")
    for error in step.errors:
        print(f"  ✘ {error}")
    return 0 if step.ok else 1


def cmd_show(args: argparse.Namespace) -> int:
    run_dir = Path(args.run_dir)
    if not (run_dir / "run.json").exists():
        print(f"找不到 {run_dir / 'run.json'}", file=sys.stderr)
        return 2
    from .contract import Run
    print(_summary(Run.load(run_dir)))
    if args.json:
        raw = json.loads((run_dir / "run.json").read_text(encoding="utf-8"))
        print(json.dumps(raw, ensure_ascii=False, indent=2))
    return 0


def cmd_config(args: argparse.Namespace) -> int:
    config = load_config()
    if args.init:
        save_config(config)
        print(f"已创建默认配置文件: {CONFIG_PATH}")
        return 0
    if args.show:
        for section in config.sections():
            print(f"[{section}]")
            for key, val in config.items(section):
                print(f"  {key} = {val}")
            print()
        return 0
    if args.set:
        section, key, value = args.set
        if not config.has_section(section):
            config.add_section(section)
        config.set(section, key, value)
        save_config(config)
        print(f"已设置 [{section}] {key} = {value}")
        return 0
    print("用法: biopredict config --init | --show | --set SECTION KEY VALUE")
    return 1


def cmd_stages(args: argparse.Namespace) -> int:
    registry = get_registry()
    if args.list:
        print("可用阶段:")
        for stage in registry.list_stages():
            status = "启用" if stage["enabled"] else "禁用"
            deps = ", ".join(stage["dependencies"]) if stage["dependencies"] else "无"
            print(f"  {stage['id']} (顺序 {stage['index']}): {stage['title']} [{status}]")
            print(f"    依赖: {deps}")
            print(f"    类: {stage['class']}")
        print(f"\n执行顺序: {' → '.join(registry.execution_order())}")
        return 0
    if args.enable:
        registry.enable(args.enable)
        print(f"已启用阶段: {args.enable}")
        return 0
    if args.disable:
        registry.disable(args.disable)
        print(f"已禁用阶段: {args.disable}")
        return 0
    print("用法: biopredict stages --list | --enable ID | --disable ID")
    return 1


def cmd_cache(args: argparse.Namespace) -> int:
    cache = get_cache()
    if args.stats:
        stats = cache.stats()
        print("缓存统计:")
        for key, val in stats.to_dict().items():
            print(f"  {key}: {val}")
        return 0
    if args.clear:
        count = cache.clear()
        print(f"已清除 {count} 个缓存条目")
        return 0
    if args.warm:
        # Warm with common drugs
        from .cache import warm_cache
        entries = [
            {"url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/aspirin/cids/JSON", "method": "GET", "response": {"IdentifierList": {"CID": [2244]}}, "ttl": 86400},
            {"url": "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/metformin/cids/JSON", "method": "GET", "response": {"IdentifierList": {"CID": [4091]}}, "ttl": 86400},
        ]
        count = warm_cache(entries)
        print(f"已预热 {count} 个缓存条目")
        return 0
    print("用法: biopredict cache --stats | --clear | --warm")
    return 1


def cmd_validate(args: argparse.Namespace) -> int:
    """Run self-check validation."""
    from .selfcheck import main as selfcheck_main
    argv = []
    if args.quick:
        argv.append("--quick")
    if args.run_dir:
        argv.extend(["--run-dir", args.run_dir])
    if args.stage:
        argv.extend(["--stage", args.stage])
    return selfcheck_main(argv)


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        prog="biopredict",
        description="BioPredict —— 药物分子六段分析流水线（官能团 / 三维 / 说明书 / 知识图谱 / 报告）",
    )
    parser.add_argument("--version", action="version", version=f"BioPredict {PKG_VERSION}")
    sub = parser.add_subparsers(dest="command", required=True)

    # run command
    run_p = sub.add_parser("run", help="跑完整流水线")
    run_p.add_argument("--query", "-q", required=True, help="药名 / SMILES / InChI / 分子式 / PDF 路径")
    run_p.add_argument("--domain", "-d", default="", help="治疗领域，如 心血管、抗肿瘤")
    run_p.add_argument("--out", "-o", default="", help="产物根目录（默认 artifacts/）")
    run_p.add_argument("--only", default="", help="只跑这些步骤，逗号分隔，如 input,functional")
    run_p.add_argument("--interactive", action="store_true", help="开始前等一次回车（便于观察）")
    run_p.add_argument("--no-cache", action="store_true", help="禁用缓存")
    run_p.set_defaults(func=cmd_run)

    # step command
    step_p = sub.add_parser("step", help="只重跑一个步骤")
    step_p.add_argument("--run-dir", required=True, help="已有运行目录")
    step_p.add_argument("--step", required=True, choices=STEPS_IDS,
                        help="步骤 id：" + "/".join(STEPS_IDS))
    step_p.set_defaults(func=cmd_step)

    # show command
    show_p = sub.add_parser("show", help="查看已有运行结果")
    show_p.add_argument("--run-dir", required=True, help="运行目录")
    show_p.add_argument("--json", action="store_true", help="同时打印 run.json")
    show_p.set_defaults(func=cmd_show)

    # config command
    config_p = sub.add_parser("config", help="配置管理")
    config_p.add_argument("--init", action="store_true", help="创建默认配置文件")
    config_p.add_argument("--show", action="store_true", help="显示当前配置")
    config_p.add_argument("--set", nargs=3, metavar=("SECTION", "KEY", "VALUE"), help="设置配置项")
    config_p.set_defaults(func=cmd_config)

    # stages command
    stages_p = sub.add_parser("stages", help="阶段管理")
    stages_p.add_argument("--list", action="store_true", help="列出所有阶段")
    stages_p.add_argument("--enable", help="启用阶段")
    stages_p.add_argument("--disable", help="禁用阶段")
    stages_p.set_defaults(func=cmd_stages)

    # cache command
    cache_p = sub.add_parser("cache", help="缓存管理")
    cache_p.add_argument("--stats", action="store_true", help="显示缓存统计")
    cache_p.add_argument("--clear", action="store_true", help="清除缓存")
    cache_p.add_argument("--warm", action="store_true", help="预热常用药物缓存")
    cache_p.set_defaults(func=cmd_cache)

    # validate command
    validate_p = sub.add_parser("validate", help="运行自检验证")
    validate_p.add_argument("--quick", action="store_true", help="仅检查契约，不联网")
    validate_p.add_argument("--run-dir", help="检查指定运行目录")
    validate_p.add_argument("--stage", help="只检查指定阶段")
    validate_p.set_defaults(func=cmd_validate)

    return parser


def main(argv: Optional[List[str]] = None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":
    raise SystemExit(main())
