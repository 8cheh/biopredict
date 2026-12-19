import importlib.metadata as md
import json
from pathlib import Path

print("=== venv 已安装的第三方包 ===")
skip = {"pip", "setuptools", "wheel"}
for d in sorted(md.distributions(), key=lambda x: (x.metadata["Name"] or "").lower()):
    name = d.metadata["Name"]
    if name.lower() in skip:
        continue
    print(f"  {name:<24} {d.version}")

print()
print("=== 各包在项目中的实际用途 ===")
usage = {
    "rdkit": "化学核心：SMILES/InChI 解析、描述符、官能团 SMARTS 匹配、ETKDG 构象、MMFF94s 优化、PAINS/Brenk 过滤、2D 绘图",
    "reportlab": "PDF 报告生成",
    "pymupdf": "仅自检用：读回 PDF 验证中文渲染与结构图",
    "pypdf": "M0 的 PDF 输入解析（抽取说明书/文献里的结构标识）",
    "numpy": "rdkit 的依赖，未直接使用",
    "pillow": "rdkit 绘图的依赖，未直接使用",
}
for name, why in usage.items():
    print(f"  {name:<12} {why}")

print()
print("=== 前端（零依赖，手写） ===")
root = Path(__file__).resolve().parent.parent
css = (root / "web" / "console.css").read_text(encoding="utf-8")
js = (root / "web" / "console.js").read_text(encoding="utf-8")
print(f"  console.css {len(css.splitlines())} 行    console.js {len(js.splitlines())} 行")
print(f"  CSS @import: {'有' if '@import' in css else '无'}    CSS url(): {'有' if 'url(' in css else '无'}")
frameworks = [f for f in ("react", "vue", "jquery", "angular", "svelte") if f in js.lower()]
print(f"  前端框架引用: {frameworks if frameworks else '无（vanilla JS）'}")
print(f"  唯一外部运行时依赖: 3Dmol.js（CDN，仅 3D 视图需要）")

print()
print("=== Node 插件层 ===")
src = (root / "index.js").read_text(encoding="utf-8")
pkg = json.loads((root / "package.json").read_text(encoding="utf-8"))
builtins = sorted({m for m in __import__("re").findall(r"from '(node:[^']+)'", src)})
print(f"  node 内建模块: {', '.join(builtins)}")
print(f"  dependencies: {list((pkg.get('dependencies') or {}).keys()) or '(无)'}")
print(f"  peerDependencies: {list((pkg.get('peerDependencies') or {}).keys()) or '(无)'}")
hosts = sorted(set(__import__("re").findall(r"hostImport\('([^']+)'", src)))
print(f"  运行时从 DSH host 解析: {hosts}")
