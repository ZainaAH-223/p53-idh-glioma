"""Refresh selected sections of _parts.json from the live pipeline.

_parts.json is a cache of source sections cut out of p53_glioma_pipeline.py.
_build.py assembles the two track scripts from that cache, so editing the
pipeline alone does NOT change the track scripts - the cache must be refreshed
first. That is exactly how a fix can appear to be applied and not be.

Usage:  python3 _extract.py modules module_score run_pergene
"""
import ast
import json
import sys
from pathlib import Path

SRC = Path(__file__).parent / "p53_glioma_pipeline.py"
PARTS = Path(__file__).parent / "_parts.json"


def extract_function(src_lines, tree, name):
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.ClassDef)) and node.name == name:
            start = min([node.lineno] + [d.lineno for d in node.decorator_list]) - 1
            return "".join(src_lines[start:node.end_lineno])
    raise SystemExit(f"no top-level definition named {name!r}")


def extract_modules(src_lines):
    """The gene-module constant block: CANONICAL = [ ... up to the next banner."""
    start = next(i for i, l in enumerate(src_lines) if l.startswith("CANONICAL = ["))
    end = next(i for i in range(start + 1, len(src_lines))
               if src_lines[i].startswith("# ====="))
    return "".join(src_lines[start:end]).rstrip() + "\n"


def main(names):
    src_lines = SRC.read_text().splitlines(keepends=True)
    tree = ast.parse("".join(src_lines))
    parts = json.loads(PARTS.read_text())
    for name in names:
        before = parts.get(name, "")
        block = (extract_modules(src_lines) if name == "modules"
                 else extract_function(src_lines, tree, name))
        parts[name] = block
        flag = "unchanged" if block == before else "UPDATED"
        print(f"  {name}: {len(before)} -> {len(block)} chars  [{flag}]")
    PARTS.write_text(json.dumps(parts, indent=1))
    print(f"wrote {PARTS}")


if __name__ == "__main__":
    main(sys.argv[1:] or ["modules", "module_score", "run_pergene"])
