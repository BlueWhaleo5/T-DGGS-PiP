#!/usr/bin/env python3
"""Static checks of the paper source (no LaTeX needed): cited keys exist in refs.bib, every \\R{key} has a value, every \\ref has a
\\label, every \\input / \\includegraphics target exists, braces balance per file, and no digit-bearing number sneaks into the prose
outside a macro (reported as warnings to review, not errors).

    python latex/scripts/lint_paper.py
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

L = Path(__file__).resolve().parent.parent


def tex_files() -> list[Path]:
    seen, todo = [], [L / "main.tex"]
    while todo:
        p = todo.pop(0)
        if p in seen or not p.exists():
            continue
        seen.append(p)
        for m in re.finditer(r"\\input\{([^}]+)\}", strip_comments(p.read_text(encoding="utf-8"))):
            todo.append(L / (m.group(1) if m.group(1).endswith(".tex") else m.group(1) + ".tex"))
    return seen


def strip_comments(s: str) -> str:
    return re.sub(r"(?<!\\)%.*", "", s)


def main() -> int:
    files = tex_files()
    src = {p: strip_comments(p.read_text(encoding="utf-8")) for p in files}
    allsrc = "\n".join(src.values())
    errors, warnings = [], []
    bib = (L / "refs.bib").read_text(encoding="utf-8")
    keys = set(re.findall(r"@\w+\{([^,]+),", bib))
    for p, s in src.items():
        for m in re.finditer(r"\\cite\{([^}]+)\}", s):
            for k in m.group(1).split(","):
                if k.strip() not in keys:
                    errors.append(f"{p.name}: unknown citation {k.strip()}")
    vals = dict(re.findall(r"pipR@([^\\]+)\\endcsname\{([^}]*)\}", (L / "generated" / "results.tex").read_text(encoding="utf-8")))
    vals.update({"spec." + k: v for k, v in re.findall(r"\\specnum\{([^}]+)\}\{([^}]*)\}", (L / "data" / "spec_numbers.tex").read_text(encoding="utf-8"))})
    for p, s in src.items():
        for k in re.findall(r"\\R\{([^}]+)\}", s):
            if k not in vals and p.name not in ("results.tex",):
                errors.append(f"{p.name}: no value for \\R{{{k}}}")
    labels = set(re.findall(r"\\label\{([^}]+)\}", allsrc))
    for p, s in src.items():
        for k in re.findall(r"\\ref\{([^}]+)\}", s):
            if k not in labels:
                errors.append(f"{p.name}: undefined \\ref{{{k}}}")
        for g in re.findall(r"\\includegraphics(?:\[[^]]*\])?\{([^}]+)\}", s):
            if not (L / g).exists():
                errors.append(f"{p.name}: missing graphic {g}")
        depth = 0
        for ch in re.sub(r"\\[{}]", "", s):
            depth += (ch == "{") - (ch == "}")
            if depth < 0:
                break
        if depth != 0:
            errors.append(f"{p.name}: unbalanced braces ({depth:+d})")
        if p.parent.name == "sections":
            prose = re.sub(r"\\R\{[^}]*\}|\\(ref|label|cite|input|includegraphics)(\[[^]]*\])?\{[^}]*\}|\$[^$]*\$", "", s)
            for m in re.finditer(r"(?<![\w.\\-])\d+(?:\.\d+)?\s*(?:\\,)?(?:\\%|ns|MB|GHz|Mpts|\$\\times|x\b)", prose):
                warnings.append(f"{p.name}: hand-typed measurement? '{m.group(0)}'")
    for e in errors:
        print("ERROR", e)
    for w in warnings:
        print("warn ", w)
    print(f"{len(files)} files, {len(errors)} errors, {len(warnings)} warnings")
    return 1 if errors else 0


if __name__ == "__main__":
    sys.exit(main())
