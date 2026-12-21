"""Check lecture.ipynb against the assignment's formal rules. Prints PASS/FAIL per item.

Usage:  python tools/check_notebook.py [path/to/lecture.ipynb]
Exit code 0 if every check passes, 1 otherwise.
"""

from __future__ import annotations

import re
import sys
from pathlib import Path

import nbformat

HEADING = re.compile(r"^##\s+(\d)\.\s.*\((\d+)\s*min\)\s*$", re.MULTILINE)
ABSOLUTE_PATH = re.compile(r"(/Users/|/home/|[A-Za-z]:\\\\)")


def run_checks(path: Path) -> list[tuple[str, bool, str]]:
    """Return (check name, passed, detail) for every rule."""
    nb = nbformat.read(path, as_version=4)
    md = "\n".join(c.source for c in nb.cells if c.cell_type == "markdown")
    code_cells = [c for c in nb.cells if c.cell_type == "code"]
    code = "\n".join(c.source for c in code_cells)
    results = []

    sections = {int(n): int(m) for n, m in HEADING.findall(md)}
    results.append(("sections 0-8 present with '(N min)'", sorted(sections) == list(range(9)),
                    f"found {sorted(sections)}"))
    results.append(("minutes add up to 60", sum(sections.values()) == 60,
                     f"sum = {sum(sections.values())}"))

    longest = max(len(c.source.splitlines()) for c in code_cells)
    results.append(("no code cell longer than 20 lines", longest <= 20, f"longest = {longest}"))

    techniques = set(re.findall(r"#\s*Technique:\s*([^—\n-]+)", code))
    techniques = {t.strip().lower() for t in techniques}
    results.append((">= 5 distinct '# Technique:' markers", len(techniques) >= 5,
                    f"{len(techniques)}: {sorted(techniques)}"))

    n_predict = sum("🔮 Predict" in c.source for c in nb.cells if c.cell_type == "markdown")
    results.append((">= 3 Predict cells", n_predict >= 3, f"{n_predict}"))

    n_asserts = len(re.findall(r"^\s*assert\s|assert_allclose|assert_array_less", code, re.MULTILINE))
    results.append((">= 3 automated checks (assert)", n_asserts >= 3, f"{n_asserts}"))

    abs_paths = ABSOLUTE_PATH.findall(code + md)
    results.append(("no absolute paths", not abs_paths, f"{abs_paths}"))

    dirty = [i for i, c in enumerate(code_cells) if c.outputs or c.execution_count is not None]
    results.append(("outputs cleared", not dirty, f"cells with output: {dirty[:5]}"))

    results.append(("Colab badge present", "colab-badge.svg" in md, ""))
    return results


def main() -> int:
    path = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parents[1] / "lecture.ipynb"
    results = run_checks(path)
    for name, ok, detail in results:
        print(f"{'PASS' if ok else 'FAIL'}  {name:42s} {detail}")
    return 0 if all(ok for _, ok, _ in results) else 1


if __name__ == "__main__":
    sys.exit(main())
