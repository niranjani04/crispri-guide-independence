#!/usr/bin/env python
"""Count a report's words under the assignment's rule: 3,000 excluding figures
and references.

Excluded: headings, figure and table captions, table rows, image lines, and the
References, Use of AI tools, Data availability, Code availability and Author
Contributions sections. Everything else counts.

    envs/chromatin-venv/bin/python scripts/docs/wordcount.py docs/final_report.md
"""

import io
import re
import sys

SKIP_SECTIONS = ("References", "Use of AI", "Data avail", "Code avail",
                 "Author cont", "Author Cont")


def count(text: str) -> int:
    kept, skipping = [], False
    for line in text.split("\n"):
        s = line.strip()
        if s.startswith("## "):
            skipping = any(s.startswith("## " + k) for k in SKIP_SECTIONS)
            continue
        if s.startswith("#") or skipping:
            continue
        if s.startswith(("**Figure", "**Table", "|", "![")):
            continue
        kept.append(s)
    return len(re.findall(r"[A-Za-z0-9][A-Za-z0-9'\u2019\-\u2013%.]*", " ".join(kept)))


if __name__ == "__main__":
    for path in sys.argv[1:] or ["-"]:
        text = sys.stdin.read() if path == "-" else io.open(path, encoding="utf-8").read()
        n = count(text)
        flag = "" if n <= 3000 else f"  OVER by {n - 3000}"
        print(f"{n}\t{path}{flag}")
