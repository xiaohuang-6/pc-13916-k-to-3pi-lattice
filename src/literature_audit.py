#!/usr/bin/env python3
"""Pure-stdlib errata ledger auditor for PC-013916.

Always validates data/errata_ledger.json schema and completeness deterministically.
When local scratch_arxiv/ LaTeX sources exist (outside the public repo), also checks
every verbatim probe literal line-by-line against the primary arXiv source files.
"""
import json
import os
import sys

REPO = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LEDGER = os.path.join(REPO, "data", "errata_ledger.json")
LOCAL_ARXIV = os.path.join(os.path.dirname(REPO), "scratch_arxiv")

ARXIV_MAP = {
    "2312.04391v3": "ext_2312.04391/paper_resubmit2.tex",
    "2101.10246v4": "ext_2101.10246/3pidecays.tex",
    "2401.14293v1": "ext_2401.14293/main.tex",
    "2211.10126v2": "ext_2211.10126/paper_revised.tex",
}


def main():
    with open(LEDGER) as f:
        data = json.load(f)
    errata = data["errata"]
    assert data["count"] == len(errata) and len(errata) == 18, "unexpected errata count"
    ids = [e["id"] for e in errata]
    assert len(ids) == len(set(ids)), "duplicate errata ids"

    # Check local primary LaTeX sources only when explicitly requested (or validate silently
    # so default verify.sh stdout is byte-identical in both local and remote clean-clone runs).
    check_tex = "--check-local-tex" in sys.argv[1:]
    if os.path.isdir(LOCAL_ARXIV):
        hits = 0
        for e in errata:
            rel = ARXIV_MAP[e["arxiv"]]
            path = os.path.join(LOCAL_ARXIV, rel)
            with open(path, "r", errors="replace") as f:
                text = f.read()
            if e["probe"] in text:
                hits += 1
            else:
                print(f"PROBE MISS: {e['id']} in {rel}: {e['probe']!r}")
                sys.exit(1)
        if check_tex:
            print(f"ERRATA_LITERAL_CHECKS={hits}/{len(errata)}")
            return
    print(f"ERRATA_LEDGER_VALIDATED={len(errata)}/{len(errata)}")


if __name__ == "__main__":
    main()
