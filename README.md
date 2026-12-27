# PC-013916: Weak $K \to 3\pi$ decay amplitudes from lattice QCD

**Classification:** Partial result — **no weak matrix element $\langle 3\pi, L \mid \mathcal{H}_W \mid K, L \rangle$ or physical $K \to 3\pi$ decay amplitude is computed.** The charged-kaon Lellouch–Lüscher setup, box sizes, and input variations follow `arXiv:2312.04391v3`.

This repository combines (a) reproductions and independent cross-checks of published $K \to 3\pi$ finite-volume formalism (`arXiv:2312.04391v3`, `2101.10246v4`, `2003.10974v4`, `2211.10126v2`, `2401.14293v1`, `2601.04147v2`, `1107.6001v4`) with (b) genuinely new contributions:
- Extension of the leading-order moving-frame Lellouch–Lüscher $X$- and $\mathbb{L}$-matrix construction to neutral $K_L \to \pi^0\pi^0\pi^0, \pi^+\pi^-\pi^0$ (exact Condon–Shortley CG coefficients, $\mathbb{L}_{n1} + \mathbb{L}_{+-0,1} = 0$, and Dalitz-center ratios $2$ and $3$).
- Exact symbolic proofs of HRS $\leftrightarrow$ Devlin–Dickey $I=0,1,2$ sum rules, the slope direct-CP asymmetry identity $A_g = -\tan(\phi_a - \phi_b)\tan(\delta_a - \delta_b)$, and LO octet ChPT relations.
- 80-digit outward-rounded `python-flint` Arb/ACB certifications of Chew–Mandelstam, $\tau_I(\varepsilon)$, 2-loop threshold subtraction, moving-frame Lüscher zeta benchmarks, 29-row `arXiv:2401.14293v1` NLO table audit, and physical Dalitz phase-space moments.
- A zero-dependency ISO C++17 relativistic coupled-channel particle–dimer Faddeev & moving-frame Lellouch–Lüscher solver with LU-reused residual-verified root finding (`res = ||Av|| < 10^{-6}`), reproducing `arXiv:2312.04391v3` Figs. 12a/13/14 (and quantifying the hard-cutoff finite-volume UV-sum mismatch $I_{\mathrm{FV}} - I_{\mathrm{cont}}$).
- **18 verbatim-checked primary-source errata (`E1`–`E18`)** with an explicit published-impact classification distinguishing errors that alter a published figure/table/prose statement (`E9`, `E6`, `E18`, `E12`) from formula-only or typographical errors whose downstream published results are unaffected.

> **Honest scope:** No new QCD gauge configurations, lattice correlators, finite-volume weak matrix elements $\langle 3\pi, L \mid \mathcal{H}_W \mid K, L \rangle$, or first-principles predictions of physical $\mathrm{Re}/\mathrm{Im}\,A(K\to 3\pi)$ or direct CP asymmetries $A_g^{C,N}$ are produced here. `PC-013916` remains open (as restated in `arXiv:2601.04147v2` and `arXiv:2607.12508v1`).

## Revision 1 Summary

Revision 1 resolves all three reviewer points (`needs-changes`, comment `8108852693`):
1. **`Lambda = 12` vs `15` and `arXiv:2312.04391v3` Fig. 13:** Diagnosed both the spurious `L1 = 3.44, |L_c1| ~ 31` (`Lam=15, T->4T`) and the spurious `|L_c3| ~ 45–49` (`Lam=12/15, T->-2T`) as the same `find_L_root` bug (false Rayleigh-quotient zero crossings where `||A v|| ~ 0.011–0.017`, not `0`). Fixed with LU-reused inverse iteration and strict residual acceptance (`||A v|| < 10^{-6}`, `||A v - rq v|| < 10^{-5}`). **Withdrew** the earlier `48.8%` suppression and `5–17×` refinement claims. Quantified the remaining hard-cutoff UV-sum mismatch $I_{\mathrm{FV}} - I_{\mathrm{cont}}$ (`-0.81%` to `-1.17%` at `Lam = 15, L ~ 4.09–4.10`): shifting $\Lambda_{\mathrm{FV}}$ to `15.10` restores `I_FV ≈ I_cont(15)` and matches digitized `arXiv:2312.04391v3` Fig. 13 to `0.3%–1.8%` at both `(T+, T0)` and `(-2T+, -2T0)`.
2. **Scope & errata impact:** Separated reproductions from new content explicitly and added `published_impact` classifications for all 18 errata (`E1`–`E18`), including quantitative checks for `E9` (PDF extraction of `fig_spectrum_001_iso1.pdf`) and `E17` ($|{\Delta X_{n2}}/{X_{n2}}| = 4.18\times 10^{-6}$, $|{\Delta X_{c2}}/{X_{c2}}| = 3.64\times 10^{-5}$ at `(5, 5)`).
3. **Appendix C (`E9`) moving-frame confirmation:** Replaced the cutoff-mismatched `L = 12` point (`0.001302`, `-7.8%` relativistic LO + `-12%` cutoff mismatch from `H_{3;22}(15)` in a `Lambda=4` box) with a large-$L$ sequence (`L = 16, 20, 25, 30, 40, 60`, matching $20\pi a_2/(m L^3)$ to `0.12%` at $L=60$), a small-$a_2$ check (`a_2 = 0.00444`) matching the exact relativistic LO pole formula to `0.02%–0.19%`, and a fixed rest-frame `d=(0,0,0)` sequence (`L = 12, 20, 30`, matching $12\pi a_2/(m L^3)$ to `0.69%` at $L=30$, eliminating the `-4` sentinel).

## Contents

- [`proof.md`](proof.md) — Derivations, clear new-vs-reproduced breakdown, certified numerical tables, revision-1 root-cause diagnoses, neutral + charged $K \to 3\pi$ formalism, and errata `E1`–`E18` with published-impact table.
- [`src/isospin_dalitz_proof.py`](src/isospin_dalitz_proof.py) — Exact SymPy rational proofs (`data/isospin_dalitz_results.json`).
- [`src/arb_certify.py`](src/arb_certify.py) — 80-digit outward-rounded `python-flint` Arb/ACB certifications (`data/arb_certifications.json`).
- [`src/faddeev_ll_solver.cpp`](src/faddeev_ll_solver.cpp) — Zero-dependency ISO C++17 Faddeev & moving-frame LL solver (`data/faddeev_ll_results.json`).
- [`src/literature_audit.py`](src/literature_audit.py) & [`data/errata_ledger.json`](data/errata_ledger.json) — Deterministic validator of the 18 verbatim-checked primary-source errata and their published impacts (no copyrighted arXiv `.tex` sources redistributed).
- [`src/tamper_tests.py`](src/tamper_tests.py) — 18 adversarial tamper tests verifying rejection of corrupted proofs, certificates, solver outputs, spurious root residuals, `E9` ratios, errata, and manifest hashes.
- [`verify.sh`](verify.sh) — Single deterministic verification entrypoint reproducing [`check_output.txt`](check_output.txt) byte-for-byte.
- [`manifest.json`](manifest.json) — SHA-256 checksums of all tracked files (excluding itself).
- [`log.md`](log.md) — Chronological record of engineering steps, caught bugs, retractions, and revision-1 fixes.
- [`trace/events.jsonl`](trace/events.jsonl) — Sanitized provenance trace.

## Licenses

- Source code (`src/*`, `verify.sh`): Apache-2.0 ([`LICENSE`](LICENSE)).
- Prose, tables, and JSON data (`*.md`, `data/*.json`, `check_output.txt`, `trace/events.jsonl`): CC BY 4.0 ([`LICENSE-PROSE`](LICENSE-PROSE)).

## Author

Xiao Huang — Duke University — https://orcid.org/0000-0002-8680-7029 — `xiaohuang-6`
