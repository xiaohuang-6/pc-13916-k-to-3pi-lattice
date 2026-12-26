# PC-013916: Weak $K \to 3\pi$ decay amplitudes from lattice QCD

**Classification:** Partial result (direct-physics advance on the actual open core; no synthetic toy-script audit).

This repository advances the open physics problem **PC-013916** (*Weak $K \to 3\pi$ decay amplitudes from lattice QCD*, `high_energy`, `partially_resolved`) using open-access primary literature (`arXiv:2312.04391v3`, `2101.10246v4`, `2003.10974v4`, `2211.10126v2`, `2401.14293v1`, `2601.04147v2`, `1107.6001v4`), exact SymPy rational algebra, 80-digit outward-rounded `python-flint` Arb/ACB certification, a zero-dependency ISO C++17 relativistic coupled-channel particle-dimer Faddeev & moving-frame Lellouch–Lüscher solver, and an 18-item verbatim primary-source errata audit.

> **Honest scope:** No new QCD gauge configurations, lattice correlators, finite-volume weak matrix elements $\langle 3\pi, L | \mathcal{H}_W | K, L \rangle$, or first-principles predictions of physical $\mathrm{Re}/\mathrm{Im}\,A(K\to 3\pi)$ or direct CP asymmetries $A_g^{C,N}$ are produced here. `PC-013916` remains open (as restated in `arXiv:2601.04147v2` and `arXiv:2607.12508v1`).

## Contents

- [`proof.md`](proof.md) — Complete derivations, certified numerical tables, neutral + charged $K \to 3\pi$ formalism, CP-conserving/violating interference structure, and verified errata `E1`–`E18`.
- [`src/isospin_dalitz_proof.py`](src/isospin_dalitz_proof.py) — Exact SymPy rational proofs of neutral ($7\times 7$ $\mathcal{R}$) and charged ($6\times 6$ $\mathcal{R}_1$) $3\pi$ bases, $\mathbf{G}^{[I]}$ recoupling matrices ($I=0,1,2,3$), NREFT dimer matching, HRS $\leftrightarrow$ Devlin–Dickey mapping, $I=0$ antisymmetric cubic term, exact $A_g$ CP-phase formula, LO ChPT $K\to 3\pi$ and $3\pi\to 3\pi$ amplitudes, Appendix C $O(L^{-3})$ perturbative shifts, and `2101.10246` Eq. (2.67) $\to$ Lellouch–Lüscher (2000) reduction.
- [`src/arb_certify.py`](src/arb_certify.py) — 80-digit outward-rounded `python-flint` Arb/ACB certifications of Chew–Mandelstam $I(s)$, $\tau_I(\varepsilon)$, 2-loop threshold subtraction $\mathcal{S}_{J;II'}(\varepsilon)$, moving-frame kinematics and Ewald Lüscher zeta $Z_{00}^{\mathbf{d}}(1; q_0^2)$, `2401.14293` Table I–V audit (29 analytic NLO rows), LL(2000) equivalence, and physical Dalitz phase-space moments.
- [`src/faddeev_ll_solver.cpp`](src/faddeev_ll_solver.cpp) — Zero-dependency ISO C++17 solver for the coupled relativistic particle-dimer Faddeev equation (`J=1, I=0,2` and `J=3, I=2`), Sherman–Morrison renormalization of $H_{1;00}(\Lambda)$ and $H_{3;22}(\Lambda)$, moving-frame $\mathbf{d}=(0,0,1)$ quantization condition, normalized Bethe–Salpeter wave function, charged ($K^+$) and neutral ($K_L$) $2\times 2$ Lellouch–Lüscher matrices $\mathbb{L}$, cutoff and input sensitivity scans, and physical Dalitz-plot grids.
- [`src/literature_audit.py`](src/literature_audit.py) & [`data/errata_ledger.json`](data/errata_ledger.json) — Deterministic validator of the 18 verbatim-checked primary-source errata (no copyrighted arXiv `.tex` sources or tarballs are redistributed).
- [`src/tamper_tests.py`](src/tamper_tests.py) — 16 adversarial tamper tests verifying rejection of corrupted proofs, certificates, solver outputs, errata, and manifest hashes.
- [`verify.sh`](verify.sh) — Single deterministic verification entrypoint reproducing [`check_output.txt`](check_output.txt) byte-for-byte.
- [`manifest.json`](manifest.json) — SHA-256 checksums of all tracked files (excluding itself).
- [`log.md`](log.md) — Chronological record of all engineering steps and bugs caught before certification.
- [`trace/events.jsonl`](trace/events.jsonl) — Sanitized provenance trace.

## Licenses

- Source code (`src/*`, `verify.sh`): Apache-2.0 ([`LICENSE`](LICENSE)).
- Prose, tables, and JSON data (`*.md`, `data/*.json`, `check_output.txt`, `trace/events.jsonl`): CC BY 4.0 ([`LICENSE-PROSE`](LICENSE-PROSE)).

## Author

Xiao Huang — Duke University — https://orcid.org/0000-0002-8680-7029 — `xiaohuang-6`
