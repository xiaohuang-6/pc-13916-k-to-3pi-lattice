# PC-013916: Direct-Physics Infrastructure, Neutral $K_L$ Extension, Certified Benchmarks, and Primary-Source Errata

**Classification:** Partial result (**no weak matrix element $\langle 3\pi, L \mid \mathcal{H}_W \mid K, L \rangle$ or physical $K \to 3\pi$ decay amplitude is computed**).
**Status of PC-013916:** Open (`partially_resolved`), as restated in Sharpe (*PoS LATTICE2025* 021, `arXiv:2601.04147v2`) and Yan (PhD thesis, `arXiv:2607.12508v1`).

> **Honest scope and attribution.** No new QCD gauge configurations, lattice correlators, finite-volume weak matrix elements $\langle 3\pi, L \mid \mathcal{H}_W \mid K, L \rangle$, or first-principles Standard Model predictions of physical $\mathrm{Re}/\mathrm{Im}\,A(K \to 3\pi)$ or direct CP asymmetries $A_g^{C,N}$ are produced in this work. The charged-kaon Lellouch–Lüscher setup, moving-frame box sizes ($L_1 \simeq 3.55$, $L_3 \simeq 4.09\,M_\pi^{-1}$), cutoff choices, and input-variation protocols ($T^\chi \to \{+4, -2\}T^\chi$, $a_I \to \{0.7, 1.3\}a_I$) are taken directly from Pang, Bubna, Müller, Rusetsky & Wu (`arXiv:2312.04391v3`).

---

## 0. What Is Reproduced vs. What Is New

### Reproductions and Independent Cross-Checks of Known Results
- Orthogonal neutral $7\times 7$ $\mathcal{R}$ and charged $6\times 6$ $\mathcal{R}_1$ isospin bases in Condon–Shortley phase (`2003.10974v4` Table 1); recoupling coefficients $c_{J;II'}$ and $\mathbf{G}^{[I]}$ spectra.
- NREFT particle–dimer Lagrangian matching (`C1`–`C5`, `D1`–`D2`, `G1`–`G2`, `Eq. 3.17`) and `2101.10246v4` quadratic $S_3$ doublet (`Eqs. 3.29, 3.38, 3.39`), plus algebraic and 80-digit Arb reduction of `2101.10246v4` Eq. (2.67) to Lellouch–Lüscher (2000) Eq. (4.5).
- Charged-kaon $K^+$ moving-frame Lellouch–Lüscher setup, box sizes, cutoff check, and $T^\chi$/$a_I$ sensitivity scans from `arXiv:2312.04391v3` (Figs. 12a, 13, 14).
- Chew–Mandelstam $I(s)$, $\tau_I(\varepsilon)$, `2312.04391v3` Eq. (3.7) 2-loop subtraction, moving-frame Lüscher zeta, and 29/29 exact rational + BH rows of `arXiv:2401.14293v1`.
- LO octet ChPT $K \to 3\pi$ amplitudes (recovering Weinberg–Cronin $\beta_1/\alpha_1 = -3m_\pi^2/(m_K^2-m_\pi^2)$) and `2401.14293v1` $T_0^\chi = -9/8$, $T_+^\chi = 18$.

### Genuinely New Content in This Work
1. **Neutral $K_L \to \pi^0\pi^0\pi^0, \pi^+\pi^-\pi^0$ Lellouch–Lüscher extension:** Explicit Condon–Shortley CG derivation and numerical implementation of $X_{000,0}, X_{000,2}, X_{+-0,0}, X_{+-0,2}$ and $\mathbb{L}_{000,1}, \mathbb{L}_{000,3}, \mathbb{L}_{+-0,1}, \mathbb{L}_{+-0,3}$ in `src/faddeev_ll_solver.cpp`, verifying $\mathbb{L}_{n1} + \mathbb{L}_{+-0,1} = 0$ to `< 1e-10` across all 15 runs, exact Dalitz-center ratios $|X_{c0}/X_{n0}| = 2$, $|X_{000,0}/X_{+-0,0}| = 3$, the exact neutral $J=3$ ($I=3$) Dalitz-center combination $(X_{000,2} + 3 X_{+-0,2})/[\tau_2(s_0)(1+\Phi_{3;22}(p_{s_0}))] = 15/\sqrt{10}$ (relative error `1.91e-16`), and $|\mathbb{L}_{000,3}/\mathbb{L}_{+-0,3}| \approx 2$ (`2.0154` at `(5,5)` and `s_0` for $\Lambda = 15$ baseline; revision 2 corrected the charged-pion spectator $J=3$ CG coefficient in `Xpm0_2` from $1/\sqrt{5}$ to $1/\sqrt{10}$).
2. **Closed-form algebraic checks:** Exact HRS $\leftrightarrow$ Devlin–Dickey $I=2$ linear/quadratic sum rules ($-\sqrt{6}$, $\sqrt{6}/2$), $I=0$ cubic invariant $-\frac{1}{2916}x(9y^2-x^2)$, and exact slope direct-CP asymmetry identity $A_g = -\tan(\phi_a - \phi_b)\tan(\delta_a - \delta_b)$.
3. **80-digit outward-rounded Arb/ACB reference certificates & zero-dependency ISO C++17 solver:** Certified numerical reference tables (`data/arb_certifications.json`), reproducible standalone C++17 solver with LU-reused residual-verified root finding (`res = ||Av|| < 10^{-6}`), exact relativistic LO pole-matrix formula for $J=3, \mathbf{d}=(0,0,1)$, and quantitative diagnosis of hard-cutoff finite-volume UV-sum mismatch ($I_{\mathrm{FV}} - I_{\mathrm{cont}}$).
4. **18 verbatim-checked primary-source errata (`E1`–`E18`) with published-impact classification:** See Section 5 for the explicit list of which errata change a published figure, table cell, or prose statement (`E9`, `E6`, `E18`, `E12`) versus formula-only/typographical errors whose downstream published results are unaffected.

---

## 1. Isospin Basis, Recoupling, and NREFT Particle–Dimer Matching (`src/isospin_dalitz_proof.py`)

All identities in this section are proved symbolically in exact rational arithmetic via SymPy (`data/isospin_dalitz_results.json`).

### 1.1 Neutral ($7\times 7$ $\mathcal{R}$) and Charged ($6\times 6$ $\mathcal{R}_1$) $3\pi$ Bases
Using the pure Condon–Shortley phase convention $|\pi^+\rangle = +|1,+1\rangle$, $|\pi^0\rangle = |1,0\rangle$, $|\pi^-\rangle = |1,-1\rangle$, both the neutral $7\times 7$ rotation $\mathcal{R}$ and the charge-$+1$ $6\times 6$ rotation $\mathcal{R}_1$ of `arXiv:2003.10974v4` / `arXiv:2101.10246v4` are verified orthogonal ($\mathcal{R}^\mathsf{T}\mathcal{R} = I_7$, $\mathcal{R}_1^\mathsf{T}\mathcal{R}_1 = I_6$) with column-sign vector $[+1,+1,+1,+1,+1,+1,+1]$ and $[+1,+1,+1,+1,+1,+1]$ respectively, matching `2003.10974v4` Table 1 verbatim.

Explicit $S_3$ transposition matrices in the neutral $\chi$ basis are verified:
- $P_{12} = \mathrm{diag}(+1, +1, -1, +1, +1, -1, -1)$,
- $P_{23} = \mathrm{diag}\!\left(+1,\; \begin{pmatrix}-\tfrac12 & \tfrac{\sqrt3}{2}\\ \tfrac{\sqrt3}{2} & \tfrac12\end{pmatrix},\; +1,\; \begin{pmatrix}-\tfrac12 & \tfrac{\sqrt3}{2}\\ \tfrac{\sqrt3}{2} & \tfrac12\end{pmatrix},\; -1\right)$.

### 1.2 Double Error in `arXiv:2312.04391v3` Eq. (4.10) (`E7`, Major — formula only)
In Eq. (4.10) (L1592–1595), `2312.04391v3` writes $|1,1\rangle^{(3)} = \frac{2}{\sqrt{15}}(\dots - 3|00+\rangle + 2|0+0\rangle + \dots)$. Exact rational evaluation proves two simultaneous errors:
1. **Normalization error:** The published prefactor $\frac{2}{\sqrt{15}}$ gives $\| |1,1\rangle^{(3)} \|^2 = 16$ instead of $1$ (L1617 later uses the true prefactor $\frac{1}{2\sqrt{15}}$).
2. **State-swap error:** Even after correcting the prefactor alone, $|1,1\rangle^{(3)}$ fails orthogonality:
   $$\langle 1,1^{(1)} \mid 1,1^{(3)}\rangle = -\frac{\sqrt{15}}{12}, \qquad \langle 2,1^{(1)} \mid 1,1^{(3)}\rangle = -\frac{\sqrt{15}}{12}, \qquad \langle 2,1^{(2)} \mid 1,1^{(3)}\rangle = +\frac{\sqrt{5}}{4}.$$
Swapping $|00+\rangle \leftrightarrow |0+0\rangle$ yields the exact orthonormal state:
$$|1,1\rangle^{(3)} = \frac{1}{2\sqrt{15}}\bigl(6|++-\rangle + |+-+\rangle + |-++\rangle + 2|00+\rangle - 3|+00\rangle - 3|0+0\rangle\bigr),$$
matching $|(\pi\pi)_2\pi; 1,1\rangle$ identically across all 6 components. L1617 and downstream $G_2 = -2 G_1$ use the true state and are unaffected.

### 1.3 Recoupling Matrices $\mathbf{G}^{[I]}$ and NREFT Lagrangian Matching
The one-pion exchange recoupling coefficients $c_{J;II'}$ match `arXiv:2003.10974v4` Table 1 and `arXiv:2312.04391v3` Eq. (3.5) identically:
$$c_{1;00} = \tfrac13, \quad c_{1;02} = c_{1;20} = \tfrac{\sqrt5}{3}, \quad c_{1;22} = \tfrac16, \quad c_{2;22} = -\tfrac12, \quad c_{3;22} = 1,$$
with $\mathbf{G}^{[I]}$ eigenvalue multiplicities: $I=0$: $\{-1\times 1\}$; $I=1$: $\{-1\times 1, +1\times 2\}$; $I=2$: $\{-1\times 1, +1\times 1\}$; $I=3$: $\{+1\times 1\}$.

Exact matching verifies `C1`–`C5`, `D1`–`D2`, $\mathcal{O}_{JI}$ limits, `Eq. 3.17`, `G1`–`G2` (confirming `L470–473` swaps $G_1$ and $G_2$, `E1`), and cancellation of $T_{2,0}\pi_+$ and $T_{2,1}\pi_0$ for $g^{(1,2)}=3g^{(3,2)}$, $g^{(2,2)}=\sqrt{5}g^{(3,2)}$.

### 1.4 Omitted $J=2$ Channel in `2312.04391v3` Eq. (3.28) (`E17`, Moderate — numerically negligible)
Equation (3.28) (`L935–952`) omits the $J=2$ contribution $g^{(2,2)}\tau_2(p_\alpha)(1+\Phi_{2;22}(p_\alpha))$ from $X_{c2}$ and $X_{n2}$, leaving a tree-level mismatch $\Delta X_{c2}^{\text{tree}} = -\Delta X_{n2}^{\text{tree}} = \frac{\sqrt{15}}{6}(2\tau_2(p_3)-\tau_2(p_1)-\tau_2(p_2))$ that vanishes identically at the Dalitz center ($p_1=p_2=p_3$). Direct evaluation of the full $J=2$ Faddeev channel (`PhiSolver(2, ...)`, repulsive $c_{2;22}=-1/2$, no three-body force required) at the off-center benchmark $m_{12}^2 = m_{23}^2 = 5 M_\pi^2$ ($\Lambda = 15$) yields
$$\Delta X_{n2} = -\Delta X_{c2} = +0.00022554 - 0.00000850\,i,$$
which is only **`4.18e-6`** relative to $|X_{n2}|$ and **`3.64e-5`** relative to $|X_{c2}|$. Thus `E17` is an exact analytical matching omission with negligible numerical impact on the published plots or conclusions.

### 1.5 Factor-of-3 Error in `2312.04391v3` Appendix C (`E9`, Major — changes Fig. 10(b) dotted curves)
From a second-quantized Fock calculation of the $\mathcal{O}(L^{-3})$ perturbative energy shifts with zero-range pseudopotential, we prove $\mathcal{V}_{\text{exact}} = 3\mathcal{V}_{\text{pub}}$ for all $\mathbf{d}\neq \mathbf{0}$ states (while $\mathbf{d}=\mathbf{0}$ Eqs. C.14–C.15 are exact):
- $\mathbf{d}=\mathbf{0}$: $\Delta E^{J=3}_{\mathbf{0}} = \frac{12\pi a_2}{m L^3}$, $\Delta E^{J=1}_{\mathbf{0}} = \frac{4\pi}{3 m L^3}(5a_0 + 4a_2)$ (matches published).
- $\mathbf{d}\neq\mathbf{0}$:
  $$\Delta E^{J=3}_{\mathbf{d}\neq\mathbf{0}} = \frac{20\pi a_2}{m L^3}\;\text{(pub: }\frac{20\pi a_2}{3 m L^3}\text{)}, \qquad \Delta E^{J=2}_{\mathbf{d}\neq\mathbf{0}} = \frac{8\pi a_2}{m L^3},$$
  $$\Delta E^{J=1}_{\mathbf{d}\neq\mathbf{0}} = \frac{2\pi}{3 m L^3}\!\left(11 a_0 + 10 a_2 \pm \sqrt{41 a_0^2 + 20 a_0 a_2 + 20 a_2^2}\right)\;\text{(pub prefactor: }\frac{2\pi}{9 m L^3}\text{)}.$$

**Direct check against published Fig. 10(b) (`fig_spectrum_001_iso1.pdf`):** Extracting the vector coordinates of the two blue dotted $\mathcal{O}(L^{-3})$ curves from the arXiv PDF shows they literally plot $(E_0/P_{\text{free}})\cdot \frac{2\pi}{9 m L^3}(\dots)$ (e.g., at $L=7$: $\Delta\sqrt{P^2} = -0.0071, -0.0014$ vs published $-0.0068, -0.0013$ times $E_0/P_{\text{free}} = 1.04$, against exact $-0.0203, -0.0038$). Hence `E9` directly changes a published figure curve as well as Eqs. (C.9), (C.10), and (C.13), though not the non-perturbative solid quantization-condition curves or $\mathbb{L}$ factors.

**Revision-1 moving-frame numerical confirmation (resolving the earlier 19% $L=12$ discrepancy):** Our initial submission cited $L=12, \Lambda=4.0, a_2=0.0444$ giving $\Delta P_\parallel = 0.001302$ (`0.806` of $20\pi a_2/L^3$) and wrongly attributed the `19%` deficit to $\mathcal{O}(a_2^2/L^4)$. In reality, that deficit is the sum of (a) a **`-7.8%` relativistic LO kinematic shift** ($\Delta P_{\parallel,\text{rel}}/(20\pi a_2/L^3) = 0.9220$ at $L=12$, where $p = 2\pi/12 = 0.524\,M_\pi$, $w_p = 1.129$), and (b) a **`-12%` finite-cutoff mismatch** from placing $H_{3;22}(\Lambda=15)$ in a $\Lambda=4.0$ box (varying $\Lambda_{\text{cut}} \in \{1.0, 2.0, 3.5, 4.0\}$ at $L=12$ shifts $\Delta P_\parallel / \Delta E_{\text{NR,ex}}$ across `{1.021, 0.983, 1.215, 0.806}`!).

Running a **large-$L$ sequence** and an **exact relativistic LO 2-shell pole-matrix check** (`rel_LO_J3_d001` in `src/faddeev_ll_solver.cpp`, shells $\mathbf{n}=(0,0,1)$ and $(0,0,0)$ with exact relativistic kinematics and Chew–Mandelstam $J(s_1)$) settles `E9` unambiguously (all roots verified to `res < 1e-7`, zero `-4` sentinel):

| Sequence | $L$ | $\Delta P_{\parallel,\text{num}}$ | $\Delta E_{\text{NR,ex}}$ | $\Delta P_{\parallel,\text{rel,LO}}$ | $\Delta P_{\text{num}}/\Delta E_{\text{NR,ex}}$ | $\Delta P_{\text{num}}/\Delta P_{\text{rel,LO}}$ |
|---|---|---|---|---|---|---|
| `d=(0,0,1), a2=0.0444` | `16` | `0.00067089` | `0.00068109` | — | **`0.9850`** | — |
| `d=(0,0,1), a2=0.0444` | `20` | `0.00034405` | `0.00034872` | — | **`0.9866`** | — |
| `d=(0,0,1), a2=0.0444` | `25` | `0.00017691` | `0.00017854` | — | **`0.9909`** | — |
| `d=(0,0,1), a2=0.0444` | `30` | `0.00010262` | `0.00010332` | — | **`0.9932`** | — |
| `d=(0,0,1), a2=0.0444` | `40` | `0.00004347` | `0.00004359` | — | **`0.9972`** | — |
| `d=(0,0,1), a2=0.0444` | `60` | `0.00001290` | `0.00001292` | — | **`0.9988`** | — |
| `d=(0,0,1), a2=0.00444` | `12` | `0.00014894` | `0.00016144` | `0.00014866` | `0.9225` | **`1.0019`** |
| `d=(0,0,1), a2=0.00444` | `20` | `0.00003379` | `0.00003487` | `0.00003376` | `0.9689` | **`1.0006`** |
| `d=(0,0,1), a2=0.00444` | `30` | `0.00001018` | `0.00001033` | `0.00001018` | `0.9857` | **`1.0003`** |
| `d=(0,0,1), a2=0.00444` | `40` | `0.00000432` | `0.00000436` | `0.00000432` | `0.9919` | **`1.0002`** |
| `d=(0,0,0), a2=0.0444` | `12` | `0.00108099` | `0.00096866` | — | `1.1160` | — |
| `d=(0,0,0), a2=0.0444` | `20` | `0.00021214` | `0.00020923` | — | **`1.0139`** | — |
| `d=(0,0,0), a2=0.0444` | `30` | `0.00006242` | `0.00006199` | — | **`1.0069`** | — |

The moving-frame quantization condition matches $20\pi a_2/(m L^3)$ to **`0.12%`** at $L=60$ (versus `2.996×` the published $20\pi a_2/(3 m L^3)$) and matches the exact relativistic LO pole formula to **`0.02%–0.19%`** across $L=12$–$40$ at $a_2=0.00444$.

---

## 2. All-Channel $K \to 3\pi$ Mapping, Dalitz Coordinates, CP Structure, and LO ChPT

### 2.1 Exact HRS $\leftrightarrow$ Devlin–Dickey Mapping & $I=0, 1, 2$ Sum Rules
With standard Dalitz variables $s_0 = (m_K^2 + 3 m_\pi^2)/3$, $x = (s_2 - s_1)/m_\pi^2$, $y = (s_3 - s_0)/m_\pi^2$:
- The quadratic $S_3$ doublet of `arXiv:2101.10246v4` Eqs. (3.29), (3.38), (3.39), $((P\cdot\xi_2)^2-(P\cdot\xi_1)^2, +2(P\cdot\xi_1)(P\cdot\xi_2))$, is **confirmed exact** under cyclic $C_3$, transposition $(23)$, and Eq. (3.35) redundancy (all three residuals `0`).
- The $I=0$ cubic antisymmetric invariant (`2101.10246v4` Eq. D.1) evaluates identically to $\Delta_3^2(\Delta_1-\Delta_2) + \text{cyc} = -\frac{1}{2916}x(9y^2-x^2)$.
- Exact $I=1$ ($\Delta I=1/2$) relations across the Dalitz plot: $A^L_{000}(0,0)/A_{00+}(0,0) = 3\sqrt{2}$, $A_{++-}(0,0)/A_{00+}(0,0) = -2$, $g_{++-}/g_{00+} = -1/2$, $g^L_{+-0}/g_{00+} = 1$, and $A^L_{000} + \sqrt{2}(A_{++-} - A_{00+}) = 0$.
- Exact $I=2$ ($\Delta I=3/2$) sum rules linking charged $K^+$ and neutral $K_S \to \pi^+\pi^-\pi^0$:
  $$\frac{A_{00+}^{[2]}[y] - A_{++-}^{[2]}[y]}{A^S_{+-0}[x]} = -\sqrt{6}, \qquad \frac{\bigl(A_{00+}^{[2]} - A_{++-}^{[2]}\bigr)[y^2 - x^2/3]}{A^S_{+-0}[xy]} = \frac{\sqrt{6}}{2}.$$

### 2.2 Exact CP-Conserving / CP-Violating Interference & LO ChPT Benchmarks
- For $A(x,y) = a(1 + (b/a)y)$ with $a = r_a e^{i(\delta_a \pm \phi_a)}$, $b = r_b e^{i(\delta_b \pm \phi_b)}$, the linear-slope direct CP asymmetry obeys
  $$A_g \equiv \frac{g^+ - g^-}{g^+ + g^-} = -\tan(\phi_a - \phi_b)\tan(\delta_a - \delta_b),$$
  vanishing identically when $\phi_a = \phi_b$ or $\delta_a = \delta_b$.
- For neutral $K_L/K_S \to \pi^+\pi^-\pi^0$, CP-odd $A_L(x,y)$ is $x$-even while CP-even $A_S(x,y)$ is $x$-odd; thus $\mathrm{Re}(A_L^* A_S)$ integrates to zero over the full symmetric Dalitz plot and is isolated by the $x > 0$ minus $x < 0$ forward–backward asymmetry.
- From explicit $SU(3)$ Gell-Mann matrix traces of $\mathcal{L}_8 = g_8 \mathrm{Tr}(\lambda_6 L_\mu L^\mu)$ plus $\pi^0/\eta_8$ pole exchange, we verify the exact LO octet amplitudes, $A_{000}^{\text{LO}} = 3 A_{+-0}^{\text{LO}}(s_0)$, $A_{++-}^{\text{LO}}(s_0) = 2 A_{00+}^{\text{LO}}(s_0)$, and $\beta_1/\alpha_1 = -3 m_\pi^2/(m_K^2 - m_\pi^2)$.
- From `arXiv:2401.14293v1` Table `tab:LO-results`: $T_0^{\text{cont}} = 27$, $T_0^{\text{ex,reg}} = -225/8$, yielding $T_0^\chi = -9/8$ and $T_+^\chi = 18$ (units of $M_\pi^2/F_\pi^4$).
- `arXiv:2101.10246v4` Eq. (2.67) reduces algebraically (and to `0e-79` in 80-digit Arb) to Lellouch–Lüscher (2000) Eq. (4.5): $8\pi (M_K/q)^3 L^6 \bigl[q(\phi'(q) + \delta'(q))\bigr]$.

### 2.3 Major Erratum in `arXiv:2401.14293v1` LO 6-Pion Non-OPE Amplitude (`E11`, Major — formula only)
Line 1532 of `2401.14293v1` prints $\mathcal{M}_3[\pi^0\pi^0\pi^0 \to \pi^+\pi^0\pi^-] = 5 M_\pi^2 - 3 s'_{13} - t_{12} - t_{22} - t_{32} = (M_\pi^2 - 4 s'_{13}) + (P^2 - M_\pi^2)$, differing from exact LO Weinberg ChPT by $+(P^2 - M_\pi^2)$:

| Quantity | Printed L1532 | Exact $M_\pi^2 - 4 s'_{13}$ | `2401.14293v1` `tab:LO-results` |
|---|---|---|---|
| $I=3$: $\mathcal{K}_{\text{iso}} + \mathcal{K}_{\text{iso},1}\Delta$ | $+\frac{6}{5} - \frac{72}{5}\Delta$ | $-18 - 36\Delta$ | $-18 - 36\Delta$ |
| $I=1$: $\mathcal{K}_{SS} + \mathcal{K}_{SS,1}\Delta$ | $+\frac{189}{5} + \frac{12}{5}\Delta$ | $+57 + 24\Delta$ | $+57 + 24\Delta$ |

The paper's own `tab:LO-results` and downstream NLO tables use exact $M_\pi^2 - 4s'_{13}$ and are unaffected.

---

## 3. 80-Digit Outward-Rounded Arb/ACB Certifications (`src/arb_certify.py`)

All values below are certified in `python-flint 0.9.0` at `ctx.dps = 80` (`data/arb_certifications.json`).

### 3.1 Chew–Mandelstam $I(s)$, $\tau_I(\varepsilon)$, and 2-Loop Subtraction $\mathcal{S}_{J;II'}(\varepsilon)$
- $I(5 M_\pi^2) = -0.002725596459294873099087126 + 0.008897031792714713230959533\,i$; below-threshold `acb` agreement: `0e-75`.
- $\tau_{a_0}(\varepsilon = 10^{-8})$ relative error vs $-\frac{2 a_0 \varepsilon}{\pi}$: `3.152046925e-14` vs `2.801033857e-9` for $+\frac{2 a_0 \varepsilon}{\pi}$.
- `2312.04391v3` Eq. (3.7) 2-loop threshold subtraction matches all 4 terms identically (exchange sunset integral $\pi^2/6$, exact log coefficient `-2/3`).

### 3.2 Moving-Frame Kinematics, Region-2 Branch Cut (`E5`), and Ewald Lüscher Zeta Benchmarks
At $M_K/M_\pi = 3.54$: $p_0 = 0.7828793010419933180723069$, $p_t = 0.9013579241568749265830943$.
- Rest-frame Lüscher Madelung constant: $c_0 = \sqrt{4\pi}\,Z_{00}^{\mathbf{0}}(1;0) = -8.91363291758515127268712013601$.
- Certified 7-case moving-frame $Z_{00}^{\mathbf{d}}(1; q^2)$ benchmark (`max_arb_lam_err = 1.704e-24`, `max_cpp_vs_arb_err = 9.33e-8`):

| $\mathbf{d}$ | $\gamma$ | $q^2$ | Certified Arb $Z_{00}^{\mathbf{d}}(1; q^2)$ | Arb $\Delta_\lambda$ | C++17 Ewald |
|---|---|---|---|---|---|
| $(0,0,0)$ | $1.00$ | $+0.05$ | $-7.91701907151437340759036445814$ | `0e-32` | $-7.91701907152$ |
| $(0,0,0)$ | $1.00$ | $+0.35$ | $-1.27259576557151077988085113214$ | `0e-32` | $-1.27259576558$ |
| $(0,0,0)$ | $1.00$ | $-0.15$ | $-1.28589236239131956512788205624$ | `0e-32` | $-1.2858923624$ |
| $(0,0,1)$ | $1.25$ | $+0.20$ | $-16.4363610043752839565177554690$ | `1.704e-24` | $-16.4363610976$ |
| $(0,0,1)$ | $1.25$ | $-0.10$ | $-1.84003775601584381908684485842$ | `1.418e-24` | $-1.84003783546$ |
| $(0,1,1)$ | $1.35$ | $+0.15$ | $+2.51555381781020757738734954653$ | `1.471e-26` | $+2.51555377409$ |
| $(1,1,1)$ | $1.45$ | $+0.25$ | $+4.40440788093655140742855968663$ | `4.104e-27` | $+4.40440783564$ |

### 3.3 `arXiv:2401.14293v1` 29-Row Table Audit (`E18`, Moderate — single table cell)
- Exact rational algebra (`OPE + sOPE + nonOPE + BH == NLO`): `29/29` pass; 80-digit `tab:BH` checks: `29/29` pass.
- Single numeric cell sign error (`E18`, `L2283`): $\mathcal{K}_{T,3}$ prints `non-OPE = -0.064` instead of `+0.063`/`+0.064` (`+(501/50)\kappa = +0.063452` from `tab:non-OPE` L1882). The printed `NLO = -0.147(6)` and `Total = -1.72(7)` cells already used the positive sign and are unaffected.

### 3.4 Certified Physical Dalitz Phase-Space Moments
In isospin-symmetric $K^+ \to 3\pi$ kinematics ($m_K = 493.677\text{ MeV}$, $m_\pi = 139.57039\text{ MeV}$): $y_{\min} = -1.17040228371255$, $y_{\max} = +1.26656768953144$, $\int dx\,dy = 8.05367475686015$, $\langle y\rangle = 0$, $\langle y^2\rangle = 0.371172790135$, $\langle x^2\rangle = 1.11351837040$, $\langle x^2\rangle/(3\langle y^2\rangle) = 1.00000000000$.

---

## 4. Relativistic Coupled-Channel Faddeev & Moving-Frame Lellouch–Lüscher Solver (`src/faddeev_ll_solver.cpp`)

Zero-dependency ISO C++17 solver (`g++ 14.3.0 -O2 -std=c++17 -Wall -Wextra`, zero warnings) implementing `arXiv:2312.04391v3`'s charged $K^+$ setup and our neutral $K_L \to \pi^0\pi^0\pi^0, \pi^+\pi^-\pi^0$ extension ($M_K/M_\pi = 3.54$, $a_0 = -0.220$, $a_2 = +0.0444$, $T_+^\chi = 94.5196$, $T_0^\chi = -5.9075$, $\mathbf{d}=(0,0,1)$).

### 4.1 Revision-1 Root-Finding Fix & Withdrawal of Earlier Refinement Claims
In our original submission, `find_L_root` evaluated the Rayleigh quotient `rq = v^T A v` of `null_vector_real(A)` with an overly loose residual threshold (`||A v|| < 0.25`). Whenever two opposite-sign eigenvalues had equal magnitude (near a pole or shell boundary), `v` became a superposition of both eigenvectors and `rq` crossed zero while **`||A v||` remained `0.011–0.017`**:
1. At $\Lambda = 15, T^\chi \to 4 T^\chi$, `find_L_root` stopped at a fake crossing `L1 = 3.44` (`||A v|| = 0.011`), yielding garbage `|L_c1| ~ 31`. The **true** root is `L1 = 3.58728` (`||A v|| = 2.12e-11`), giving $\mathbb{L}_{c1} = -145.66 - 20.77\,i$.
2. At $\Lambda = 12, T^\chi \to -2 T^\chi$ (`L3 = 4.0845`) and $\Lambda = 15, T^\chi \to -2 T^\chi$ (`L3 = 4.0873`, `||A v|| = 0.0165`), `find_L_root` stopped at a pole jump before the true root (`L3 = 4.10229` at $\Lambda=12$, `4.10108` at $\Lambda=15$), corrupting $A_{32}$ by a factor of `~2` and producing fake `|L_c3| = 45.1` and `48.7`.

**Fix:** Replaced `null_vector_real` with LU-reused inverse iteration (`LUReal`, `6×` faster) and required **both** `||A v|| < 1e-6` **and** `||A v - rq v|| < 1e-5` on every returned root (exporting `res1, res3, eig_res1, eig_res3` for every run in `data/faddeev_ll_results.json`), plus canonical eigenvector sign alignment ($\mathrm{Re}\,\mathbb{L}_{c1} < 0$, $\mathrm{Re}\,\mathbb{L}_{c3} > 0$).

**Explicit withdrawal:** We **withdraw** both our earlier `48.8%` suppression claim on $T^\chi \to -2 T^\chi$ and our earlier `5–17×` sensitivity refinement relative to `arXiv:2312.04391v3`.

### 4.2 Direct Validation Against `arXiv:2312.04391v3` Figs. 12a, 13, 14 & Hard-Cutoff $I_{\mathrm{FV}}$ Diagnosis
All 15 runs below achieve root residuals `res1 <= 8.92e-11`, `res3 <= 2.23e-10`, and eigenvector residuals `eig_res1, eig_res3 <= 4.48e-16`. Reference points are extracted directly from the PDF vector markers of `arXiv:2312.04391v3` Figs. 12a, 13, 14 (which satisfy $\mathbb{L}_{c1}/\mathbb{L}_{n1} = -2.0000$ identically, matching the exact Dalitz center $s_0 = 5.1772\,M_\pi^2$):

| Run ($\mathbf{d}=(0,0,1)$) | $L_1$ | $L_3$ | $\Delta I_{\mathrm{FV},3}$ | $\mathbb{L}_{c1}$ at $(5,5)$ | $\mathbb{L}_{c3}$ at $(5,5)$ | $\mathbb{L}_{n1}$ at $(5,5)$ | $\mathbb{L}_{n3}$ at $(5,5)$ |
|---|---|---|---|---|---|---|---|
| `Lam12_baseline` | `3.57217` | `4.08947` | `-0.52%` | `-149.95-21.59i` | `+88.06-5.48i` | `+76.13+9.80i` | `+175.64-11.02i` |
| `Lam12_Tchi_m2_m2` | `3.55782` | `4.10229` | `-0.35%` | `-147.08-21.38i` | `+95.10-6.06i` | `+74.68+9.72i` | `+189.11-12.27i` |
| `Lam12_Tchi_p4_p4` | `3.58623` | `4.07567` | `-0.16%` | `-150.86-21.51i` | `+86.63-5.26i` | `+76.59+9.76i` | `+173.30-10.51i` |
| `Lam15_baseline` `(1,1)` | `3.57228` | `4.08931` | `-0.81%` | `-148.44-21.38i` | `+83.56-5.37i` | `+75.37+9.71i` | `+168.73-10.51i` |
| `Lam15_Tchi_m2_m2` | `3.55795` | `4.10108` | `-1.17%` | `-149.33-21.71i` | `+111.14-7.22i` | `+75.82+9.87i` | `+222.71-14.39i` |
| `Lam15_Tchi_p4_p4` | `3.58728` | `4.07455` | `-0.31%` | `-145.66-20.77i` | `+79.46-4.93i` | `+73.95+9.42i` | `+160.25-9.68i` |
| `Lam15_Tchi_p4_m2` | `3.58324` | `4.07455` | `-0.31%` | `-145.66-20.82i` | `+79.49-4.93i` | `+73.95+9.45i` | `+160.23-9.68i` |
| `Lam15_Tchi_m2_p4` | `3.56177` | `4.10108` | `-1.17%` | `-148.55-21.54i` | `+111.40-7.19i` | `+75.42+9.79i` | `+222.58-14.41i` |
| `Lam15_aI_1p3_1p3` | `3.46284` | `4.13440` | `-0.75%` | `-141.21-26.06i` | `+86.36-7.21i` | `+72.07+11.92i` | `+174.09-14.17i` |
| `Lam15_aI_0p7_1p3` | `3.73957` | `4.13440` | `-0.75%` | `-151.48-12.86i` | `+81.16-7.60i` | `+76.61+5.52i` | `+176.72-14.01i` |
| `Lam15_aI_0p7_0p7` | `3.68253` | `4.04378` | `-0.20%` | `-155.73-15.90i` | `+86.77-3.85i` | `+78.67+7.17i` | `+174.77-7.59i` |
| `Lam15_aI_1p3_0p7` | `3.37889` | `4.04378` | `-0.20%` | `-134.17-27.28i` | `+86.58-3.94i` | `+68.40+12.71i` | `+174.87-7.54i` |

**Diagnosis of the remaining `10%–20%` hard-cutoff discrepancy on `L_c3, L_n3` at $\Lambda=15$:** With a sharp step cutoff $k_\perp \le \Lambda$ at $L \simeq 4.09$ ($\Delta k = 2\pi/L = 1.54\,M_\pi$), the discrete finite-volume UV integral $I_{\mathrm{FV}} = L^{-3}\sum_{k_\perp \le \Lambda} (2 w_k)^{-1}$ undershoots the continuum integral $I_{\mathrm{cont}}(15)$ by `-0.81%` at `(1,1)` and `-1.17%` at `(-2,-2)`. Because $H_{3;22}$ sits close to the $T_+^\chi \to \pm\infty$ pole, this small UV-sum mismatch shifts $\mathbb{L}_{c3}$ down by `-10.7%` at `(1,1)` and up by `+20.4%` at `(-2,-2)`. Shifting only $\Lambda_{\mathrm{FV}}: 15.00 \to 15.10$ restores $I_{\mathrm{FV}} \approx I_{\mathrm{cont}}(15)$ (`+0.16%` and `+0.04%`) and snaps **all four** entries at $(s_0, s_0)$ onto digitized `arXiv:2312.04391v3` Fig. 13 to **`0.3%–1.8%`**:

| Case at $(s_0, s_0)$ | Source | $\mathbb{L}_{c1}$ | $\mathbb{L}_{c3}$ | $\mathbb{L}_{n1}$ | $\mathbb{L}_{n3}$ |
|---|---|---|---|---|---|
| `(1, 1)` | `Lam_fv=15.10` (`+0.16%`) | `-152.64-21.37i` | `+92.83-5.61i` | `+76.32+10.68i` | `+182.67-11.65i` |
| `(1, 1)` | `2312.04391v3` Fig. 13 | `-151.96-21.63i` | `+93.60-5.58i` | `+75.98+10.81i` | `+185.14-11.44i` |
| `(-2,-2)` | `Lam_fv=15.10` (`+0.04%`) | `-145.93-20.63i` | `+90.77-5.78i` | `+72.96+10.31i` | `+180.00-11.78i` |
| `(-2,-2)` | `2312.04391v3` Fig. 13 | `-146.38-21.03i` | `+92.33-5.74i` | `+73.19+10.52i` | `+183.31-11.67i` |

With the root-finder bug fixed, `arXiv:2312.04391v3`'s qualitative finding is confirmed: at $\Lambda = 15$ (once $I_{\mathrm{FV}}$ is matched to $I_{\mathrm{cont}}$) and at $\Lambda = 12$ (where $|\Delta I_{\mathrm{FV},3}| \le 0.51\%$), $\pm 300\%$ shifts in $T^\chi$ produce only `~2.5–8.8%` shifts in $\mathbb{L}_{c1},\mathbb{L}_{n1}$ and `~8–10%` shifts in $\mathbb{L}_{c3},\mathbb{L}_{n3}$, whereas $\pm 30\%$ shifts in $a_I$ produce `~16%` shifts in $|\mathbb{L}_{c1}|$ (`~67%` in $\mathrm{Im}\,\mathbb{L}_{c1}$).

### 4.3 Neutral $K_L$ Extension & Convergence Checks
- Exact renormalization cancellation: bare $X_{c0}$ runs by `3.66×` and $A_{10}$ by `3.70×` across $\Lambda\in\{12,13.5,15\}$ while $\mathbb{L}$ remains invariant within `5.09%`.
- Exact neutral–charged $I=1$ identity: $\mathbb{L}_{n1} + \mathbb{L}_{+-0,1} = 0$ to `< 1e-10`; Dalitz-center ratios $|X_{c0}/X_{n0}| = 2$, $|X_{000,0}/X_{+-0,0}| = 3$ identically.
- Exact neutral $J=3$ ($I=3$) check (**revision 2**, comment `8115274946`): In `src/faddeev_ll_solver.cpp` (`Xpm0_2`), the two charged-pion spectator $J=3$ coefficients were corrected from $1/\sqrt{5}$ to $1/\sqrt{10}$, since $\langle 2,\mp 1; 1,\pm 1 \mid 3,0\rangle = 1/\sqrt{5}$ multiplied by $\langle 1,\mp 1; 1,0 \mid 2,\mp 1\rangle = 1/\sqrt{2}$ gives $1/\sqrt{10}$ (and the comment reporting $\sqrt{2/5}$ was fixed, along with the Condon–Shortley sign note $\langle 2,\pm 1; 1,\mp 1 \mid 1,0\rangle = +\sqrt{3/10}$). Re-running `faddeev_ll_solver.cpp` changes **only** $\mathbb{L}_{+-0,3}$ across the 15 `LL_results` runs (dropping by `21.57%–22.13%`; at $\Lambda=15$ baseline, `131.317 - 8.344i` $\to$ `102.806 - 6.504i`, `-21.71%`), with zero change to any other `LL_results` field. At the Dalitz center $s_0$, all $J=1$ terms cancel identically in
  $$\frac{X_{000,2}(s_0) + 3 X_{+-0,2}(s_0)}{\tau_2(s_0)\bigl(1+\Phi_{3;22}(p_{s_0})\bigr)} = 3\sqrt{\tfrac{2}{5}} + \frac{9}{\sqrt{10}} = \frac{15}{\sqrt{10}},$$
  verified to relative error `1.91e-16` (`neutral_J3_combo_rel_err`). For the $\Lambda=15$ baseline, $|\mathbb{L}_{000,3}/\mathbb{L}_{+-0,3}|$ moves from `1.5778` to **`2.0154`** at `(5,5)` and **`2.0154`** at `(s_0, s_0)`, matching the $I=3$ expectation $|\mathbb{L}_{000,3}/\mathbb{L}_{+-0,3}| \approx 2$ (small `0.0154` shift from $J=1$ admixture via $A^{-1}_{01}$); across 14/15 runs the ratio lies in `[1.9737, 2.0183]`, and in the strongly $I$-asymmetric `Lam15_aI_0p7_1p3` run it is `2.1379`. Regression tamper tests `T19` and `T20` in `src/tamper_tests.py` (`20/20`) explicitly reject `1/sqrt(5)` values.
- Convergence at $\Lambda = 15$: `max_contour_mu_diff_06_10_14 = 1.772e-4`, `max_mesh_diff_48_vs_72 = 4.271e-3`, `shell_vs_unprojected_rq_diff = 1.109e-12`, and `H_running` residuals `resid_Tp <= 8.60e-10`, `resid_T0 <= 4.02e-9`.

---

## 5. 18 Verified Primary-Source Errata (`data/errata_ledger.json`) & Published Impact

Every entry is verified verbatim by `src/literature_audit.py --check-local-tex` (`ERRATA_LITERAL_CHECKS=18/18`); no copyrighted arXiv `.tex` sources or tarballs are redistributed. **None** of the 18 errata overturn the main physics conclusions of their source papers. Four alter a visible published figure, table cell, or experimental-status statement (`E9`, `E6`, `E18`, `E12`); the remainder are formula-only or typographical errors whose downstream published results already used the correct expressions.

| ID | arXiv | Locator | Severity | Defect summary | Changes published number/figure/conclusion? |
|---|---|---|---|---|---|
| `E1` | `2312.04391v3` | L271 vs L470–473 | moderate | $G_1, G_2$ swapped relative to Eqs. (2.4), (2.18) | No (Eq. 2.18 & downstream use correct assignment) |
| `E2` | `2312.04391v3` | L734, L983 | minor | Free index $I'$ instead of dummy $I''$ on $Z_{J;II''}$ | No (index typo) |
| `E3` | `2312.04391v3` | L843 vs L871 | minor | $\tau_I(0) = -32\pi M_\pi a_I$ vs $\bar\tau_I = +32\pi M_\pi a_I$ | No (cancels in quadratic $\bar\tau_I\bar\tau_J$ terms) |
| `E4` | `2312.04391v3` | L1000 vs L1006, L1018 | moderate | Missing $1/G$ in shell-projected normalization | Formula only (published plots match $1/G$-normalized form) |
| `E5` | `2312.04391v3` | L1191 | moderate | Region-2 $q_1$ has $-$ instead of $+$ | Formula only (published plots match $+$ sign) |
| `E6` | `2312.04391v3` | L1448, L1453 | minor | Fig. 10(d) duplicates `011` for `111`; caption says $J=3$ for $J=1$ | **Yes — published Fig. 10(d) panel & caption** ($\mathbf{d}=(0,0,1)$ $\mathbb{L}$ unaffected) |
| `E7` | `2312.04391v3` | L1592–1595 vs L1617 | **major** | Double error in $|1,1\rangle^{(3)}$: norm² $= 16$ & $|00+\rangle \leftrightarrow |0+0\rangle$ swapped | Formula only (L1617 & $G_2=-2G_1$ unaffected) |
| `E8` | `2312.04391v3` | L1736, L1793 | minor | $\tilde T = \tilde T + A^{-1}B$; stray dagger $O^\dagger_{JJ_3}(0)$ | No (typo) |
| `E9` | `2312.04391v3` | L1927, L1942, L1949, L1977 | **major** | Global $1/3$ error in all $\mathbf{d}\neq\mathbf{0}$ $\mathcal{O}(L^{-3})$ energy shifts | **Yes — published Eqs. C.9/C.10/C.13 & Fig. 10(b) blue dotted curves** (solid curves & $\mathbb{L}$ unaffected) |
| `E10` | `2101.10246v4` | L599 vs L796 | moderate | $q_{2,k}^{*2}$ misses $/4 - m_\pi^2$ | Formula only (L796 correct) |
| `E11` | `2401.14293v1` | L1532 | **major** | $\mathcal{M}_3[000\to +0-]$ misses $-(P^2-M_\pi^2)$ | Formula only (`tab:LO-results` & NLO tables match exact $M_\pi^2-4s'_{13}$) |
| `E12` | `2101.10246v4` | L1095 | minor | Neutral $3\pi^0$ claim overlooks measured $K_L\to 3\pi^0$ | **Yes — prose experimental status** (BR $\approx 19.5\%$; formalism unaffected) |
| `E13` | `2101.10246v4` | L1466 | minor | Duplicates $|\chi_2\rangle_2^+$ for $|\chi_2\rangle_1^+$ | No (subscript typo) |
| `E14` | `2401.14293v1` | L1514 | minor | Prints $(8 - 9\Delta)$ for $(8 + 9\Delta)$ | No (RHS expansion uses $8+9\Delta$) |
| `E15` | `2401.14293v1` | L1497–1498 | minor | Uses $\mathcal{M}_2^{\text{LO}}$ for 4-pion amplitudes | No (notation typo) |
| `E16` | `2211.10126v2` | L1303, L1325 | minor | "finial result" typo; abs bars omit sign convention | No (typo/convention note) |
| `E17` | `2312.04391v3` | L935–952 (Eq. 3.28) | moderate | Omits $J=2$ channel off the Dalitz center | Negligible (`4.18e-6` / `3.64e-5` at `(5,5)`, zero at $s_0$) |
| `E18` | `2401.14293v1` | L2283 vs L1882 | moderate | `tab:numeric-results` $\mathcal{K}_{T,3}$ `non-OPE = -0.064` for `+0.063`/`+0.064` | **Yes — single printed table cell** (`NLO` & `Total` already used positive sign) |

---

## 6. Primary Sources Opened

- Pang, Bubna, Müller, Rusetsky & Wu (2024), *Lellouch–Lüscher factor for the $K \to 3\pi$ decays*, `arXiv:2312.04391v3`
- Hansen, Romero-López & Sharpe (2021), *Decay amplitudes to three hadrons from finite-volume matrix elements*, JHEP 04 (2021) 113, `arXiv:2101.10246v4`
- Hansen, Romero-López & Sharpe (2020), *Generalizing the relativistic quantization condition to include all three-pion isospin channels*, JHEP 07 (2020) 047, `arXiv:2003.10974v4`
- Müller, Pang, Rusetsky & Wu (2023), *Three-particle Lellouch–Lüscher formalism in moving frames*, JHEP 02 (2023) 214, `arXiv:2211.10126v2`
- Baeza-Ballesteros, Bijnens, Husek, Romero-López, Sharpe & Sjö (2024), *The isospin-3 three-particle $K$-matrix at NLO in ChPT*, `arXiv:2401.14293v1`
- Sharpe (2026), *PoS LATTICE2025* 021, `arXiv:2601.04147v2` (confirms $K\to 3\pi$ weak lattice amplitudes remain open)
- Cirigliano, Ecker, Neufeld, Pich & Portolés (2012), *Kaon Decays in the Standard Model*, RMP 84, 399, `arXiv:1107.6001v4`
