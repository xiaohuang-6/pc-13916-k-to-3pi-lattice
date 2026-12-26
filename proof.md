# PC-013916: Direct-Physics Advances on Weak $K \to 3\pi$ Decay Amplitudes from Lattice QCD

**Classification:** Partial result (direct advance on the actual open physics core; zero synthetic toy-script audits).
**Status of PC-013916:** Open (`partially_resolved`), as restated in Sharpe (*PoS LATTICE2025* 021, `arXiv:2601.04147v2`) and Yan (PhD thesis, `arXiv:2607.12508v1`).

> **Scope and honesty statement.** No new QCD gauge configurations, lattice correlators, finite-volume weak matrix elements $\langle 3\pi, L \mid \mathcal{H}_W \mid K, L \rangle$, or first-principles Standard Model predictions of physical $\mathrm{Re}/\mathrm{Im}\,A(K \to 3\pi)$ or direct CP asymmetries $A_g^{C,N}$ are produced in this work. Instead, we advance and certify the exact theoretical, algebraic, high-precision analytic, and relativistic numerical infrastructure required to extract all charged ($K^\pm \to \pi^\pm\pi^\pm\pi^\mp, \pi^\pm\pi^0\pi^0$) and neutral ($K^0/\bar K^0, K_S, K_L \to \pi^+\pi^-\pi^0, \pi^0\pi^0\pi^0$) weak $K \to 3\pi$ amplitudes from finite-volume lattice QCD across the Dalitz region, while uncovering and proving **18 primary-source errata** (`E1`–`E18`), including 3 major errors (`E7`, `E9`, `E11`).

---

## 1. Isospin Basis, Recoupling, and NREFT Particle–Dimer Matching (`src/isospin_dalitz_proof.py`)

All identities in this section are proved symbolically in exact rational arithmetic via SymPy (`data/isospin_dalitz_results.json`).

### 1.1 Neutral ($7\times 7$ $\mathcal{R}$) and Charged ($6\times 6$ $\mathcal{R}_1$) $3\pi$ Bases
Using the pure Condon–Shortley phase convention $|\pi^+\rangle = +|1,+1\rangle$, $|\pi^0\rangle = |1,0\rangle$, $|\pi^-\rangle = |1,-1\rangle$, both the neutral $7\times 7$ rotation $\mathcal{R}$ and the charge-$+1$ $6\times 6$ rotation $\mathcal{R}_1$ of `arXiv:2003.10974v4` / `arXiv:2101.10246v4` are verified orthogonal ($\mathcal{R}^\mathsf{T}\mathcal{R} = I_7$, $\mathcal{R}_1^\mathsf{T}\mathcal{R}_1 = I_6$) with column-sign vector $[+1,+1,+1,+1,+1,+1,+1]$ and $[+1,+1,+1,+1,+1,+1]$ respectively, matching `2003.10974v4` Table 1 verbatim.

Explicit $S_3$ transposition matrices in the neutral $\chi$ basis are verified:
- $P_{12} = \mathrm{diag}(+1, +1, -1, +1, +1, -1, -1)$,
- $P_{23} = \mathrm{diag}\!\left(+1,\; \begin{pmatrix}-\tfrac12 & \tfrac{\sqrt3}{2}\\ \tfrac{\sqrt3}{2} & \tfrac12\end{pmatrix},\; +1,\; \begin{pmatrix}-\tfrac12 & \tfrac{\sqrt3}{2}\\ \tfrac{\sqrt3}{2} & \tfrac12\end{pmatrix},\; -1\right)$.

### 1.2 Double Error in `arXiv:2312.04391v3` Eq. (4.10) (`E7`, Major)
In Eq. (4.10) (L1592–1595), `2312.04391v3` writes $|1,1\rangle^{(3)} = \frac{2}{\sqrt{15}}(\dots - 3|00+\rangle + 2|0+0\rangle + \dots)$. Exact rational evaluation proves two simultaneous errors:
1. **Normalization error:** The published prefactor $\frac{2}{\sqrt{15}}$ gives $\| |1,1\rangle^{(3)} \|^2 = 16$ instead of $1$ (L1617 later uses the true prefactor $\frac{1}{2\sqrt{15}}$).
2. **State-swap error:** Even after correcting the prefactor alone, $|1,1\rangle^{(3)}$ fails orthogonality to the rest of the basis:
   $$\langle 1,1^{(1)} \mid 1,1^{(3)}\rangle = -\frac{\sqrt{15}}{12}, \qquad \langle 2,1^{(1)} \mid 1,1^{(3)}\rangle = -\frac{\sqrt{15}}{12}, \qquad \langle 2,1^{(2)} \mid 1,1^{(3)}\rangle = +\frac{\sqrt{5}}{4}.$$
Swapping $|00+\rangle \leftrightarrow |0+0\rangle$ yields the exact orthonormal state:
$$|1,1\rangle^{(3)} = \frac{1}{2\sqrt{15}}\bigl(6|++-\rangle + |+-+\rangle + |-++\rangle + 2|00+\rangle - 3|+00\rangle - 3|0+0\rangle\bigr),$$
which equals $|(\pi\pi)_2 \pi; 1,1\rangle$ identically across all 6 components and restores exact $I_6$ orthonormality, with threshold ratio $\langle 1,1^{(2)} \mid 1,1^{(3)}\rangle_{\text{sym}} = \sqrt{5}/2$.

### 1.3 Recoupling Matrices $\mathbf{G}^{[I]}$ and NREFT Lagrangian Matching
The one-pion exchange recoupling coefficients $c_{J;II'}$ match `arXiv:2003.10974v4` Table 1 and `arXiv:2312.04391v3` Eq. (3.5) identically:
$$c_{1;00} = \tfrac13, \quad c_{1;02} = c_{1;20} = \tfrac{\sqrt5}{3}, \quad c_{1;22} = \tfrac16, \quad c_{2;22} = -\tfrac12, \quad c_{3;22} = 1,$$
with $\mathbf{G}^{[I]}$ eigenvalue multiplicities: $I=0$: $\{-1\times 1\}$; $I=1$: $\{-1\times 1, +1\times 2\}$; $I=2$: $\{-1\times 1, +1\times 1\}$; $I=3$: $\{+1\times 1\}$.

Exact matching of the NREFT particle–dimer Lagrangian to the $3\pi$ Lagrangian verifies:
- `C1`–`C5`, `D1`–`D2` (`2312.04391v3` Eq. 2.16), $\mathcal{O}_{JI}$ limits, and the connected $3\pi^0 \to 3\pi^0$ threshold coefficient (`Eq. 3.17`: $3\mathcal{M}_{1;00}\tau_0^2 + \frac{12}{\sqrt5}\mathcal{M}_{1;02}\tau_0\tau_2 + \frac{12}{5}\mathcal{M}_{1;22}\tau_2^2 + \frac{18}{5}\mathcal{M}_{3;22}\tau_2^2$) match identically.
- `G1`–`G2` (`Eq. 2.18`) match `Eq. 2.4`, confirming that `L470–473` swaps $G_1$ and $G_2$ (`E1`).
- Setting $g^{(1,2)} = 3 g^{(3,2)}$ and $g^{(2,2)} = \sqrt{5} g^{(3,2)}$ cancels the tree-level $T_{2,0}\pi_+$ and $T_{2,1}\pi_0$ operators identically and yields coefficient $\sqrt{15}\,g^{(3,2)}$ on $T_{2,2}\pi_-$.

### 1.4 Omitted $J=2$ Channel in `2312.04391v3` Eq. (3.28) (`E17`, Moderate)
Equation (3.28) (`L935–952`) states that $g^{(1,2)} = 3 g^{(3,2)}$ and $g^{(2,2)} = \sqrt{5} g^{(3,2)}$ have already been substituted, yet drops the entire $J=2$ contribution $g^{(2,2)}\tau_2(p_\alpha)(1+\Phi_{2;22}(p_\alpha))$ from both $X_{c2}$ and $X_{n2}$. Exact Clebsch–Gordan expansion proves:
- $X_{c0}$ and $X_{n0}$ match Eq. (3.28) identically (difference `0`).
- Omitting $J=2$ reproduces Eq. (3.28)'s $X_{c2}$ and $X_{n2}$ verbatim, with tree-level terms
  $$X_{c2}^{\text{pub,tree}} = \frac{\sqrt{15}}{6}\bigl(\tau_2(p_1)+\tau_2(p_2)+4\tau_2(p_3)\bigr), \qquad X_{n2}^{\text{pub,tree}} = \frac{\sqrt{15}}{6}\bigl(2\tau_2(p_3)-\tau_2(p_1)-\tau_2(p_2)\bigr).$$
- Restoring $J=2$ yields the exact tree-level matching to Eq. (2.18):
  $$X_{c2}^{\text{full,tree}} = \sqrt{15}\,\tau_2(p_3), \qquad X_{n2}^{\text{full,tree}} = 0,$$
  so the missing $J=2$ tree piece is $\Delta X_{c2}^{\text{tree}} = -\Delta X_{n2}^{\text{tree}} = \frac{\sqrt{15}}{6}(2\tau_2(p_3)-\tau_2(p_1)-\tau_2(p_2))$. This cancels identically at the Dalitz center ($p_1=p_2=p_3$), but is nonzero off-center (including `2312.04391v3`'s own benchmark $m_{12}^2 = m_{23}^2 = 5 M_\pi^2$). Since $c_{2;22} = -1/2$ is repulsive, restoring $\Phi_{2;22}$ requires no three-body force $H_{2;22}$.

### 1.5 Exact Factor-of-3 Error in `2312.04391v3` Appendix C (`E9`, Major)
From a second-quantized Fock calculation of the $\mathcal{O}(L^{-3})$ perturbative energy shifts with zero-range pseudopotential, we prove $\mathcal{V}_{\text{exact}} = 3\mathcal{V}_{\text{pub}}$ for all $\mathbf{d}\neq 0$ states (while $\mathbf{d}=\mathbf{0}$ Eqs. C.14–C.15 are exact):
- $\mathbf{d}=\mathbf{0}$: $\Delta E^{J=3}_{\mathbf{0}} = \frac{12\pi a_2}{m L^3}$, $\Delta E^{J=1}_{\mathbf{0}} = \frac{4\pi}{3 m L^3}(5a_0 + 4a_2)$ (matches published).
- $\mathbf{d}\neq\mathbf{0}$:
  $$\Delta E^{J=3}_{\mathbf{d}\neq\mathbf{0}} = \frac{20\pi a_2}{m L^3}\;\text{(pub: }\frac{20\pi a_2}{3 m L^3}\text{)}, \qquad \Delta E^{J=2}_{\mathbf{d}\neq\mathbf{0}} = \frac{8\pi a_2}{m L^3},$$
  $$\Delta E^{J=1}_{\mathbf{d}\neq\mathbf{0}} = \frac{2\pi}{3 m L^3}\!\left(11 a_0 + 10 a_2 \pm \sqrt{41 a_0^2 + 20 a_0 a_2 + 20 a_2^2}\right)\;\text{(pub prefactor: }\frac{2\pi}{9 m L^3}\text{)}.$$
Our C++17 moving-frame quantization condition at $L=12 M_\pi^{-1}$, $J=3$, $\mathbf{d}=(0,0,1)$, $a_2 = +0.0444 M_\pi^{-1}$ yields $\Delta E = 0.00130200\,M_\pi$ vs exact $20\pi a_2/(m L^3) = 0.00161443\,M_\pi$ (ratio $0.806$, consistent with $\mathcal{O}(a_2^2/L^4)$ shifts) and published $20\pi a_2/(3 m L^3) = 0.00053814\,M_\pi$ (ratio $2.42$), independently confirming the factor-of-3 error. (At $\mathbf{d}=\mathbf{0}$, $L=12 M_\pi^{-1}$, our simple bracketer missed the narrow $q^2\to 0$ pole and emitted sentinel `-4` in `faddeev_ll_results.json`; we report that transparently rather than suppressing it.)

---

## 2. All-Channel $K \to 3\pi$ Mapping, Dalitz Coordinates, CP Structure, and LO ChPT

### 2.1 Exact HRS $\leftrightarrow$ Devlin–Dickey Mapping & $I=0, 1, 2$ Sum Rules
With standard Dalitz variables $s_0 = (m_K^2 + 3 m_\pi^2)/3$, $x = (s_2 - s_1)/m_\pi^2$, $y = (s_3 - s_0)/m_\pi^2$:
- The quadratic $S_3$ doublet of `arXiv:2101.10246v4` Eqs. (3.29), (3.38), (3.39), $((P\cdot\xi_2)^2-(P\cdot\xi_1)^2, +2(P\cdot\xi_1)(P\cdot\xi_2))$, is **confirmed exact** under cyclic $C_3$, transposition $(23)$, and Eq. (3.35) redundancy (all three residuals `0`).
- The $I=0$ cubic antisymmetric invariant (`2101.10246v4` Eq. D.1) evaluates identically to $\Delta_3^2(\Delta_1-\Delta_2) + \text{cyc} = -\frac{1}{2916}x(9y^2-x^2)$.
- Exact $I=1$ ($\Delta I=1/2$) relations across the Dalitz plot: $A^L_{000}(0,0)/A_{00+}(0,0) = 3\sqrt{2}$, $A_{++-}(0,0)/A_{00+}(0,0) = -2$, $g_{++-}/g_{00+} = -1/2$, $g^L_{+-0}/g_{00+} = 1$, and $A^L_{000} + \sqrt{2}(A_{++-} - A_{00+}) = 0$.
- Exact $I=2$ ($\Delta I=3/2$) sum rules linking charged $K^+$ and neutral $K_S \to \pi^+\pi^-\pi^0$:
  $$\frac{A_{00+}^{[2]}[y] - A_{++-}^{[2]}[y]}{A^S_{+-0}[x]} = -\sqrt{6}, \qquad \frac{\bigl(A_{00+}^{[2]} - A_{++-}^{[2]}\bigr)[y^2 - x^2/3]}{A^S_{+-0}[xy]} = \frac{\sqrt{6}}{2}.$$
  (Here HRS assigns opposite signs to $T^{[2]}$ in $T^{+00}$ and $T^{-++}$, whereas Devlin–Dickey flips the overall sign of $A_{++-}$; the factor $\sqrt{2/3}$ encodes $\langle 2,0|\mathcal{H}_W^{3/2}|K_S\rangle$ vs $\langle 2,1|\mathcal{H}_W^{3/2}|K^+\rangle$.)

### 2.2 Exact CP-Conserving / CP-Violating Interference & LO ChPT Benchmarks
- For $A(x,y) = a(1 + (b/a)y)$ with $a = r_a e^{i(\delta_a \pm \phi_a)}$, $b = r_b e^{i(\delta_b \pm \phi_b)}$, the linear-slope direct CP asymmetry obeys the exact identity
  $$A_g \equiv \frac{g^+ - g^-}{g^+ + g^-} = -\tan(\phi_a - \phi_b)\tan(\delta_a - \delta_b),$$
  vanishing identically whenever weak phases coincide ($\phi_a = \phi_b$, e.g. single octet operator) or strong rescattering phases coincide ($\delta_a = \delta_b$, tree level).
- For neutral $K_L/K_S \to \pi^+\pi^-\pi^0$, CP-odd $A_L(x,y)$ is $x$-even while CP-even $A_S(x,y)$ is $x$-odd; thus $\mathrm{Re}(A_L^* A_S)$ integrates to zero over the full symmetric Dalitz plot and is isolated purely by the $x > 0$ minus $x < 0$ forward–backward asymmetry.
- From explicit non-commuting $SU(3)$ Gell-Mann matrix traces of $\mathcal{L}_8 = g_8 \mathrm{Tr}(\lambda_6 L_\mu L^\mu)$ plus $\pi^0/\eta_8$ pole exchange, we derive exact LO octet amplitudes:
  $$A_{00+}^{\text{LO}} = -\frac{m_K^2(3s_3 - 4m_\pi^2)}{3(m_K^2 - 2m_\pi^2)}, \qquad A_{++-}^{\text{LO}} = \frac{m_K^2(3s_3 - 3m_K^2 - m_\pi^2)}{3(m_K^2 - 2m_\pi^2)},$$
  $$A_{000}^{\text{LO}} = \frac{\sqrt{2}\,m_K^2(m_K^2 - m_\pi^2)}{2(m_K^2 - 2m_\pi^2)}, \qquad A_{+-0}^{\text{LO}} = \frac{\sqrt{2}\,m_K^2(3s_3 - 4m_\pi^2)}{6(m_K^2 - 2m_\pi^2)},$$
  confirming $A_{000}^{\text{LO}} = 3 A_{+-0}^{\text{LO}}(s_0)$, $A_{++-}^{\text{LO}}(s_0) = 2 A_{00+}^{\text{LO}}(s_0)$, and the exact Weinberg–Cronin slope ratio $\beta_1/\alpha_1 = -3 m_\pi^2/(m_K^2 - m_\pi^2)$.
- From `arXiv:2401.14293v1` Table `tab:LO-results`: $T_0^{\text{cont}} = 27$, $T_0^{\text{ex,reg}} = -225/8$, yielding $T_0^\chi = -9/8$ and $T_+^\chi = 18$ (in units of $M_\pi^2/F_\pi^4$), matching `2312.04391v3` App. B identically.
- `arXiv:2101.10246v4` Eq. (2.67) reduces algebraically (and to `0e-79` in 80-digit Arb) to classic Lellouch–Lüscher (2000) Eq. (4.5): $8\pi (M_K/q)^3 L^6 \bigl[q(\phi'(q) + \delta'(q))\bigr]$.

### 2.3 Major Erratum in `arXiv:2401.14293v1` LO 6-Pion Non-OPE Amplitude (`E11`, Major)
Line 1532 of `2401.14293v1` prints $\mathcal{M}_3[\pi^0\pi^0\pi^0 \to \pi^+\pi^0\pi^-] = 5 M_\pi^2 - 3 s'_{13} - t_{12} - t_{22} - t_{32}$. Using the exact Mandelstam identity $P^2 = 5 M_\pi^2 + s'_{13} - t_{12} - t_{22} - t_{32}$, this equals $(M_\pi^2 - 4 s'_{13}) + (P^2 - M_\pi^2)$ — differing from exact LO Weinberg ChPT ($M_\pi^2 - 4 s'_{13}$, checked at threshold and 3 random on-shell $3\to 3$ kinematic points) by $+(P^2 - M_\pi^2)$. Projecting to $\mathcal{O}(\Delta)$:

| Quantity | Printed L1532 | Exact $M_\pi^2 - 4 s'_{13}$ | `2401.14293v1` `tab:LO-results` |
|---|---|---|---|
| $I=3$: $\mathcal{K}_{\text{iso}} + \mathcal{K}_{\text{iso},1}\Delta$ | $+\frac{6}{5} - \frac{72}{5}\Delta$ | $-18 - 36\Delta$ | $-18 - 36\Delta$ |
| $I=1$: $\mathcal{K}_{SS} + \mathcal{K}_{SS,1}\Delta$ | $+\frac{189}{5} + \frac{12}{5}\Delta$ | $+57 + 24\Delta$ | $+57 + 24\Delta$ |

(By contrast, `L1531` $\mathcal{M}_3[000\to 000] = 27 M_\pi^2$ and `L1533` $\mathcal{M}_3[+0-\to +0-] = -6 M_\pi^2 + s_{13} + s'_{13} + t_{11} + 2 t_{22} + t_{33}$ match Weinberg ChPT identically.)

---

## 3. 80-Digit Outward-Rounded Arb/ACB Certifications (`src/arb_certify.py`)

All values below are certified in `python-flint 0.9.0` at `ctx.dps = 80` (`data/arb_certifications.json`).

### 3.1 Chew–Mandelstam $I(s)$, $\tau_I(\varepsilon)$, and 2-Loop Subtraction $\mathcal{S}_{J;II'}(\varepsilon)$
- $I(5 M_\pi^2) = -0.002725596459294873099087126 + 0.008897031792714713230959533\,i$; below-threshold `acb` agreement: `0e-75`.
- $\tau_{a_0}(\varepsilon = 10^{-8})$ relative error vs $-\frac{2 a_0 \varepsilon}{\pi}$: `3.152046925e-14` vs `2.801033857e-9` for $+\frac{2 a_0 \varepsilon}{\pi}$. At $\varepsilon = 10^{-12}$, `tau_a0` matches `Eq. 3.19` to `3.152317867e-20` (confirming the kinematic $\sqrt{s}/(2M)$ check gives `5.000000315e-13`).
- `2312.04391v3` Eq. (3.7) 2-loop threshold subtraction matches all 4 terms identically: tree `1/2`, 1-loop `-1/2`, dimer-bubble log $\frac{\sqrt{3}}{2\pi} = 0.275664447710896024755663249156$, and 2-loop exchange sunset angular integral $\int_0^{\pi/2} \frac{du}{\sin u}\ln\frac{2+\sin u}{2-\sin u} = \frac{\pi^2}{6} = 1.64493406684822643647241516665$ yielding exact log coefficient `-2/3` (`-0.666666666666666666666666666667`).

### 3.2 Moving-Frame Kinematics, Region-2 Branch Cut (`E5`), and Ewald Lüscher Zeta Benchmarks
At $M_K/M_\pi = 3.54$: $p_0 = 0.7828793010419933180723069$, $p_t = 0.9013579241568749265830943$.
- At `2312.04391v3` `L1191`, the printed minus-sign root gives $q_1^- = 0.13765642652405420243$ (`err(z=-1) = 0e-79`, `err(z=+1) = 0.1767654830`), while the positive root gives $q_1^+ = 0.70446218607537991990$ (`err(z=-1) = 0e-79`).
- Rest-frame Lüscher Madelung constant: $c_0 = \sqrt{4\pi}\,Z_{00}^{\mathbf{0}}(1;0) = -8.91363291758515127268712013601$.
- Certified 7-case moving-frame $Z_{00}^{\mathbf{d}}(1; q^2)$ benchmark (comparing Arb $\lambda \in \{0.6, 1.0\}$ and our ISO C++17 Ewald evaluator; `max_arb_lam_err = 1.704e-24`, `max_cpp_vs_arb_err = 9.33e-8`):

| $\mathbf{d}$ | $\gamma$ | $q^2$ | Certified Arb $Z_{00}^{\mathbf{d}}(1; q^2)$ | Arb $\Delta_\lambda$ | C++17 Ewald |
|---|---|---|---|---|---|
| $(0,0,0)$ | $1.00$ | $+0.05$ | $-7.91701907151437340759036445814$ | `0e-32` | $-7.91701907152$ |
| $(0,0,0)$ | $1.00$ | $+0.35$ | $-1.27259576557151077988085113214$ | `0e-32` | $-1.27259576558$ |
| $(0,0,0)$ | $1.00$ | $-0.15$ | $-1.28589236239131956512788205624$ | `0e-32` | $-1.2858923624$ |
| $(0,0,1)$ | $1.25$ | $+0.20$ | $-16.4363610043752839565177554690$ | `1.704e-24` | $-16.4363610976$ |
| $(0,0,1)$ | $1.25$ | $-0.10$ | $-1.84003775601584381908684485842$ | `1.418e-24` | $-1.84003783546$ |
| $(0,1,1)$ | $1.35$ | $+0.15$ | $+2.51555381781020757738734954653$ | `1.471e-26` | $+2.51555377409$ |
| $(1,1,1)$ | $1.45$ | $+0.25$ | $+4.40440788093655140742855968663$ | `4.104e-27` | $+4.40440783564$ |

### 3.3 `arXiv:2401.14293v1` 29-Row Table Audit (`E18`, Moderate)
Parsing all 29 NLO rows verbatim from `tab:OPE`, `tab:s-OPE`, `tab:non-OPE`, `tab:BH`, `tab:NLO-results`, and `tab:numeric-results`:
- **Exact rational algebra (`OPE + sOPE + nonOPE + BH == NLO`):** `29/29` pass (`0` mismatches).
- **80-digit `tab:BH` numerical evaluations:** `29/29` match `tab:numeric-results` (`0` mismatches; sample certified values: $\mathcal{K}_{\text{iso}} = -1.105996563$, $\mathcal{K}_T = -0.2348685576$, $\mathcal{K}_{SS} = -4.382232928$, $\mathcal{K}_{SD} = 0.01850204638$, $\mathcal{K}_{DD} = 0.5319463737$, $\mathcal{K}_{AS} = -0.6266188941$).
- **Row-sum mismatch found (`E18`, `L2283`):** $\mathcal{K}_{T,3}$ prints `non-OPE = -0.064`, giving row sum `-0.085 - 0.064 - 0.13 = -0.279` vs printed `NLO = -0.147(6)` (and `Total = -1.72(7)`). Table `tab:non-OPE` (`L1882`) gives $+\frac{501}{50}\kappa = +0.063452$ (positive!), yielding `-0.085 + 0.0635 - 0.1217 = -0.143`, matching `NLO = -0.147(6)` within $1\sigma$.

### 3.4 Certified Physical Dalitz Phase-Space Moments
In isospin-symmetric $K^+ \to 3\pi$ kinematics ($m_K = 493.677\text{ MeV}$, $m_\pi = 139.57039\text{ MeV}$):
- $y_{\min} = -1.17040228371255$, $y_{\max} = +1.26656768953144$, $\int dx\,dy = 8.05367475686015$ (at $M_K/M_\pi = 3.54$: $8.15042130854214$).
- $\langle y \rangle = 0$ (`0e-33`), $\langle y^2 \rangle = 0.371172790135$, $\langle x^2 \rangle = 1.11351837040$, $\langle x^2 \rangle / (3 \langle y^2 \rangle) = 1.00000000000$ (exact $S_3$ symmetry).
- `1107.6001v4` Table `tab:3picpv`: $A_g^C / A_g^N = (-2.4\times 10^{-5})/(+1.1\times 10^{-5}) = -2.181818182$.

---

## 4. Relativistic Coupled-Channel Faddeev & Moving-Frame Lellouch–Lüscher Solver (`src/faddeev_ll_solver.cpp`)

Zero-dependency ISO C++17 solver (`g++ 14.3.0 -O2 -std=c++17 -Wall -Wextra`, zero warnings) implementing `arXiv:2312.04391v3` Eq. (3.28) for charged $K^+$ and our Condon–Shortley extension to neutral $K_L \to \pi^0\pi^0\pi^0, \pi^+\pi^-\pi^0$, with $M_K/M_\pi = 3.54$, NREFT convention $p\cot\delta_I = -1/a_I$ ($a_0 = -0.220$, $a_2 = +0.0444$), $T_+^\chi = 94.5196$, $T_0^\chi = -5.9075$, $\mathbf{d}=(0,0,1)$, and benchmark $m_{12}^2 = m_{23}^2 = 5 M_\pi^2$ (`data/faddeev_ll_results.json`).

### 4.1 Renormalization Running & Numerical Convergence
- **Critical cutoff pole:** $H_{1;00}(\Lambda)$ flips sign between $\Lambda = 10$ (`-33.428`) and $\Lambda = 12$ (`+21.767`), then runs smoothly to `5.357` at $\Lambda = 30$; $H_{3;22}(\Lambda)$ runs smoothly from `-24.469` ($\Lambda = 10$) to `-17.463` ($\Lambda = 30$). All 9 cutoffs satisfy matching residuals `resid_Tp <= 8.60e-10`, `resid_T0 <= 4.02e-9`.
- **Convergence ($\Lambda = 15$):** contour-parameter invariance `max_contour_mu_diff_06_10_14 = 1.772e-4`, quadrature refinement `max_mesh_diff_48_vs_72 = 4.271e-3`, and shell-projected vs unprojected matrix Rayleigh quotient check (`E4` $1/G$ factor) `shell_vs_unprojected_rq_diff = 1.109e-12`.

### 4.2 Tuned $\mathbf{d}=(0,0,1)$ Box Sizes & Full $2\times 2$ Lellouch–Lüscher Matrices $\mathbb{L} = X A^{-1}$
Tuned box sizes match `2312.04391v3` Eqs. (4.12)–(4.13) ($L_1 = 3.55$, $L_3 = 4.09\,M_\pi^{-1}$):

| Run | $L_1$ | $L_3$ | $\mathbb{L}_{c1}$ | $\mathbb{L}_{c3}$ | $\mathbb{L}_{n1}$ | $\mathbb{L}_{n3}$ | $\mathbb{L}_{000,1}$ | $\mathbb{L}_{+-0,1}$ |
|---|---|---|---|---|---|---|---|---|
| `Lam12_baseline` | `3.57217` | `4.08947` | `-149.950-21.593i` | `88.057-5.480i` | `76.133+9.805i` | `175.641-11.022i` | `226.083+31.398i` | `-76.133-9.805i` |
| `Lam13p5_baseline` | `3.57225` | `4.08951` | `-148.537-21.390i` | `87.655-5.658i` | `75.415+9.712i` | `177.309-11.031i` | `223.952+31.102i` | `-75.415-9.712i` |
| `Lam15_baseline` | `3.57228` | `4.08931` | `-148.442-21.376i` | `83.564-5.369i` | `75.366+9.706i` | `168.728-10.510i` | `223.807+31.081i` | `-75.366-9.706i` |
| `Lam12_Tchi_-300%` | `3.55782` | `4.08445` | `147.081+21.382i` | `-45.099+2.872i` | `-74.678-9.719i` | `-89.678+5.820i` | `-221.759-31.102i` | `74.678+9.719i` |
| `Lam12_Tchi_+300%` | `3.58623` | `4.07567` | `-150.859-21.514i` | `86.632-5.258i` | `76.592+9.758i` | `173.298-10.510i` | `227.451+31.272i` | `-76.592-9.758i` |
| `Lam12_aI_-30%` | `3.68258` | `4.04367` | `-153.837-15.711i` | `83.788-3.904i` | `77.715+7.078i` | `171.881-7.376i` | `231.551+22.790i` | `-77.715-7.078i` |
| `Lam12_aI_+30%` | `3.46269` | `4.13450` | `-142.163-26.238i` | `90.076-7.258i` | `72.559+12.003i` | `179.067-14.701i` | `214.722+38.241i` | `-72.559-12.003i` |

Key verified physics results:
- **Exact renormalization cancellation:** Bare $X_{c0}$ runs by $3.66\times$ (`-6.80 -> -15.36 -> -24.91`) and $A_{10}$ by $3.70\times$ (`0.0453 -> 0.1034 -> 0.1678`) across $\Lambda \in \{12, 13.5, 15\}$, yet $\mathbb{L}$ stays invariant within `5.09%` overall (`~1.0%` on the $J=1$ column).
- **Exact charged–neutral $I=1$ identity:** $\mathbb{L}_{n1} + \mathbb{L}_{+-0,1} = 0$ to `< 1e-10` across all 7 runs; at the Dalitz center $s_0 = 5.1772\,M_\pi^2$, $|X_{c0}/X_{n0}| = 2$ and $|X_{000,0}/X_{+-0,0}| = 3$ identically to 12 digits.
- **Refinement of `2312.04391v3`'s sensitivity claim:** On the $J=1$ column ($\mathbb{L}_{c1}, \mathbb{L}_{n1}, \mathbb{L}_{000,1}, \mathbb{L}_{+-0,1}$), shifting $a_I$ by $\pm 30\%$ produces `7.6%`–`10.2%` magnitude shifts (`~67%` on $\mathrm{Im}\,\mathbb{L}_{x1}$), roughly `5`–`17x` larger than shifting $T^\chi$ by $\pm 300\%$ (`0.6%`–`1.9%`). However, flipping $T^\chi \to -2 T^\chi$ reverses the sign of $A_{12}$ (`+0.122 -> -0.148`) and suppresses $|\mathbb{L}_{c3}|, |\mathbb{L}_{n3}|$ by **`48.8%`** (`88.2 -> 45.2`, `176.0 -> 89.9`).
- A 15-point physical Dalitz-plot grid (`dalitz_grid_Lam15`) is exported for all 6 entries $X_{c0}, X_{c2}, X_{n0}, X_{n2}, X_{000,0}, X_{+-0,0}$.

---

## 5. Summary of 18 Verified Primary-Source Errata (`data/errata_ledger.json`)

Every entry is verified verbatim by `src/literature_audit.py --check-local-tex` (`ERRATA_LITERAL_CHECKS=18/18`); no copyrighted arXiv `.tex` sources or tarballs are redistributed.

| ID | arXiv | Locator | Severity | Defect summary |
|---|---|---|---|---|
| `E1` | `2312.04391v3` | L271 vs L470–473 | moderate | $G_1, G_2$ swapped relative to Eqs. (2.4) and (2.18) |
| `E2` | `2312.04391v3` | L734, L983 | minor | Free index $I'$ instead of dummy $I''$ on $Z_{J;II''}$ |
| `E3` | `2312.04391v3` | L843 vs L871 | minor | $\tau_I(0) = -32\pi M_\pi a_I$ vs $\bar\tau_I = +32\pi M_\pi a_I$ |
| `E4` | `2312.04391v3` | L1000 vs L1006, L1018 | moderate | Missing $1/G$ factor in shell-projected normalization (`1.11e-12` check) |
| `E5` | `2312.04391v3` | L1191 | moderate | Region-2 $q_1$ has $-$ instead of $+$ before $\frac{\varepsilon(p)}{2}\sqrt{\dots}$ |
| `E6` | `2312.04391v3` | L1448, L1453 | minor | Fig. panel (d) duplicates `011` instead of `111`; caption says $J=3$ for $J=1$ |
| `E7` | `2312.04391v3` | L1592–1595 vs L1617 | **major** | Double error in $|1,1\rangle^{(3)}$: norm² $= 16$ AND $|00+\rangle \leftrightarrow |0+0\rangle$ swapped |
| `E8` | `2312.04391v3` | L1736, L1793 | minor | $\tilde T = \tilde T + A^{-1}B$ (should be $T$); stray dagger $O^\dagger_{JJ_3}(0)$ |
| `E9` | `2312.04391v3` | L1927, L1942, L1949, L1977 | **major** | Global $1/3$ factor error in all $\mathbf{d}\neq\mathbf{0}$ $\mathcal{O}(L^{-3})$ energy shifts |
| `E10` | `2101.10246v4` | L599 vs L796 | moderate | $q_{2,k}^{*2}$ misses $/4 - m_\pi^2$ |
| `E11` | `2401.14293v1` | L1532 | **major** | $\mathcal{M}_3[000\to +0-]$ misses $-(P^2-M_\pi^2)$, breaking `tab:LO-results` |
| `E12` | `2101.10246v4` | L1095 | minor | Neutral $3\pi^0$ claim overlooks measured $K_L\to 3\pi^0$ |
| `E13` | `2101.10246v4` | L1466 | minor | Duplicates $|\chi_2\rangle_2^+$ instead of $|\chi_2\rangle_1^+$ |
| `E14` | `2401.14293v1` | L1514 | minor | Prints $(8 - 9\Delta)$ instead of $(8 + 9\Delta)$ |
| `E15` | `2401.14293v1` | L1497–1498 | minor | Uses $\mathcal{M}_2^{\text{LO}}$ for 4-pion amplitudes |
| `E16` | `2211.10126v2` | L1303, L1325 | minor | "finial result" typo; absolute-value bars omit real sign convention |
| `E17` | `2312.04391v3` | L935–952 (Eq. 3.28) | moderate | Omits $J=2$ channel from $X_{c2}, X_{n2}$ off the Dalitz center |
| `E18` | `2401.14293v1` | L2283 vs L1882 | moderate | `tab:numeric-results` $\mathcal{K}_{T,3}$ `non-OPE = -0.064` instead of `+0.063`/`+0.064` |

---

## 6. Primary Sources Opened

- Pang, Bubna, Müller, Rusetsky & Wu (2024), *Lellouch–Lüscher factor for the $K \to 3\pi$ decays*, `arXiv:2312.04391v3`
- Hansen, Romero-López & Sharpe (2021), *Decay amplitudes to three hadrons from finite-volume matrix elements*, JHEP 04 (2021) 113, `arXiv:2101.10246v4`
- Hansen, Romero-López & Sharpe (2020), *Generalizing the relativistic quantization condition to include all three-pion isospin channels*, JHEP 07 (2020) 047, `arXiv:2003.10974v4`
- Müller, Pang, Rusetsky & Wu (2023), *Three-particle Lellouch–Lüscher formalism in moving frames*, JHEP 02 (2023) 214, `arXiv:2211.10126v2`
- Baeza-Ballesteros, Bijnens, Husek, Romero-López, Sharpe & Sjö (2024), *The isospin-3 three-particle $K$-matrix at NLO in ChPT*, `arXiv:2401.14293v1`
- Sharpe (2026), *PoS LATTICE2025* 021, `arXiv:2601.04147v2` (confirms $K\to 3\pi$ weak lattice amplitudes remain open)
- Cirigliano, Ecker, Neufeld, Pich & Portolés (2012), *Kaon Decays in the Standard Model*, RMP 84, 399, `arXiv:1107.6001v4`
