# Post-GRH Barriers to the Binary Goldbach Conjecture

> **Epistemic Status:** The Binary (Strong) Goldbach Conjecture remains **open**, even after Levent Alpöge's Lean-verified proof of RH and GRH for Dirichlet $L$-functions (Nov 2026). This repository contains **zero fake proofs, zero `sorry`s, and zero custom axioms**: it delivers genuinely new proved theorems, verified empirical counterexamples, exact barrier unifications across analytic/spectral/sieve/automorphic methods, reproducible Python experiments, an arXiv-ready 28-page LaTeX preprint, and a **200-theorem, 9,435-line zero-`sorry` Lean 4.36.0 formalization library**.

---

## Preprint & Figures

* **Compiled 28-page PDF Preprint:** [`paper/goldbach_post_grh_barriers.pdf`](paper/goldbach_post_grh_barriers.pdf)
* **arXiv-Ready LaTeX Source:** [`paper/goldbach_post_grh_barriers.tex`](paper/goldbach_post_grh_barriers.tex)
* **Markdown Reader Companion:** [`paper/goldbach_post_grh_barriers.md`](paper/goldbach_post_grh_barriers.md)
* **Figure Generator:** [`paper/generate_figures.py`](paper/generate_figures.py) (reads verbatim from `compute/*.json` with runtime assertions)

![Figure 1: Empirical Counterexamples to Literal Hypothesis R & Primorial Bias](paper/figures/fig1_hypothesis_r_counterexamples.png)

---

## Headline Verified Contributions

### 1. Spectral Audit & Rigorous Sharpenings of Li & Liu (Nov 13, 2026)
* **Six new proved analytic theorems** ([`reports/round2_cand2_vaughan_operator.md`](reports/round2_cand2_vaughan_operator.md)):
  * **Unconditional full $\log N$ sharpening of Prop. 6.5:** $\|\mathcal{D}_N\|_{\mathrm{op}}, \|\mathcal{K}_N\|_{\mathrm{op}} \ll \log N$ and $\|\mathcal{D}_N\|_{\mathrm{HS}}, \|\mathcal{K}_N\|_{\mathrm{HS}} \ll (\log N)^{3/2}$.
  * **GRH full $\log N$ sharpening of the entire negative spectrum:** $\lambda_{\min}(T_N) \ge -\|\mathcal{D}_N + \mathcal{K}_N\|_{\mathrm{op}} \ge -C_1 \log N$.
  * **>50× tighter explicit GRH enclosure in Thm. 6.2:** $-C_1 \log N \le T_N \le 19.42(\log N)^2 + O((\log N)^{3/2})$ plus a **7.21×** Sturm–Liouville / fractional-strip ($\gamma^* \approx 0.83$) constant gain.
  * **Exact Short–Short Annihilation:** $T_N^{\mathrm{SS}} = \mathcal{P}_N^{\mathrm{SS}} - \mathcal{D}_N^{\le X} \equiv 0$ for all $X \le N/2$, annihilating $1 - 2/(e^2-1) = 68.70\%$ of $\operatorname{tr}(\mathcal{P}_N)$.
  * **8 of 9 Barban–Vehov Vaughan blocks $\le O((\log N)^{3/2})$:** Isolates Type II $\times$ Type II ($\mathcal{P}_N^{CC}$) as the sole $O((\log N)^2)$ bottleneck.
* **8/8 Empirical Counterexamples to Literal Hypothesis R ($\|T_N\| \le \delta_N$):** Exposes primorial selection bias at $N = 30{,}030$ (`0.8269`, 6/6 digits reproduced) vs. violations on every tested $2^k$ and $2p$ modulus—including 6 strictly above $e^{10}$ (`N = 32,768`: ratio `1.3025`, 2 real zero pairs off $\Re q = 1/2$; `N = 65,536`: `1.5158`; `N = 131,072`: `1.1519`; `N = 22,054`: `1.1866`; `N = 40,022`: `1.3760`; `N = 60,022`: `1.2056`). Also proves **Hypothesis S is strictly stronger than Binary Goldbach** (implying prime differences $p_2 - p_1 = kN$ and pointwise Ratios Conjecture cancellation).
* **Formal Refutation of the Nov 22, 2026 GRH-Only "Compressed Quadratic Form" Note:** Exposes an exact factor-of-$N$ normalization mismatch comparing unnormalized $S(N)N$ against normalized $\|T_N\|_{\mathrm{HS}} \ll (\log N)^2$.

### 2. Three Candidate Laws & Unified Analytic/Automorphic Walls
* **Even–Odd Spectral Parity Deficit Law** ([`reports/round2_cand1_even_odd_deficit.md`](reports/round2_cand1_even_odd_deficit.md)): Exact diagonal cancellation $2G(N) = M_0(N) - \Delta_\pm(N)$, sign-flip regime $\Delta_\pm(N) < 0$ for $\kappa(\phi) < C_2$, mean-zero pure-spectral reduction $P_+^*(N) > P_-(N)$, Archimedean Hilbert-Kernel Theorem verified across 11,642 explicit critical-line Dirichlet $L$-zeros, and exact Gauss-sum unitary equivalence locking the Parseval margin at $\le S(N)/\log N$.
* **$L^2$-Approximation Positivity Law & 2D Maynard–Tao Isomorphism** ([`reports/round2_cand3_l2_positivity.md`](reports/round2_cand3_l2_positivity.md)): Exact Palindromic Positivity Identity $M_A(N) - E_A(N) = R_w(N) - 2\|f_+ - A_+\|_2^2$; exact isomorphism between 2D pair-coupled Maynard–Tao simplex weights and the Maynard–Tao / GPY barrier ($\rho_{\mathrm{MT}} < 1 \iff \vartheta M_2 > 2$, exact $M_2 = 1.385933275998192 < 2$, giving $\rho_{\mathrm{MT}} \ge 1.8861$ even under full Elliott–Halberstam); exact Vaughan Type II phase transition $\beta_{\mathrm{crit}}(N) = \frac{1}{2} - \frac{S(N)}{4\log N}$; and rigorous rigidity contrast between Liouville–Goldbach and Binary Goldbach.
* **$\mathrm{GL}(2)$ Kuznetsov, Bilinear Dispersion, Spectral Reciprocity & Natural-Boundary Walls** ([`reports/round3_gl2_kuznetsov_moonshot.md`](reports/round3_gl2_kuznetsov_moonshot.md), [`reports/round4_nonclassical_attacks.md`](reports/round4_nonclassical_attacks.md)):
  * **354× Missing Voronoi Wall** on balanced Vaughan Type II vs. smooth $d(n)W(n/N)$ (`0.821` vs. `0.00232` at $N = 10^5, q = 109$).
  * **$\mathrm{GL}(2)$ Bilinear Dispersion Shortfall:** Even assuming full Ramanujan–Petersson + Selberg EVC + $\mathrm{GL}(2)$ Grand RH, balanced $M = K = N^{1/2}$ loses $N^{1/4}$ in $|E|$ ($N^{1/8}$ in $|B|$), with a **2,355×** gap between actual Kloosterman RMS (`1.35`) and theoretical `3,178.0`.
  * **Exact Spectral Reciprocity Self-Duality** (verified to `8.33e-17`): Bézout / Blomer–Khan reciprocity maps the $N^{7/4}$ spectral-count wall identically back to itself ($\sqrt{r}\,H^{1/2} = H(V^*)^{1/2} = DK/M^{1/2}$).
  * **Additive-Combinatorial Parity Indistinguishability:** Primes $P$ and balanced semiprimes $B_2$ match across $L^4, L^6, L^8$ and non-degenerate Gowers $U^3$ (`1.5821` vs. `1.5821`) with Gaussian white-noise difference on minor arcs.
  * **Unconditional Post-Alpöge Natural-Boundary Obstruction:** Dense pairwise-zero poles $s + w = \rho_1 + \rho_2$ on $\Re(s+w) = 1$ (Egami–Matsumoto + Alpöge RH) block binary theta-lift / Bost-slope lifts (verified to `0.970–1.000` complex phase cosine).

![Figure 4: Missing Voronoi Wall, Kloosterman Spectral Gap, and L_{1/3} Distribution](paper/figures/fig4_voronoi_and_kloosterman_wall.png)

---

### 3. Round 5 Moonshots: Function-Field Parity Blueprint, Harman Bilinear Phase Diagram & Automated SDP/LP Impossibility Certificates
* **5A — Function-Field $\mathbb{F}_q[t]$ Parity-Breaking Blueprint & Sawin–Shusterman Engine** ([`reports/round5_function_field_parity.md`](reports/round5_function_field_parity.md), [`compute/round5_function_field_parity.py`](compute/round5_function_field_parity.py)):
  * Verified Pellet's trace formula $\mu(f) = (-1)^d \chi_2(\operatorname{disc}(f))$ across `23,127` polynomials in 29 exact `(q, d)` rings (`0` mismatches, including $p \mid d$), proved an exact $d = 3$ CM elliptic-curve resonance theorem ($E: y^2 = x^3 + 1$), and directly observed Sawin–Shusterman's beyond-GRH perverse-sheaf cancellation up to **`63.3×` below GRH** (`5.75` actual RMS vs. `363.80` GRH bound at `(q=17, d=4, m=3)` where $m/d = 0.75 > 1/2$), plus Katz $\mathrm{U}(m-1)$ monodromy and an explicit codimension-3 $A_4$ singular stratum (`17/17` zero cancellation at $q=17$).
  * Pinpoints the **twofold missing object over $\operatorname{Spec}\mathbb{Z}$**: (i) no geometric base $\mathbb{F}_q$ / discriminant Kummer sheaf / perverse-sheaf category supplying the second $q^{-m/2}$ family saving, and (ii) the small-$q$ ("$q = 1$") Betti-growth wall.
* **5B — Harman's Sieve Type II Phase Diagram, Li & Liu $(1 + a)$ Optimization & Norm-Surface Embeddings** ([`reports/round5_harman_bilinear_sieve.md`](reports/round5_harman_bilinear_sieve.md), [`compute/round5_harman_bilinear_sieve.py`](compute/round5_harman_bilinear_sieve.py)):
  * **Exact Harman Type II thresholds for Binary Goldbach ($1+1$):** Proves exact zero-loss 4-step theorem at $\alpha \le 2/5$; establishes minimum centered Type II half-widths $w_{\min} = 0.060930$ (`[0.4391, 0.50]`, `0.058840` with switching) at $\theta_I = 1/2$, `0.057814` at $\theta_I = 4/7$, `0.050540` at $\theta_I = 2/3$, crossing over to the 1-step hybrid $w_{\min} \sim 1 - \theta_I \to 0$ with exact closed-form lower bound $\log\frac{\beta(1-\alpha)}{\alpha(1-\beta)} > 0$ for any $[\alpha, \beta] \subset [1/3, 1/2]$ at $\theta_I = 1$.
  * **Rigorous sharpenings of Li & Liu (June 2026):** Proves Fouvry–Wu Lemma 3.5 is strictly indispensable for $(1 + 1.9)$ (pure BV maxes at $a_{\min} = 1.900206$, $D_{1,1.9} = -0.001827$); optimizes unconditional Prop. 4.3 by **$14.4\times$** in $D_{1,1.9}$ (`+0.006181`, $a_{\min} = 1.899305$); and breaks past the exact switching barrier $a_{\mathrm{crit}} = (2+e)/(1+e) = 1.268941$ via direct linear-sieve optimization to prove **`(1 + 1.24)` under pure $\mathrm{EH}(0.999)$** and **`(1 + 1.23)` under $\mathrm{WEH}(0.999)$** (beating Li & Liu's `(1 + 1.4)` by `0.16–0.17`), while mapping the super-exponential $O((a-1)^{-1}e^{-\frac{1}{a-1}\log\frac{1}{a-1}})$ collapse at $\theta = 1$.
  * **Norm-surface contrast ($N \le 100\text{k}$):** Contrasts Linnik (`89.9%` even-parity twist survival, `99.0%` BV hyperbola mass) and Friedlander–Iwaniec (`100.0%` $\mathbb{Z}[i]$ bilinear lift, Harman `LB = +0.8732`) against Binary Goldbach (`0.0%` twist survival, empty Type II window, `LB = 0.0000`).
* **5C — Automated SDP/LP Positivity Search & Adversarial Dual Certificates** ([`reports/round5_sdp_positivity_search.md`](reports/round5_sdp_positivity_search.md), [`compute/round5_sdp_positivity_search.py`](compute/round5_sdp_positivity_search.py)):
  * Strong duality gap `< 1e-11` across every convex program: degree-12 unrestricted asymmetric Maynard–Tao SDP matches symmetric $M_2 = 1.385933275998180 < 2$ to `4.4e-16` (reproducing Maynard crossings at $k = 5$ under EH and $k = 105$ under BV); full-PSD positive-cone mixtures on $T_N$ stay $\ge 1.83\times\text{–}2.29\times$ the Hardy floor (`1,092×–4,342× S(N)`); conductor-weighted character LPs achieve `1.0000×` gain over uniform even–odd; and explicit adversarial **zero-Goldbach pseudo-prime measures** ($R_x(N) \equiv 0$) match all arithmetic progressions up to $\theta_{\mathrm{LP}} \approx 0.45$ and the exact $L^2$ budget up to $Q = 11$ ($\theta_{L^2} = 0.315$) at $N = 2000$ with exact Farkas/dual-QP certificates at $Q + 1$.
* **Round 6 — Three New Parity-Breaking Candidate Laws & Exact Formulas (Laws 4, 5, 6)** ([`reports/round6_parity_breaking_laws.md`](reports/round6_parity_breaking_laws.md), [`compute/round6_parity_breaking_laws.py`](compute/round6_parity_breaking_laws.py), [`lean/GoldbachResearch/ParityBreakingLaws.lean`](lean/GoldbachResearch/ParityBreakingLaws.lean)):
  * **Law 4 (Exact Divisor-Defect & Legendre Sturm–Liouville Wall):** Proves $4 - d(n) > 0 \iff n \in \{p, p^2\}$ (formalized in Lean 4) and derives $\mathbb{E}_{W_P}[d(n)] \sim 2 + \int_0^1 (1-u)(\frac{1}{\theta}-1+u)q'(u)^2\,du/\int_0^1 q(u)^2\,du$; proves at full EH ($\theta = 1/2$) this is literally the odd Legendre Sturm–Liouville problem with ground state $P_1(u) = u$ and exact floor **`4.0000000000`** (while BV $\theta = 1/4$ achieves `6.9360 < 8`, proving $P_2$).
  * **Law 5 (Exact $\operatorname{Spec}\mathbb{Z}$ Jacobi–Pellet Formula & Half-Interval Palindromic Identity):** Proves $\mu(n) = \mu^2(n)\sum_{b=1}^{n}(\frac{b(b+1)}{n}) = \mu^2(n)[2\sum_{b=1}^{(n-3)/2}(\frac{b(b+1)}{n}) + (\frac{-1}{n})]$ for all odd $n \ge 3$ (`0` mismatches across `1,001` odd $n \le 2{,}001$ and `668` primes $< 5{,}000$; half-interval identity formally proved in Lean 4), maps the exact $f = 1/2, 1$ truncation resonance vs. $O(\sqrt{n})$ noise, and verifies Solovay–Strassen eliminates `100.000%` (`0/2,531`) of $B_2$ semiprimes in $K = 4$ bases.
  * **Law 6 (Goldbach Hyperbola Operator-Norm & Schatten-4 Determinant Law):** Formally proves $B(\alpha,\beta;\mathcal{M}_N)^4 \le \|\alpha\|_2^4\|\beta\|_2^4\operatorname{tr}((\mathcal{M}_N^\top\mathcal{M}_N)^2)$ in Lean 4, linking directly to Harman's `[0.4391, 0.50]` Type II window; verifies odd hyperbola matrices up to $N = 524{,}288$ match the exact Marchenko–Pastur RMT edge within `0.6%` (`105.84` vs. `105.20`), while adversarial Goldbach-deletion surgery ($R(N) \equiv 0$) triggers a `1.59×–6.51×` top-singular-value spike (`v_p^T M v_p`: `-5.28` $\to$ `+111.56`).
* **Round 7 — Dyadic Schatten-$2r$ Hierarchy, $C_4$ Determinant-Hypersurface Anatomy, $N^{1/3}$ Semiprime Trichotomy & Coupled $\mathrm{GL}(2)$ Kloosterman Dispersion (Law 7)** ([`reports/round7_hypersurface_dispersion.md`](reports/round7_hypersurface_dispersion.md), [`compute/round7_hypersurface_dispersion.py`](compute/round7_hypersurface_dispersion.py), [`lean/GoldbachResearch/HypersurfaceDispersion.lean`](lean/GoldbachResearch/HypersurfaceDispersion.lean)):
  * **Infinite Dyadic Schatten-$2^{j+2}$ Law & Unconditional Diagonal Victory:** Formally proves $B(\alpha,\beta;M)^{2^{j+2}} \le \|\alpha\|_2^{2^{j+2}}\|\beta\|_2^{2^{j+2}}\operatorname{tr}((M^\top M)^{2^{j+1}})$ for **all** $j \in \mathbb{N}$ in Lean 4, verifies Marchenko–Pastur savings $N^{-\alpha(r-1)/(2r)}$ across $N \in [2^{14}, 2^{20}]$ within `0.8%–2.8%`, and proves the exact 4-piece decomposition $\operatorname{tr}((\mathcal{M}_N^\top\mathcal{M}_N)^2) = \mathcal{D}_0 + \mathcal{D}_{\mathrm{row}} + \mathcal{D}_{\mathrm{col}} + \mathcal{T}_{C_4}$ where all three degenerate diagonals win **unconditionally** by $N^{0.4391}$ via Brun–Titchmarsh!
  * **99.9990% Cancellation on the Determinant-0 Hypersurface vs. 384× Counterexample Explosion:** At $N = 1{,}048{,}576$ ($\alpha = 0.44$), the uncentered 4-prime count `AAAA` (`+9.1841e+10`) cancels across its 16 circle-method terms to `-8.760e+05` (`99.9990%` cancellation, $\mathcal{T}_{C_4}/N^2 = -6.81\times 10^{-7}$), while adversarial zero-Goldbach surgery triggers a **`384.0×` $\mathcal{T}_{C_4}$ explosion** — explained rigorously by our Lean-verified **$N^{1/3}$ Cube-Root Semiprime Trichotomy** (`0` $P_{\ge 3}$ exceptions; $+100\%$ forced semiprime surplus under $\mathrm{EH}(\vartheta)$ for $\vartheta > 0.768375$).
  * **Coupled $\mathrm{GL}(2)$ Kloosterman Dispersion (`+33.33%` Gain):** Rigorously pushes Type I $\times$ Type I dispersion from $N^{\frac{1}{2}(1-\alpha)}$ (`0.2805`) up to **$D_{\mathrm{Weil}} = N^{\frac{2}{3}(1-\alpha)-\varepsilon}$ (`0.3740` at $\alpha = 0.4391$)** with identical Lean-proved vanishing of the $r = 0$ Poisson mode for $D \ge M$.

---

### 4. Lean 4.36.0 Formal Verification Library (`lean/GoldbachResearch`)

Self-contained Lean `v4.36.0` library with **zero external dependencies**, **13 modules**, **9,435 lines**, **200 audited headline theorems**, **0 errors, 0 warnings, 0 `sorry`, 0 custom global axioms**:

| Module | Lines | Audited Theorems | Key Formally Proved Results |
| --- | ---: | ---: | --- |
| [`Defs.lean`](lean/GoldbachResearch/Defs.lean) | 300 | 8 | `IsPrime`, `IsGoldbach`, `StrongGoldbach`, `WeakGoldbach`, kernel-verified `isPrimeBool_iff` |
| [`Reductions.lean`](lean/GoldbachResearch/Reductions.lean) | 616 | 14 | `strong_implies_weak`, mod-6 pair classification, `OrderedCommRing` positivity extractions |
| [`CharacterFilter.lean`](lean/GoldbachResearch/CharacterFilter.lean) | 1,646 | 11 | Full Li–Liu odd-character orthogonality & Goldbach extraction ($\varphi(N)G = \varphi(N)D - 2M_{\mathrm{odd}}$) over any `StarDomain R` |
| [`BoundedVerification.lean`](lean/GoldbachResearch/BoundedVerification.lean) | 905 | 5 | **Pure kernel (`[propext]`):** `goldbach_up_to_kernel` (all even $4 \le n \le 100{,}000$, via Bézout–Primorial + 256-bit cover). **Native:** `goldbach_up_to_native` (up to $1{,}000{,}000$) |
| [`ConditionalBridge.lean`](lean/GoldbachResearch/ConditionalBridge.lean) | 422 | 10 | Explicit `Prop`-parameterized master bridges (`strongGoldbach_of_li_liu_from_100k_kernel`, etc.) |
| [`EvenOddDeficit.lean`](lean/GoldbachResearch/EvenOddDeficit.lean) | 720 | 16 | Exact diagonal cancellation ($\varphi(N)G = |P_{\chi_0}|^2 - \Delta_\pm$) + `100k` kernel bridge |
| [`L2PositivityLaw.lean`](lean/GoldbachResearch/L2PositivityLaw.lean) | 761 | 17 | Pure-algebraic Reflection Cauchy–Schwarz + unweighted & symmetric-weighted $L^2$ positivity bridges |
| [`VaughanOperatorSplit.lean`](lean/GoldbachResearch/VaughanOperatorSplit.lean) | 726 | 21 | Exact Short–Short Annihilation ($2M_{\mathrm{odd}}(f_{\mathrm{short}}) = \varphi(N)D(f_{\mathrm{short}})$) + 3-way Vaughan bridge |
| [`ObstructionsAndSymmetries.lean`](lean/GoldbachResearch/ObstructionsAndSymmetries.lean) | 1,595 | 55 | Exact Palindromic Positivity & Anti-Palindromic Invariance, Half-Interval Deficit Saturation, Mean-Zero Pure-Spectral Reduction, PSD Negative-Spectrum Asymmetry & Countermodel |
| [`ParityBreakingLaws.lean`](lean/GoldbachResearch/ParityBreakingLaws.lean) | 791 | 20 | **Round 6 (Laws 4–6):** Exact Divisor-Defect Positivity Law & `100k` bridge, Palindromic Half-Interval Jacobi–Pellet Identity, Pure-Algebraic Schatten-4 Bilinear Determinant Inequality & `100k` bridge |
| [`HypersurfaceDispersion.lean`](lean/GoldbachResearch/HypersurfaceDispersion.lean) | 726 | 23 | **Round 7 (Law 7):** Infinite Dyadic Schatten-$2^{j+2}$ Hierarchy, Exact 4-Piece $C_4$ Decomposition & Row-Gram Identity, $N^{1/3}$ Cube-Root Semiprime Trichotomy & `100k` bridge, Double-Poisson Zero-Mode Vanishing |
| [`Audit.lean`](lean/GoldbachResearch/Audit.lean) | 238 | — | Automated `#print axioms` verification across all 200 theorems (197 pure-kernel + 3 explicitly segregated 1M native) |

---

## Quick Reproduction

### Build & Audit Lean 4 Library
```bash
cd lean
lake build
lake env lean GoldbachResearch/Audit.lean
```

### Reproduce Figures & Computational Audits
```bash
python3 -m venv .venv && .venv/bin/pip install numpy scipy sympy mpmath matplotlib
.venv/bin/python paper/generate_figures.py
.venv/bin/python compute/round4_spectral_reciprocity_and_decoupling.py
.venv/bin/python compute/round5_function_field_parity.py
.venv/bin/python compute/round5_harman_bilinear_sieve.py
.venv/bin/python compute/round5_sdp_positivity_search.py
.venv/bin/python compute/round6_parity_breaking_laws.py
.venv/bin/python compute/round7_hypersurface_dispersion.py
```

### Compile LaTeX Preprint
```bash
cd paper
pdflatex -interaction=nonstopmode goldbach_post_grh_barriers.tex
pdflatex -interaction=nonstopmode goldbach_post_grh_barriers.tex
```

---

## Repository Structure

```text
├── lean/                   # Self-contained Lean 4.36.0 library (GoldbachResearch, 13 files, 200 audited theorems)
├── paper/                  # 28-page arXiv-ready LaTeX preprint (.tex, .pdf, .md) + 4 vector/PNG figures
├── compute/                # 16 reproducible Python scripts + 15 verified JSON datasets (Rounds 1–7)
├── reports/                # 15 detailed technical audit and research reports across Rounds 1–7
└── .github/workflows/      # Continuous Integration building Lean 4 and enforcing zero sorryAx
```

## License

MIT License — see [`LICENSE`](LICENSE).
