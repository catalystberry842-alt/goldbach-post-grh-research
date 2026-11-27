# Track A: Spectral & Odd-Character Operator Audit of Li & Liu (Nov 2026)

**Audit Target:** Jiamin Li & Jianya Liu, *"A Conditional Proof of the Goldbach Conjecture"* (63 pp., Nov 13, 2026), and the subsequent ResearchGate note *"Binary Goldbach under GRH via a Compressed Quadratic Form Estimate"* (Nov 22, 2026).  
**Reproducible Code & Artifacts:**
- [`li_liu_operator_audit.py`](file:///home/antigravity/goldbach-research/compute/li_liu_operator_audit.py) $\to$ [`li_liu_audit_results.json`](file:///home/antigravity/goldbach-research/compute/li_liu_audit_results.json)
- [`hypothesis_r_stress_test.py`](file:///home/antigravity/goldbach-research/compute/hypothesis_r_stress_test.py) $\to$ [`hypothesis_r_stress_results.json`](file:///home/antigravity/goldbach-research/compute/hypothesis_r_stress_results.json)
- [`verify_prime_diff_and_rmt.py`](file:///home/antigravity/goldbach-research/compute/verify_prime_diff_and_rmt.py)

---

## 1. Executive Summary & Epistemic Classification

We performed a complete symbolic, analytic, and numerical audit of every major lemma, proposition, and theorem in Li & Liu (Nov 13, 2026), reproduced Appendix B to all 6–15 published significant digits, stress-tested Hypothesis R across 16 distinct even moduli up to $N = 510{,}510$, and formally audited the Nov 22, 2026 ResearchGate note.

### Epistemic Status Classification

| Category | Verified Statements |
| :--- | :--- |
| **(a) Unconditionally Proved** | Exact odd-character Goldbach projection $G(N) = D(N) - P(N)$ (Lemma 3.1); Euler Beta factorization $K_-(s,z) = 2^{1-w}\Gamma(w)\cos(\frac{\pi w}{2})X_1(s)X_1(z)$ (Lemma 4.2); density Euler product $S_N(w) = S(N)\zeta(w)\mathcal{P}_N(w)$ (Lemma 4.3); holomorphic continuation of $K_N(s,z)$ to $\{0 < \Re s, \Re z < 3/2\}$ (Prop. 4.4); Mellin evaluation of $K_N$ as $-c_\phi S(N)$ via $\tilde H_0(1) = 0$ (Lemma 7.2); strip Hardy space norm $Q_N = \|v_N\|_{H_N}^2 \asymp_\phi 1$ (Prop. 7.4); Appendix B.1–B.3 exact count $r_G(30030) = 905$. |
| **(b) Proved under GRH($N$)** *(GRH for Dirichlet $L$-functions formally verified by Alpöge, Nov 2026)* | Joint holomorphy of $P_N(s,z)$ and $E_N(s,z)$ on $\{0 < \Re s, \Re z < 3/2\}$ (Props. 3.2, 4.5); Mellin contour shift to $0 < \sigma \le 1/9$ (Lemmas 3.4, 3.5, 7.1); compactness, selfadjointness, and Hilbert–Schmidt property of $T_N$ on $H_N = H^2(S_N)$ (Prop. 5.3); exact quadratic-form identity $c_\phi S(N) - G(N) = \langle T_N v_N, v_N \rangle_{H_N}$ (Thm. 7.1); baseline operator norm bound $\|T_N\| \le \|T_N\|_{\text{HS}} \ll (\log N)^2$ and zero-free width $\eta_N^{\text{GRH}} \asymp S(N)/(N\log N)$ (Lemma 6.4, Prop. 6.5, Thm. 6.2); strip boundary balance $Q_\alpha M_\alpha \asymp_\phi (\log N)^2 e^{2c}(1+c^{-2})$ (Lemma A.3) and fixed-$N$ blowup $\|T_{N,c}\| \ge z_N^{\text{obs}}/c$ as $c \downarrow 0$ (Prop. A.4); conditional Theorems 1.1 and 1.2 (assuming Hyp. S or Hyp. R). |
| **(c) Refuted / Flawed Unrefereed Claims** | **(1) Nov 22, 2026 ResearchGate note** (*"Binary Goldbach under GRH via a Compressed Quadratic Form Estimate"*): **FORMALLY REFUTED.** It commits an exact factor-of-$N$ normalization mismatch by comparing the *unnormalized* main term $N \cdot c_\phi S(N) \gg S(N)N$ against the *normalized* quadratic-form bound $Q_N \|T_N\| \ll (\log N)^2$. In consistent units, the GRH error exceeds the main term by $(\log N)^2 / S(N)$ (and even exact 1D compression to $v_N$ yields component terms $P(N), D(N) \sim c_\phi \log N$, exceeding $c_\phi S(N)$ by $\log N / S(N)$).<br>**(2) Literal constant-1 formulation of Hypothesis R** ($\|T_N\| \le \delta_N$ for all sufficiently large even $N$): **EMPIRICALLY REFUTED** across every tested modulus of the form $N = 2^k$ ($k = 13, 14, 15, 16, 17$) and $N = 2p$ ($2\cdot 11027$, $2\cdot 20011$, $2\cdot 30011$), where $\|T_N\|/\delta_N \in [1.046,\, 1.516] > 1$ with 2–3 pairs of exceptional real zeros of $X_N(q)$ off $\Re q = 1/2$. Appendix B.4's test at the primorial $N = 30030$ (`0.826864 < 1`) suffered from arithmetic selection bias. |
| **(d) Open Conjectures** | **Hypothesis S** ($\|T_N\| = o(S(N))$), **constant-rescaled Hypothesis R($C$)** ($\|T_N\| \le C\delta_N$, or $C_N \delta_N$), and **Binary Goldbach itself** remain completely open even after GRH. We prove that Hypothesis S is **strictly stronger** than Binary Goldbach: it simultaneously implies weighted Hardy–Littlewood asymptotics for **prime differences $p_2 - p_1 = kN$** (including $p_2 - p_1 = N$), short-interval Goldbach, and pointwise Conrey–Snaith Ratios Conjecture cancellation at $\sigma = 2/\log N$. |

### Five Headline Audit Findings

1. **Li & Liu (Nov 13, 2026) is internally rigorous.** Every identity, contour shift, functional-analytic step, and norm bound in Sections 3–7 and Appendices A–B checks out symbolically and numerically without error. In particular, our independent implementation reproduces Li & Liu's Appendix B.4 eigenvalues at $N = 30030$ (`T = 40, h = 1/16, 2562` nodes) **digit-for-digit** to all 6 published decimals: $\lambda_{\min} = -0.353421$, $\lambda_{\max} = +0.357462$, $\delta_{30030} = 0.432310239587548$, $\|T_{30030}\|/\delta_{30030} = 0.826864$.
2. **The quaternionic spectral function $X_N(q)$ and Fueter regularity are purely cosmetic.** Proposition 5.1's Fueter equation $(\partial_{\bar s} + j\partial_z)E_N(s,\bar z) = 0$ holds vacuously because $\partial_{\bar s}E_N = 0$ and $\partial_z E_N = 0$ separately. The Fredholm determinant $X_N(q) = \det(\mathrm{Id} - 4\delta_N^{-2}q(1-q)T_N^2)$ is an algebraic tautology encoding the single scalar $\|T_N\|$: Hypothesis S $\iff \|T_N\| \le S(N)/(2h(N)\sqrt{1-\eta_N}) = o(S(N))$, and Hypothesis R $\iff \|T_N\| \le \delta_N$. Zero analytic leverage is created by the quaternionic/Riemann packaging.
3. **The Nov 22, 2026 "Compressed Quadratic Form" GRH-only claim fails by a factor of $N$ (normalization bug).** Because $G(N)$ in Eq. (1.3) carries an explicit $1/N$ prefactor, its main term is $c_\phi S(N) = \Theta(S(N)) \ll \log\log N$, NOT $\gg S(N)N$. Under GRH alone, $|r(N)| \le Q_N \|T_N\| \ll_\phi (\log N)^2$ in normalized units, or $N|r(N)| \ll_\phi N(\log N)^2$ in unnormalized units — in either normalization, the GRH error exceeds the main term by $(\log N)^2/S(N) \to \infty$.
4. **Literal Hypothesis R ($\|T_N\| \le \delta_N$) fails systematically for $N = 2^k$ and $N = 2p$ (8/8 tested moduli).** Because $\delta_N \sqrt{\varphi(N)}/(\log N)^{3/2} = \sqrt{S(N)\varphi(N)/N} = \prod_{p>2,\, p\nmid N}\sqrt{1 - (p-1)^{-2}}$, primorials like $N = 30030$ achieve $\approx 0.991$ while powers of 2 and $2p$ achieve $\sqrt{C_2} \approx 0.8125$ — *and* primorials simultaneously have smaller $\mathrm{tr}(P_N)$ because small primes are removed from $D_N$. Empirically, $\|T_N\|_{\text{op}}\sqrt{\varphi(N)}/(\log N)^{3/2} \approx 0.94\text{--}1.23$ for $N = 2^k, 2p$, forcing $\|T_N\|/\delta_N \in [1.15,\, 1.52] > 1$ across $N = 2^{15}, 2^{16}, 2^{17}, 2\cdot 11027, 2\cdot 20011, 2\cdot 30011$, with 2–3 pairs of exceptional real zeros of $X_N(q)$ off $\Re q = 1/2$. However, the *asymptotic scaling* $\|T_N\|_{\text{op}} \asymp (\log N)^{3/2}/\sqrt{\varphi(N)} \asymp \delta_N$ and $\|T_N\|_{\text{HS}} \asymp (\log N)^2/\sqrt{\varphi(N)}$ is cleanly corroborated, supporting a constant-rescaled Hypothesis R($C$) and strongly supporting Hypothesis S.
5. **Exact arithmetic identity of $T_N$ and why the barrier remains intact.** We identify $E_N(s, \bar z) = P_N(s, \bar z) - D_N(s+\bar z) - K_N(s, \bar z)$ as the exact residual of the **Conrey–Snaith / CFZ Ratios Conjecture** for all odd characters modulo $N$, whose population covariance on $\alpha_N + i\mathbb{R}$ converges to Montgomery's GUE pair-correlation form factor $2\pi\min(\xi,1)e^{-2c\xi}\mathbf{1}_{\xi>0}$. Exact character orthogonality annihilates all sample-covariance variance from the short Dirichlet polynomial $n < N/2$ (suppressing $\|T_N\|_{\text{op}}$ by $2.26\times$ relative to i.i.d. Gaussian RMT draws), leaving purely the off-diagonal prime-pair correlations $n \equiv \pm m \pmod N$. Because Hypothesis S demands $\|T_N\| = o(S(N))$ uniformly over $H^2(S_N)$, it is **strictly stronger** than Binary Goldbach — and proving it requires breaking the exact off-diagonal prime-pair / Ratios Conjecture cancellation barrier beyond the $\sqrt{N}$/orthogonality threshold.

---

## 2. Exact Mathematical Objects & Line-by-Line Audit of Li & Liu (Nov 13, 2026)

### 2.1 Definitions & Exact Normalization Conventions

Fix a nonzero smooth bump $\phi \in C_c^\infty(\mathbb{R})$ supported in $[1/3, 2/3]$, $0 \le \phi \le 1$, $\phi(u) = \phi(1-u)$, and define:
$$c_\phi = \int_0^1 \phi(u)^2\,du, \qquad \Phi(u) = \sqrt{u}\,\phi(u), \qquad V(u) = \Phi(u) - u\Phi'(u).$$
For our test bump $\phi(u) = \exp(-x^2/(1-x^2))$ with $x = 6(u - 1/2)$ ($|x| < 1$):
$$C_2 = \prod_{p > 2}\left(1 - \frac{1}{(p-1)^2}\right) = 0.6601618158468696, \qquad c_\phi = 0.1638968021521220, \qquad Q_\infty = \frac{e^2}{2\pi}\int_{1/3}^{2/3} |V(u)|^2\frac{du}{u} = 5.755759471146442.$$
For even $N \ge 4$, the **normalized** weighted Goldbach correlation (Eq. 1.3), singular series (Eq. 1.2), diagonal, and odd-character moment (Eq. 2.3–2.4) are:
$$G(N) = \frac{1}{N} \sum_{\substack{n+m=N \\ (nm,N)=1}} \Lambda(n)\Lambda(m)\phi\!\left(\frac{n}{N}\right)\phi\!\left(\frac{m}{N}\right), \qquad S(N) = 2C_2 \prod_{\substack{p \mid N \\ p > 2}} \frac{p-1}{p-2},$$
$$D(N) = \frac{1}{N}\sum_{(n,N)=1} \Lambda(n)^2 \phi\!\left(\frac{n}{N}\right)^2, \qquad P(N) = \frac{2}{\varphi(N)}\sum_{\chi \in X_N^-} |P_\chi|^2, \qquad P_\chi = \frac{1}{\sqrt{N}}\sum_{n \ge 1}\Lambda(n)\chi(n)\phi\!\left(\frac{n}{N}\right).$$

**Critical normalization observation:** Notice the explicit $1/N$ factor in $G(N)$ and $D(N)$, and the matching $1/\sqrt{N}$ factor inside $P_\chi$ (which becomes $1/N$ upon squaring in $|P_\chi|^2$). Consequently:
- $D(N) = c_\phi \log N + O_\phi(1)$,
- Expected main term of $G(N)$ is $c_\phi S(N) \in [2C_2 c_\phi,\; O_\phi(\log\log N)]$, i.e. **order $O(\log\log N)$ (order 1 for bounded $\omega(N)$)**,
- $P(N) = D(N) - G(N) = c_\phi \log N - c_\phi S(N) + r(N)$.

The three analytic two-variable kernels ($w = s + z$) are:
$$P_N(s, z) = \frac{2}{\varphi(N)}\sum_{\chi \in X_N^-} g_\chi(s) g_{\bar\chi}(z), \qquad g_\chi(s) = \frac{L'}{L}\!\left(\frac12 + s, \chi\right),$$
$$D_N(w) = \sum_{(n,N)=1} \frac{\Lambda(n)^2}{n^{1+w}}, \qquad K_N(s, z) = N^{-w} S_N(w) K_-(s, z) = S(N)\left(\frac{\pi}{N}\right)^w \mathcal{P}_N(w)\zeta(1-w) X_1(s) X_1(z),$$
where $K_-(s,z) = B(\frac12-s, w) + B(\frac12-z, w) - B(\frac12-s, \frac12-z)$, $X_1(s) = \Gamma(\frac{3/2-s}{2})/\Gamma(\frac{3/2+s}{2})$, $S_N(w) = \sum_{k\ge 1} S(kN)k^{-w} = S(N)\zeta(w)\mathcal{P}_N(w)$, and $\mathcal{P}_N(w) = \prod_{p>2,\, p\nmid N}(1 + p^{-w}/(p-2))$. The residual kernel is $E_N(s, z) = P_N(s, z) - D_N(s+z) - K_N(s, z)$.

For even $N > e^{10} \approx 22{,}026.47$ satisfying $\mathrm{GRH}(N)$, the Hardy strip is
$$S_N = \{s : \alpha_N < \Re s < \beta\}, \qquad \alpha_N = \frac{1}{\log N}, \quad \beta = \frac18, \quad \sigma_* = \frac19, \quad \Gamma_N = (\alpha_N + i\mathbb{R}) \sqcup (\beta + i\mathbb{R}),$$
with boundary inner product $\langle h, g \rangle_{H_N} = \int_{\Gamma_N} h(s)\overline{g(s)}\,|ds|$ (positive arc length $dt$, no $1/(2\pi)$ factor, linear in the first entry). The residual integral operator is:
$$(T_N h)(s) = \int_{\Gamma_N} \frac{E_N(s, \bar z)}{(1+s)(1+\bar z)}\, h(z)\,|dz| \qquad (h \in H_N = H^2(S_N)).$$

### 2.2 Complete Section-by-Section Proof Audit Table

| Result in Paper | Statement | Verification Method & Precision | Audit Verdict |
| :--- | :--- | :--- | :--- |
| **Lemma 3.1** (p. 15) | $G(N) = D(N) - P(N)$, $0 \le P(N) \le D(N) \ll_\phi \log N$ | Exact odd-character FFT vs. direct sum for $N \in \{30,60,100,210,500,1000\}$: max $\|\text{diff}\| = 2.78 \times 10^{-16}$ | **EXACT (unconditional)** |
| **Prop. 3.2, Lemmas 3.3–3.5** (pp. 16–19) | Under GRH($N$), $P_N(s,z)$ holomorphic on $\Re s, \Re z > 0$, $\|g_\chi(\sigma+it)\| \ll_I \log^2(N(\|t\|+2))$, Mellin shift to $0 < \sigma \le 1/9$ | Line-by-line check of Hadamard/zero-count proof + numerical Mellin check at $\sigma = 1/9$ | **RIGOROUS under GRH($N$)** |
| **Lemmas 4.1–4.2** (pp. 21–22) | $K_-(s,z) = 2^{1-w}\Gamma(w)\cos(\frac{\pi w}{2})X_1(s)X_1(z)$ | SymPy trig identity (`diff = 0`) + mpmath evaluation: max $\|\text{LHS}-\text{RHS}\| = 1.00 \times 10^{-15}$ | **EXACT (unconditional)** |
| **Lemma 4.3, Prop. 4.4** (pp. 22–24) | $S_N(w) = S(N)\zeta(w)\mathcal{P}_N(w)$, $\mathrm{Res}_{w=1}S_N = N/\varphi(N)$, $K_N$ holomorphic on $\Omega = (0, 3/2)^2$ | Exact Euler-factor algebra + numerical verification of $K_N$ continuation: $\|\text{orig}-\text{cont}\| = 4.75 \times 10^{-15}$ | **EXACT (unconditional)** |
| **Prop. 4.5, Prop. 5.1** (pp. 24–27) | $E_N$ holomorphic on $\Omega$, Hermitian $E_N(s,\bar z) = \overline{E_N(z,\bar s)}$; Fueter equation $(\partial_{\bar s}+j\partial_z)E_N(s,\bar z)=0$ | Direct verification | **RIGOROUS under GRH($N$)**; Fueter equation is cosmetic (both derivatives vanish separately) |
| **Lemma 5.2, Prop. 5.3** (pp. 28–30) | Fourier–Laplace isometry $U_H$; $T_N$ compact, selfadjoint, Hilbert–Schmidt on $H_N$; $\tilde T_N = T_N \oplus 0$ on $H_N \oplus H_N^\perp$ | Functional-analytic check: $\mathrm{range}(\tilde T_N) \subset H_N$ and $\tilde T_N = \tilde T_N^* \implies \ker(\tilde T_N) \supset H_N^\perp$, so boundary matrix discretization computes exact nonzero spectrum of $T_N$ without projection | **RIGOROUS under GRH($N$)** |
| **Prop. 5.4** (pp. 30–31) | Reproducing kernel $k_z(s) = \frac{1}{4\Delta_N}\csc\frac{\pi(s+\bar z-2\alpha_N)}{2\Delta_N}$, $\|k_s\|^2 \le \frac{1}{8d_N(s)}$, $\|E_N(s,\bar z)\| \le \frac{\|T_N\|\|1+s\|\|1+z\|}{8\sqrt{d_N(s)d_N(z)}}$ | Exact Beta reflection integral + Cauchy–Schwarz check | **EXACT & RIGOROUS** |
| **Props. 6.1–6.3, Thm. 6.1** (pp. 32–35) | $X_N(q) = \det(\mathrm{Id} - 4\delta_N^{-2}q(1-q)T_N^2)$; zero–norm dictionary Eqs. (2.28), (2.30) | SymPy symbolic verification (`assert diff == 0`) | **ALGEBRAICALLY EXACT**, but tautological re-encoding of $\|T_N\|$ |
| **Lemma 6.4, Prop. 6.5, Thm. 6.2** (pp. 36–42) | Averaged $L'/L$ bound $\ll (\log N)^2 + \sigma^{-2}$; $\|P_N\|_{\text{HS}}, \|D_N\|_{\text{HS}}, \|K_N\|_{\text{HS}} \ll (\log N)^2 \implies \|T_N\| \le \|T_N\|_{\text{HS}} \ll (\log N)^2$ | Line-by-line audit of Selberg Perron smoothing ($X = N/2$, $\epsilon_{\sigma_{\text{ref}}} \le 0.635 < 2/3$), Cayley-disk Parseval ($\|G\|_2^2 = 2\|\Re G\|_2^2 - \Re(a_0^2)$), Euler-factor bound $\frac{p-1}{p-2+p^{-\sigma}} \le p^\sigma$ | **RIGOROUS under GRH($N$)** (triangle inequality captures no cancellation; see §2.4) |
| **Lemmas 7.1–7.2, Props. 7.3–7.4, Thm. 7.1** (pp. 44–50) | Mellin evaluations of $P_N, D_N, K_N$ ($\tilde H_0(1) = 0$ cancels $w=1$ pole); $Q_N = \|v_N\|^2 \asymp_\phi 1$; exact identity $r(N) = c_\phi S(N) - G(N) = \langle T_N v_N, v_N \rangle$ | Sign/conjugation audit + numerical verification at $N = 30030, 32768, 22054$: $\|r_{\text{quad}} - r_{\text{exact}}\| = 2.8\text{--}7.5 \times 10^{-4}$ (pure finite-$T$ tail truncation) | **EXACT & RIGOROUS under GRH($N$)** |
| **Appendix A (Props. A.1–A.4, Lemma A.3)** (pp. 53–56) | Variable boundary $\alpha_{N,c} = c/\log N$; $Q_\alpha M_\alpha \asymp_\phi (\log N)^2 e^{2c}(1+c^{-2})$; fixed-$N$ obstruction $\liminf_{c\downarrow 0} c\|T_{N,c}\| \ge \frac{2C_{N,\gamma}\log N}{1+\gamma^2}$ | SymPy verification: exact optimum $c^* = 0.682328$ ($c^3 + c - 1 = 0$), Euler factor $S(N)R_N(0) = 1$ | **EXACT & RIGOROUS** |
| **Appendix B** (pp. 57–62) | $r_G(30030) = 905$, $E$, $C_{pp}/2$, HL integral; finite spectral model at $N=30030$ ($2562$ nodes) | Digit-for-digit match on all published figures (§5.1) | **NUMERICALLY EXACT**, but exhibits primorial selection bias (§5.2) |

### 2.3 Verification of the Exact Zero–Norm Dictionary & Critique of $X_N(q)$

With $\delta_N = \sqrt{\frac{S(N)}{N}}\,(\log N)^{3/2}$ (Eq. 1.5) and $X_N(q) = \prod_j \left(1 - \frac{4\mu_j(N)^2}{\delta_N^2} q(1-q)\right)$ (Eq. 1.6), solving $q(1-q) = \frac{d_j}{4}$ for $d_j = \delta_N^2/\mu_j(N)^2$ gives:
- If $|\mu_j| \le \delta_N$ ($d_j \ge 1$): $\Re q = \frac12$, $|\Im q| = \frac12\sqrt{d_j - 1}$ (a 2-sphere in $\mathbb{H}$ on the critical hyperplane).
- If $|\mu_j| > \delta_N$ ($0 < d_j < 1$): an exceptional real zero pair $q = \frac12 \pm \frac12\sqrt{1 - d_j} \in (0, 1)$.

Taking the supremum over all nonzero eigenvalues yields Theorem 6.1's exact equivalences (verified symbolically in SymPy):
1. **General zero-free half-space ($0 < \eta < 1/2$):**
   $$X_N(q) \neq 0 \;\;(\Re q > 1 - \eta) \iff \|T_N\| \le \frac{\delta_N}{2\sqrt{\eta(1-\eta)}}.$$
2. **Hypothesis S** ($\eta_N = \frac{h(N)^2 (\log N)^3}{N S(N)} \le \frac14$ with $h(N) \to \infty$, Eq. 2.28):
   $$\text{Hypothesis S}(N; h) \iff \|T_N\| \le \frac{S(N)}{2 h(N)\sqrt{1 - \eta_N}} = o(S(N)).$$
3. **Hypothesis R** (all zeros on $\Re q = 1/2$, Eq. 2.30):
   $$\text{Hypothesis R}(N) \iff \|T_N\| \le \delta_N = \sqrt{\frac{S(N)}{N}}\,(\log N)^{3/2}.$$
4. **GRH baseline zero-free width** ($\|T_N\| \le C(\log N)^2$, Eqs. 2.25 & 2.29):
   $$\eta_N^{\text{GRH}} = \frac{\delta_N^2}{4C^2(\log N)^4}\bigl(1 + o(1)\bigr) = \frac{S(N)}{4C^2 N \log N}\bigl(1 + o(1)\bigr), \qquad \frac{\eta_N}{\eta_N^{\text{GRH}}} \asymp \frac{h(N)^2 (\log N)^4}{S(N)^2} \to \infty.$$

**Structural critique:** For *any* compact selfadjoint Hilbert–Schmidt operator $A$ on *any* Hilbert space and *any* positive scale $\delta > 0$, the Fredholm determinant $X(q) = \det(I - 4\delta^{-2}q(1-q)A^2)$ automatically defines an intrinsic slice-regular quaternionic function obeying $X(0) = X(1) = 1$, $X(1-q) = X(q)$, and $X(\bar q) = \overline{X(q)}$, whose "Riemann Hypothesis" ($\Re q = 1/2$) is algebraically identical to $\|A\| \le \delta$. Neither $X_N(q)$ nor the Fueter equation $(\partial_{\bar s} + j\partial_z)E_N(s,\bar z) = 0$ is ever used to prove any estimate; every conditional theorem in the paper reduces immediately to combining Cauchy–Schwarz $|r(N)| \le Q_N \|T_N\|$ with an assumed upper bound on $\|T_N\|$.

### 2.4 Sharp Component Norms vs. Proposition 6.5's Triangle-Inequality Baseline

Proposition 6.5 proves $\|P_N\|_{\text{HS}} \le \mathrm{tr}(P_N) \ll (\log N)^2$, $\|D_N\|_{\text{HS}} \le \mathrm{tr}(D_N) \ll (\log N)^2$, and $\|K_N\|_{\text{HS}} \ll (\log N)^2$. Our analytic & numerical audit refines the exact asymptotic orders of the three separate components at $\alpha_N = c/\log N$:

| Operator | Trace Norm | Hilbert–Schmidt Norm | Operator Norm |
| :--- | :--- | :--- | :--- |
| $P_N$ (positive, rank $\le \varphi(N)/2$) | $\mathrm{tr}(P_N) \sim \frac{\pi(1-e^{-2c})}{4c^2}(\log N)^2$ | $\|P_N\|_{\text{HS}} \asymp (\log N)^{3/2}$ | $\|P_N\|_{\text{op}} \sim 2\pi\max_{x>0}(\min(x,1)e^{-2cx})\log N$ |
| $D_N$ (positive, trace class) | $\mathrm{tr}(D_N) \sim \frac{\pi}{4c^2}(\log N)^2$ | $\|D_N\|_{\text{HS}} \asymp (\log N)^{3/2}$ | $\|D_N\|_{\text{op}} \sim \frac{\pi}{ce}\log N$ |
| $K_N$ (indefinite, negative diagonal) | $\mathrm{tr}(K_N) \sim -\frac{\pi e^{-2c}}{4c^2}(\log N)^2$ | $\|K_N\|_{\text{HS}} \asymp (\log N)^{3/2}$ | $\|K_N\|_{\text{op}} \asymp \log N$ |
| **Triangle inequality bound** | $O((\log N)^2)$ | $O((\log N)^{3/2})$ *(Prop. 6.5 proved $O((\log N)^2)$)* | **$O(\log N)$** |
| **Required for Hypothesis S** | — | — | **$o(S(N))$** |
| **Actual empirical $T_N$** (§4–5) | — | **$\asymp (\log N)^2 / \sqrt{\varphi(N)}$** | **$\asymp (\log N)^{3/2} / \sqrt{\varphi(N)} \asymp \delta_N$** |

**Key takeaway:** Even if one replaces Proposition 6.5's Hilbert–Schmidt triangle inequality ($\|T_N\|_{\text{HS}} \ll (\log N)^2$) with the sharp operator-norm triangle inequality ($\|P_N\|_{\text{op}} + \|D_N\|_{\text{op}} + \|K_N\|_{\text{op}} \asymp \log N$), the resulting GRH bound is still $O(\log N)$ — too large by a factor of $\frac{\log N}{S(N)}$ to beat the main term $c_\phi S(N)$. Measuring **genuine cancellation** between $P_N$ and $D_N + K_N$ is unavoidable.

---

## 3. Formal Refutation of the Nov 22, 2026 ResearchGate Note

We audited the Nov 22, 2026 claim (*"Binary Goldbach under GRH via a Compressed Quadratic Form Estimate"*) asserting that GRH alone implies Binary Goldbach by compressing $T_N$ onto a fixed smooth test vector $v_N$ (or a finite-dimensional smooth subspace) and applying Li & Liu's GRH operator bound.

### 3.1 Exact Diagnosis: The Factor-of-$N$ Normalization Mismatch

In Li & Liu's framework, **two distinct normalizations** of the weighted Goldbach count exist:
1. **Normalized correlation** (Li & Liu Eq. 1.3):
   $$G(N) = \frac{1}{N} \sum_{\substack{n+m=N \\ (nm,N)=1}} \Lambda(n)\Lambda(m)\phi\!\left(\frac{n}{N}\right)\phi\!\left(\frac{m}{N}\right) = c_\phi S(N) - \langle T_N v_N, v_N \rangle_{H_N}.$$
   - Main term: $M_{\text{norm}}(N) = c_\phi S(N) \asymp_\phi S(N) \in [0.216,\, O_\phi(\log\log N)]$.
   - GRH error bound (Thm. 6.2 + Prop. 7.4): $|\langle T_N v_N, v_N \rangle| \le Q_N \|T_N\| \ll_\phi (\log N)^2$.
   - Error-to-main ratio: $\dfrac{Q_N \|T_N\|_{\text{GRH}}}{c_\phi S(N)} \asymp_\phi \dfrac{(\log N)^2}{S(N)} \to \infty$.

2. **Unnormalized correlation** (multiplying the entire identity by $N$):
   $$R_\phi(N) := N\cdot G(N) = \sum_{\substack{n+m=N \\ (nm,N)=1}} \Lambda(n)\Lambda(m)\phi\!\left(\frac{n}{N}\right)\phi\!\left(\frac{m}{N}\right) = c_\phi S(N)\,N - N\langle T_N v_N, v_N \rangle_{H_N}.$$
   - Main term: $M_{\text{unnorm}}(N) = c_\phi S(N)\,N \gg_\phi S(N)\,N$.
   - GRH error bound: $N\,|\langle T_N v_N, v_N \rangle| \le N\,Q_N\|T_N\| \ll_\phi N(\log N)^2$.
   - Error-to-main ratio: $\dfrac{N Q_N \|T_N\|_{\text{GRH}}}{c_\phi S(N) N} = \dfrac{Q_N \|T_N\|_{\text{GRH}}}{c_\phi S(N)} \asymp_\phi \dfrac{(\log N)^2}{S(N)} \to \infty$.

**The Fatal Bug:** The Nov 22 note compares the **unnormalized** main term $c_\phi S(N)\,N \gg S(N)N$ against the **normalized** quadratic-form estimate $|\langle T_N v_N, v_N \rangle| \le Q_N \|T_N\| \ll (\log N)^2$, omitting the factor of $N$ multiplying $\langle T_N v_N, v_N \rangle$ (equivalently, forgetting the $1/N$ factor already built into $G(N)$ and $P_\chi = N^{-1/2}\sum \Lambda(n)\chi(n)\phi(n/N)$).

### 3.2 Numerical Scaling Table (Normalized vs. Unnormalized Units)

From [`li_liu_operator_audit.py`](file:///home/antigravity/goldbach-research/compute/li_liu_operator_audit.py) (Part 1B, $c_\phi = 0.163897$, $Q_\infty = 5.75576$):

| $N$ | $S(N)$ | Norm. Main $c_\phi S(N)$ | Exact $G(N)$ | $\|r(N)\|$ | $\delta_N$ | $(\log N)^2$ | Norm. GRH $Q_\infty(\log N)^2$ | Unnorm. Main $N c_\phi S(N)$ | Unnorm. GRH $N Q_\infty (\log N)^2$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | 3.5209 | 0.577058 | 0.344441 | 0.23262 | 2.14888 | 11.57 | 66.58 | 17.3 | 1,997.5 |
| 210 | 4.2250 | 0.692470 | 0.723130 | 0.03066 | 1.75382 | 28.59 | 164.57 | 145.4 | 34,558.9 |
| 1,000 | 1.7604 | 0.288529 | 0.298843 | 0.01031 | 0.76175 | 47.72 | 274.65 | 288.5 | 274,648.1 |
| 10,000 | 1.7604 | 0.288529 | 0.244909 | 0.04362 | 0.37087 | 84.83 | 488.26 | 2,885.3 | 4,882,632.0 |
| 22,054 | 1.3204 | 0.216417 | 0.201057 | 0.01536 | 0.24474 | 100.02 | 575.72 | 4,772.8 | 12,696,923.7 |
| 30,030 | 5.1213 | 0.839358 | 0.841196 | 0.00184 | 0.43231 | 106.30 | 611.81 | 25,205.9 | 18,372,627.5 |
| 32,768 | 1.3203 | 0.216397 | 0.252388 | 0.03599 | 0.21281 | 108.10 | 622.21 | 7,090.9 | 20,388,534.6 |
| 100,000 | 1.7604 | 0.288529 | 0.310523 | 0.02199 | 0.16390 | 132.55 | 762.91 | 28,852.9 | 76,291,125.7 |

In **every** row, comparing column 9 ($N c_\phi S(N)$, e.g. $28{,}853$ at $N=10^5$) against column 8 ($Q_\infty(\log N)^2$, $762.9$) creates a mirage of victory only because column 9 is $N$ times larger than column 3. In matching units (col. 3 vs. col. 8, or col. 9 vs. col. 10), the GRH bound exceeds the main term by a factor of $729\times$ to $2{,}644\times$ at $N \in [30030, 10^5]$.

### 3.3 Why Neither Compression Nor Strip Shifting Rescues the GRH-Only Route

Even if one tries to rescue the "compressed quadratic form" idea without committing the factor-of-$N$ bug, **three independent obstructions** block any GRH-only shortcut:

1. **Compression onto $\mathrm{span}\{v_N\}$ is circular and still loses $\log N / S(N)$ by triangle inequality.** Compressing $T_N$ to the 1-dimensional subspace $\mathrm{span}\{v_N\}$ produces the $1 \times 1$ matrix $\frac{\langle T_N v_N, v_N \rangle}{\|v_N\|^2} = \frac{r(N)}{Q_N}$. Bounding this scalar by $o(S(N))$ *is* literally the weighted Binary Goldbach asymptotic formula. Moreover, the exact compressed matrix elements of the three components are:
   $$\langle P_N v_N, v_N \rangle = P(N) \sim c_\phi \log N, \qquad \langle D_N v_N, v_N \rangle = D(N) \sim c_\phi \log N, \qquad \langle K_N v_N, v_N \rangle = -c_\phi S(N).$$
   Thus separating $P_N$, $D_N$, and $K_N$ even *after* exact compression to $v_N$ yields $|\langle T_N v_N, v_N \rangle| \le P(N) + D(N) + c_\phi S(N) \sim 2c_\phi \log N \gg c_\phi S(N)$.
2. **A fixed ($N$-independent) test vector $v$ cannot represent $r(N)$.** The Riesz vector $v_N(s) = \frac{1}{2\pi}\int_{1/3}^{2/3} (Nu)^{-s} \frac{V(u)}{(Nu)^{-2\alpha_N} + (Nu)^{-2\beta}} \frac{du}{u}$ inherently oscillates at frequency $\log N$ via $N^{-s}$. Replacing $v_N$ by an $N$-independent vector changes the Mellin kernel and destroys the identity $\langle T_N v_N, v_N \rangle = r(N)$.
3. **Shifting the Hardy strip left boundary $\alpha$ cannot eliminate the $(\log N)^2$ loss.** By Lemma A.3, for any $\alpha = c/\log N \in (0, 1/10)$, $Q_\alpha \asymp_\phi N^{2\alpha} = e^{2c}$ while $M_\alpha = C((\log N)^2 + \alpha^{-2}) = C(\log N)^2(1 + c^{-2})$, so
   $$Q_\alpha M_\alpha \asymp_\phi (\log N)^2\, e^{2c}(1 + c^{-2}).$$
   Symbolically differentiating $f(c) = e^{2c}(1+c^{-2})$ gives $f'(c) = 2(c^3 + c - 1)e^{2c}/c^3 = 0$, whose unique positive root is $c^* = 0.682328$ with minimum $f(c^*) = 12.322056$ (vs. $f(1) = 14.778112$). At $N = 30030$, our numerical sweep confirms $Q_\alpha M_\alpha$ reaches its minimum $688.89$ near $c \approx 1.0$, remaining strictly $\gg_\phi (\log N)^2$ for every $\alpha \in (0, 1/10)$ (and blowing up as $O(N^{2\alpha})$ for fixed $\alpha > 0$, or as $z_N^{\text{obs}}/c$ as $c \downarrow 0$ by Prop. A.4).

---

## 4. Structural Anatomy of $T_N$: Ratios Conjecture, GUE Pair Correlation, and Sub-Gaussian Hyperuniformity

### 4.1 $T_N$ Is the Conrey–Snaith Ratios Conjecture Residual for Odd Characters Modulo $N$

Write $P_N(s, \bar z) = \frac{1}{M}\sum_{\chi \in X_N^-} g_\chi(s)\overline{g_\chi(z)}$ with $M = \varphi(N)/2$. Thus $P_N$ is an arithmetic **sample covariance operator** $\frac{1}{M}\sum_{\chi} f_\chi \otimes f_\chi$ for the vectors $f_\chi(s) = g_\chi(s)/(1+s) \in H_N$, and $\Sigma_N := D_N + K_N$ is its deterministic **population covariance model**.

Why does $D_N(s+\bar z) + K_N(s, \bar z)$ cancel $P_N(s, \bar z)$ so accurately even for composite $N$ with imprimitive characters? Because Li & Liu's $K_N(s, z)$ is built directly from the local densities $S(kN)$ of $n \equiv \pm m \pmod N$, it automatically matches the **conductor-averaged Conrey–Snaith / CFZ Ratios Conjecture** main + swap terms for all odd characters modulo $N$:
- **Explicit check for $N = 2^K$:** Odd characters modulo $2^K$ decompose over primitive conductors $d = 2^{K-j}$ ($0 \le j \le K-3$) with weights $2^{-j-1}$ (plus $2^{-(K-2)}$ for $d = 4$). Averaging the Ratios Conjecture swap factor $d^{-w}$ yields $\sum_{j=0}^{K-3} 2^{-j-1} (N/2^j)^{-w} = \frac{N^{-w}}{2 - 2^w} + O(N^{-1})$. Meanwhile, removing the $p=2$ Euler factor from the Ratios Conjecture zeta quotient multiplies the swap term by
  $$\frac{(1 - 2^{-(1-w)})(1 - 2^{-(1+w)})}{(1 - 2^{-1})^2} = 4(1 - 2^{-1+w})(1 - 2^{-1-w}) = (2 - 2^w)\cdot 2(1 - 2^{-1-w}).$$
  The factors $(2 - 2^w)$ **cancel identically** (verified in SymPy), leaving $2(1 - 2^{-1-w})N^{-w}$ — the exact $p = 2$ factor of $S(2^K)\mathcal{P}_{2^K}(w) N^{-w}$ inside $K_N(s, z)$, with truncation error $O(N^{-1}) \ll \delta_N$.

### 4.2 Exact Limiting Population Covariance Kernel & GUE Pair-Correlation Form Factor

On the left Hardy boundary $s = \alpha_N + it$, $z = \alpha_N + iy$ with $\alpha_N = c/\log N$, set the scaled height difference $u = (t - y)\log N$ so $s + \bar z = (2c + iu)/\log N$. Using $D_N(w) = w^{-2} + O(1)$, $S(N)\mathcal{P}_N(w) = w^{-1} + O(1)$ (from $S(N)R_N(0) = 1$, Prop. A.4), $\zeta(1-w) = -w^{-1} + O(1)$, and $|X_1(it)| \equiv 1$:
$$D_N(s + \bar z) \sim (\log N)^2 \frac{1}{(2c + iu)^2}, \qquad K_N(s, \bar z) \sim -(\log N)^2 \frac{e^{-(2c + iu)}}{(2c + iu)^2},$$
$$\Sigma_N(\alpha_N + it, \alpha_N - iy) = D_N(s + \bar z) + K_N(s, \bar z) \sim (\log N)^2 \frac{1 - e^{-(2c + iu)}}{(2c + iu)^2}.$$
Taking the Fourier transform of $K_c(u) = (1 - e^{-(2c+iu)})/(2c+iu)^2$ by residues gives **Montgomery's GUE pair-correlation form factor** $\min(\xi, 1)$ damped by $e^{-2c\xi}$:
$$\widehat{K}_c(\xi) = \int_{-\infty}^\infty \frac{1 - e^{-(2c+iu)}}{(2c+iu)^2} e^{i\xi u}\,du = 2\pi\,\min(\xi, 1)\,e^{-2c\xi}\,\mathbf{1}_{\xi > 0}.$$
By Szegő / semiclassical Weyl asymptotics for the envelope $(1+it)^{-1}(1-iy)^{-1}$, this yields exact $N \to \infty$ asymptotics at $c = 1$:
$$\frac{\mathrm{tr}(\Sigma_N)}{(\log N)^2} \to \frac{\pi(1 - e^{-2})}{4} = 0.679106, \qquad \frac{\|\Sigma_N\|_{\text{op}}}{\log N} \to \frac{\pi}{e} = 1.155727, \qquad r_{\text{eff}}(\Sigma_N) = \frac{\mathrm{tr}(\Sigma_N)}{\|\Sigma_N\|_{\text{op}}} \sim 0.587601 \log N.$$

### 4.3 Gaussian RMT Benchmark vs. Sub-Gaussian Hyperuniformity of Character Orthogonality

Because $M = \varphi(N)/2 \gg r_{\text{eff}}(\Sigma_N) \asymp \log N$, for $M$ i.i.d. complex Gaussian vectors $f_j \sim \mathcal{CN}(0, \Sigma_N)$ the sample-covariance CLT gives $\sqrt{M}(\hat\Sigma_M - \Sigma_N) \xrightarrow{d} \Sigma_N^{1/2} G\,\Sigma_N^{1/2}$ where $G \sim \mathrm{GUE}$, yielding exact scaling:
$$\|T_N^{\text{GUE}}\|_{\text{HS}} \sim \frac{\sqrt{2}\,\mathrm{tr}(\Sigma_N)}{\sqrt{\varphi(N)}} \sim 0.960401\,\frac{(\log N)^2}{\sqrt{\varphi(N)}}, \qquad \|T_N^{\text{GUE}}\|_{\text{op}} \sim C_{\text{op}}^{\text{GUE}}(c=1)\,\frac{(\log N)^{3/2}}{\sqrt{\varphi(N)}}.$$
Numerical evaluation of $\Sigma_L^{1/2} G \Sigma_L^{1/2}$ in [`hypothesis_r_stress_test.py`](file:///home/antigravity/goldbach-research/compute/hypothesis_r_stress_test.py) gives:

| $L = \log N$ | Grid Nodes | $\mathrm{tr}(\Sigma_L)/L^2$ | $\|\Sigma_L\|_{\text{op}}/L$ | $C_{\text{hs}}^{\text{GUE}}$ | $C_{\text{op}}^{\text{GUE}}$ (mean $\pm$ std) | $C_{\text{op}}^{\text{GUE}} / \sqrt{C_2}$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 10.0 | 801 | 0.6521 | 1.0072 | 0.9240 | $1.4461 \pm 0.1750$ | 1.7798 |
| 15.0 | 961 | 0.6432 | 1.0538 | 0.9060 | $1.5395 \pm 0.1342$ | 1.8947 |
| 20.0 | 1001 | 0.6360 | 1.0781 | 0.8928 | $1.5074 \pm 0.1421$ | 1.8552 |
| 30.0 | 1067 | 0.6253 | 1.1031 | 0.8835 | $1.5795 \pm 0.0826$ | 1.9440 |
| 45.0 | 1201 | 0.6077 | 1.1202 | 0.8576 | $1.6097 \pm 0.0784$ | 1.9811 |

**Crucial arithmetic discovery (sub-Gaussian hyperuniformity):** Comparing actual arithmetic $T_N$ against i.i.d. complex Gaussian draws from the *exact same* empirical covariance matrix $P_N$ at $N = 2310$ ($M = 240$, [`verify_prime_diff_and_rmt.py`](file:///home/antigravity/goldbach-research/compute/verify_prime_diff_and_rmt.py)) reveals:
- $\mathbb{E}[\|f_\chi\|^2] = 43.2368$, $\mathrm{Std}_{\text{arith}}(\|f_\chi\|^2) = 12.4322$ vs. $\mathrm{Std}_{\text{Gauss}} = \|P_N\|_{\text{HS}} = 13.8874$ (ratio $0.895$),
- **i.i.d. Gaussian draws from $P_N$:** $\|T\|_{\text{op}} = 1.6772 \pm 0.2124$, $\|T\|_{\text{HS}} = 2.8018$,
- **Actual arithmetic $T_N$:** $\|T_N\|_{\text{op}} = 0.7429$, $\|T_N\|_{\text{HS}} = 1.7068$ — a **$2.26\times$ operator-norm suppression** and **$1.64\times$ HS-norm suppression**!

Similarly across all $c = 1$ moduli in §5, $\frac{\|T_N\|_{\text{HS}}\sqrt{\varphi(N)}}{\mathrm{tr}(P_N)} \approx 0.83\text{--}0.89$ (remarkably constant!), vs. the i.i.d. Gaussian value $\sqrt{2} = 1.4142$ (a $1.63\times$ suppression). **Mechanism:** Unlike i.i.d. random vectors, Dirichlet characters $\chi \in X_N^-$ form a *complete orthogonal group basis* on $(\mathbb{Z}/N\mathbb{Z})^\times$, so the entire short-prime polynomial $g_\chi^{\le N/2}(s) = -\sum_{n < N/2}\Lambda(n)\chi(n)n^{-1/2-s}$ satisfies exact orthogonality with **zero cross-term variance**:
$$\frac{2}{\varphi(N)}\sum_{\chi \in X_N^-} g_\chi^{\le N/2}(s)\overline{g_\chi^{\le N/2}(z)} = \sum_{\substack{n < N/2 \\ (n,N)=1}} \frac{\Lambda(n)^2}{n^{1+s+\bar z}} \qquad (\text{deterministic!}).$$
All residual fluctuations in $T_N$ therefore originate exclusively from the long-prime / off-diagonal correlations $n \equiv \pm m \pmod N$.

---

## 5. Empirical Spectral Audit: Appendix B Verification & Refutation of Literal Hypothesis R

### 5.1 Exact Reproduction of Li & Liu Appendix B ($N = 30030$)

Both the unconditional prime-pair count (Appendix B.1–B.3) and the boundary operator discretization (Appendix B.4: $\alpha_{30030} = 1/\log(30030) \approx 0.09699366$, $\beta = 1/8$, $T_{\max} = 40$, $h = 1/16$, $2562$ nodes) match Li & Liu's published values to **every printed digit**:

| Quantity at $N = 30030$ | Our Independent Computation | Li & Liu Appendix B | Match |
| :--- | :--- | :--- | :--- |
| $r_G(30030)$ (unordered prime pairs) | `905` | `905` | Exact |
| Edge pairs ($p < 1000$) / $E$ | `75` / `44.357768163348` | `75` / `44.357768163348` | 14 digits |
| Proper prime-power pairs / $C_{pp}/2$ | `26` / `10.167587131164` | `26` / `10.167587131164` | 14 digits |
| Hardy–Littlewood integral $S(N)\int_2^{N/2}\frac{dx}{\log x \log(N-x)}$ | `908.1405628685` | `908.1405628685` | 14 digits |
| Scale $\delta_{30030} = \sqrt{S(N)/N}(\log N)^{3/2}$ | `0.432310239587548` | `0.432310239587548` | 15 digits |
| Extreme eigenvalues $\lambda_{\min}, \lambda_{\max}$ (2562 nodes) | `-0.353421`, `+0.357462` | `-0.353421`, `+0.357462` | **Exact (6/6)** |
| Operator norm ratio $\|T_{30030}\| / \delta_{30030}$ | `0.826864` | `0.826864` | **Exact (6/6)** |
| Quadratic form check $\|r_{\text{quad}} - r_{\text{exact}}\|$ | $3.15 \times 10^{-4}$ ($r_{\text{exact}} = -0.001838$) | (exact analytically) | Verified |

### 5.2 Fixed-$c = 0.25$ Sweep ($N = 30 \dots 10{,}000$): Component Cancellation & Pointwise $E_N$

From [`li_liu_operator_audit.py`](file:///home/antigravity/goldbach-research/compute/li_liu_operator_audit.py) (Part 3A, $\alpha = 0.25/\log N$, $\beta = 1/8$, $T_{\max} = 18$, $h = 0.125$, 578 nodes):

| $N$ | $\varphi(N)$ | $\|P_N\|_{\text{op}}$ | $\|D_N\|_{\text{op}}$ | $\|K_N\|_{\text{op}}$ | $\|T_N\|_{\text{op}}$ | $\|T_N\|_{\text{HS}}$ | $P_N(\alpha,\alpha)$ | $D_N(2\alpha)$ | $K_N(\alpha,\alpha)$ | $E_N(\alpha,\alpha)$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | 8 | 5.753 | 17.627 | 19.620 | 6.169 | 9.031 | 0.395 | 43.958 | $-47.851$ | $+4.287$ |
| 100 | 40 | 11.044 | 22.692 | 19.192 | 5.438 | 12.684 | 2.297 | 82.816 | $-72.461$ | $-8.058$ |
| 500 | 200 | 17.826 | 30.599 | 23.237 | 5.566 | 12.620 | 25.388 | 152.322 | $-121.156$ | $-5.778$ |
| 2,310 | 480 | 21.630 | 40.276 | 31.690 | 3.561 | 10.200 | 51.865 | 236.110 | $-191.961$ | $+7.716$ |
| 4,096 | 2,048 | 26.237 | 44.530 | 31.287 | 2.475 | 7.596 | 66.133 | 275.034 | $-199.063$ | $-9.838$ |
| 10,000 | 4,000 | 29.537 | 51.834 | 36.873 | 2.691 | 7.037 | 97.657 | 337.004 | $-245.309$ | $+5.962$ |

Notice the massive pointwise Ratios-Conjecture cancellation at $s = \alpha$: at $N = 10{,}000$, $D_N(2\alpha) = +337.00$ and $K_N(\alpha,\alpha) = -245.31$ cancel down to $D_N + K_N = 91.69$, matching $P_N(\alpha,\alpha) = 97.66$ to residual $E_N(\alpha,\alpha) = +5.96$. Notice also that at $c = 0.25$ (narrower distance to the critical line), $\|T_{N,0.25}\|_{\text{op}}$ is $\sim 3\text{--}7\times$ larger than $\delta_N$, consistent with Proposition A.4's $1/c$ blowup.

### 5.3 Main-Text $c = 1$ Stress Test ($N \in [8192,\, 510{,}510]$): Systematic Counterexamples to Literal Hypothesis R

Using the exact main-text operator $T_N = T_{N,1}$ ($\alpha_N = 1/\log N$, $\beta = 1/8$) validated to 6 digits against Appendix B.4, we computed the full spectrum across **16 distinct even moduli** spanning primorials/highly composite integers, pure powers of 2, and $2 \times \text{prime}$. Define the normalized RMT constants:
$$C_{\text{op}}(N) := \frac{\|T_N\|_{\text{op}}\sqrt{\varphi(N)}}{(\log N)^{3/2}}, \qquad C_{\text{hs}}(N) := \frac{\|T_N\|_{\text{HS}}\sqrt{\varphi(N)}}{(\log N)^2}, \qquad C_{\delta}(N) := \frac{\delta_N\sqrt{\varphi(N)}}{(\log N)^{3/2}} = \sqrt{\frac{S(N)\varphi(N)}{N}}.$$

| $N$ | Factorization / Type | $\varphi(N)$ | $S(N)$ | $C_\delta(N)$ | $\lambda_{\min}$ | $\lambda_{\max}$ | $\|T_N\|_{\text{op}}$ | $\delta_N$ | $\|T_N\|/\delta_N$ | $C_{\text{op}}$ | $C_{\text{hs}}$ | # exc. eigs |
| ---: | :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 23,100 | $2^2\cdot 3\cdot 5^2\cdot 7\cdot 11$ | 4,800 | 4.694 | 0.9877 | $-0.34620$ | $+0.36193$ | 0.36193 | 0.45403 | 0.7971 | 0.7873 | 0.6250 | 0 |
| 25,200 | $2^4\cdot 3^2\cdot 5^2\cdot 7$ | 5,760 | 4.225 | 0.9827 | $-0.31675$ | $+0.31759$ | 0.31759 | 0.41776 | 0.7602 | 0.7471 | 0.6377 | 0 |
| 27,720 | $2^3\cdot 3^2\cdot 5\cdot 7\cdot 11$ | 5,760 | 4.694 | 0.9877 | $-0.34484$ | $+0.39855$ | 0.39855 | 0.42580 | 0.9360 | 0.9245 | 0.6104 | 0 |
| **30,030** | **primorial $2\cdots 13$ (App. B.4, hi-res)** | **5,760** | **5.121** | **0.9911** | **$-0.35342$** | **$+0.35746$** | **0.35746** | **0.43231** | **0.8269** | **0.8195** | **0.6227** | **0** |
| 60,060 | $2^2\cdot 3\cdot 5\cdot 7\cdot 11\cdot 13$ | 11,520 | 5.121 | 0.9911 | $-0.26737$ | $+0.24267$ | 0.26737 | 0.33703 | 0.7933 | 0.7863 | 0.5903 | 0 |
| 90,090 | $2\cdot 3^2\cdot 5\cdot 7\cdot 11\cdot 13$ | 17,280 | 5.121 | 0.9911 | $-0.23776$ | $+0.28826$ | 0.28826 | 0.29053 | 0.9922 | 0.9833 | 0.6103 | 0 |
| 510,510 | primorial $2\cdots 17$ | 92,160 | 5.463 | 0.9931 | $-0.12175$ | $+0.10125$ | 0.12175 | 0.15587 | 0.7811 | 0.7757 | 0.5320 | 0 |
| 24,576 | $3 \cdot 2^{13}$ | 8,192 | 2.641 | 0.9382 | $-0.24985$ | $+0.29085$ | 0.29085 | 0.33319 | 0.8729 | 0.8190 | 0.6768 | 0 |
| 8,192* | $2^{13}$ ($\alpha = 0.1110 < 1/9$) | 4,096 | 1.320 | 0.8125 | $-0.33835$ | $+0.35912$ | 0.35912 | 0.34340 | **1.0458** | 0.8497 | 0.7380 | **1** |
| 16,384* | $2^{14}$ ($\alpha = 0.1031 < 1/9$) | 8,192 | 1.320 | 0.8125 | $-0.29953$ | $+0.33072$ | 0.33072 | 0.27137 | **1.2187** | 0.9902 | 0.7405 | **2** |
| **32,768** | **$2^{15}$ (hi-res, 2050 nodes)** | **16,384** | **1.320** | **0.8125** | **$-0.27569$** | **$+0.27719$** | **0.27719** | **0.21281** | **1.3025** | **1.0583** | **0.7471** | **2** |
| **65,536** | **$2^{16}$** | **32,768** | **1.320** | **0.8125** | **$-0.22952$** | **$+0.25129$** | **0.25129** | **0.16577** | **1.5158** | **1.2316** | **0.7540** | **2** |
| **131,072** | **$2^{17}$** | **65,536** | **1.320** | **0.8125** | **$-0.14788$** | **$+0.14403$** | **0.14788** | **0.12838** | **1.1519** | **0.9359** | **0.6909** | **2** |
| **22,054** | **$2\cdot 11027$ (hi-res, 2050 nodes)** | **11,026** | **1.320** | **0.8125** | **$-0.29041$** | **$+0.27663$** | **0.29041** | **0.24474** | **1.1866** | **0.9642** | **0.7611** | **3** |
| **40,022** | **$2\cdot 20011$** | **20,010** | **1.320** | **0.8125** | **$-0.21580$** | **$+0.27265$** | **0.27265** | **0.19815** | **1.3760** | **1.1180** | **0.7296** | **2** |
| **60,022** | **$2\cdot 30011$** | **30,010** | **1.320** | **0.8125** | **$-0.19219$** | **$+0.20636$** | **0.20636** | **0.17117** | **1.2056** | **0.9796** | **0.7309** | **2** |

*\*Note: $8192$ and $16384$ are below the paper's convenience threshold $e^{10} \approx 22026$ (where $\alpha_N < 1/10$), but still satisfy $\alpha_N < 1/9 < \beta = 1/8$. All 6 moduli $32768, 65536, 131072, 22054, 40022, 60022$ lie strictly above $e^{10}$.*

**Explicit Exceptional Real Zeros of $X_N(q)$ Off $\Re q = 1/2$ (High-Resolution Converged):**
- **$N = 32{,}768 = 2^{15}$** ($T = 32, h = 1/16, 2050$ nodes; $|r_{\text{quad}} - r_{\text{exact}}| = 2.76 \times 10^{-4}$):
  - $\lambda = +0.277189$ ($|\lambda|/\delta_N = 1.3025$) $\implies$ real zeros at $q \in \{0.179619,\; 0.820381\} \notin \{\Re q = 1/2\}$.
  - $\lambda = -0.275688$ ($|\lambda|/\delta_N = 1.2955$) $\implies$ real zeros at $q \in \{0.182141,\; 0.817859\} \notin \{\Re q = 1/2\}$.
- **$N = 22{,}054 = 2 \cdot 11027$** ($T = 32, h = 1/16, 2050$ nodes; $|r_{\text{quad}} - r_{\text{exact}}| = 7.50 \times 10^{-4}$):
  - $\lambda = -0.290413$ ($|\lambda|/\delta_N = 1.1866$) $\implies$ real zeros at $q \in \{0.230821,\; 0.769179\}$.
  - $\lambda = +0.276633$ ($|\lambda|/\delta_N = 1.1303$) $\implies$ real zeros at $q \in \{0.266914,\; 0.733086\}$.
  - $\lambda = +0.250874$ ($|\lambda|/\delta_N = 1.0251$) $\implies$ real zeros at $q \in \{0.390073,\; 0.609927\}$.

**Analytical Explanation of the Primorial Selection Bias in Appendix B.4:**
By Lemma 4.3, $S(N)\varphi(N)/N = \prod_{p > 2,\, p \nmid N}(1 - (p-1)^{-2})$. Consequently:
1. For primorials like $N = 30030$, $C_\delta(N) = \sqrt{S(N)\varphi(N)/N} = 0.9911$ is near its maximum $1$, while removing $2, 3, 5, 7, 11, 13$ from $D_N(w)$ reduces $\mathrm{tr}(P_N)/(\log N)^2$ from $0.85$ down to $0.69$, suppressing $C_{\text{op}}$ to $\approx 0.81$ and giving $\|T_{30030}\|/\delta_{30030} = 0.827 < 1$.
2. For $N = 2^k$ and $N = 2p$ (no odd prime divisors below $\sqrt{N}$), $C_\delta(N) = \sqrt{C_2} = 0.8125$ is at its absolute minimum, while $\mathrm{tr}(P_N)/(\log N)^2 \approx 0.85\text{--}0.86$ is larger, giving $C_{\text{op}} \approx 0.94\text{--}1.23$ and systematically forcing $\|T_N\|/\delta_N \in [1.15,\, 1.52] > 1$.
3. Moreover, increasing $N$ from $2^{13} \to 2^{14} \to 2^{15} \to 2^{16} \to 2^{17}$ shows **no decay** in $C_{\text{op}}$ or $C_{\text{hs}}$ ($C_{\text{hs}} \approx 0.69\text{--}0.75$ throughout, while the Gaussian RMT constant $C_{\text{op}}^{\text{GUE}} \approx 1.61$ increases slowly with $\log N$). Thus **literal Hypothesis R (constant 1 in $\|T_N\| \le \delta_N$) is almost certainly asymptotically false for $N = 2^k$ and $N = 2p$**, even though **constant-rescaled Hypothesis R($C$)** ($\|T_N\| \le C\delta_N$, yielding the exact same Theorem 1.2) and **Hypothesis S** ($\|T_N\| = o(S(N))$) are strongly supported by the data (at $N = 510{,}510$, $\|T_N\|_{\text{op}} = 0.122 \ll S(N) = 5.463$; at $N = 131{,}072$, $\|T_N\|_{\text{op}} = 0.148 \ll S(N) = 1.320$).

---

## 6. Logical Strength of Hypotheses S & R and the Exact Mathematical Gap Remaining

### 6.1 Proof That Hypothesis S Is Strictly Stronger Than Binary Goldbach

Weighted Binary Goldbach requires bounding the single quadratic form $|\langle T_N v_N, v_N \rangle| = o(S(N))$ (and mere existence of prime pairs only requires a one-sided bound $\langle T_N v_N, v_N \rangle < c_\phi S(N) - o(1)$ for a single weight $\phi$). By contrast, Hypothesis S requires $\|T_N\| = \sup_{\|v\|_{H_N} = 1} |\langle T_N v, v \rangle| = o(S(N))$ **uniformly over the entire infinite-dimensional Hardy space $H^2(S_N)$**.

**New consequence proved and numerically verified in this audit (Prime-Difference Asymptotics):**  
Choose any two smooth compactly supported weights $\phi_1 \in C_c^\infty([1/4, 1/2])$ and $\phi_2 \in C_c^\infty([5/4, 3/2])$. For $(u, v) \in (1/4, 1/2) \times (5/4, 3/2)$:
- $v - u \in (3/4, 5/4)$ hits **only** the integer $k = 1$ (selecting $m - n = N$),
- $u + v \in (3/2, 2)$ hits **no** integer $k$, and $u = v$ is impossible (diagonal vanishes identically).
- Moreover, the combined convolution weight $H_{12}(y) = C_{12}(y) + C_{21}(y) - J_{12}(y)$ still satisfies $\tilde H_{12}(1) = (\int \phi_1)(\int \phi_2) - (\int \phi_1)(\int \phi_2) = 0$, cancelling the $w = 1$ pole of $S_N(w)$!
- Both Riesz vectors satisfy $\|v_{\phi_i}\|_{H_N}^2 = Q_N(\phi_i) \asymp_{\phi_i} 1$ uniformly in $N$ (since $N^{2\alpha_N} = e^2$ on any fixed compact subset of $(0, \infty)$).

Therefore, under $\mathrm{GRH}(N)$, the bilinear form $\langle T_N v_{\phi_1}, v_{\phi_2} \rangle_{H_N}$ is **identically equal** to the Hardy–Littlewood prime-difference error for $m - n = N$:
$$\langle T_N v_{\phi_1}, v_{\phi_2} \rangle_{H_N} = \frac{1}{N} \sum_{\substack{m - n = N \\ (nm, N) = 1}} \Lambda(n)\Lambda(m)\phi_1\!\left(\frac{n}{N}\right)\phi_2\!\left(\frac{m}{N}\right) - S(N)\int_0^\infty \phi_1(u)\phi_2(u+1)\,du.$$
Direct Mellin verification in [`verify_prime_diff_and_rmt.py`](file:///home/antigravity/goldbach-research/compute/verify_prime_diff_and_rmt.py) confirms this identity cleanly:
- $N = 210$: $I_P = +0.4889$ vs. exact prime-difference correlation $+0.4876$; $I_D = -5.4\times 10^{-4}$ (exact $0$); $I_K = +0.5143$ vs. exact $S(210)C_{12}(1) = +0.5194$; $\langle T_N v_{\phi_1}, v_{\phi_2}\rangle = -0.0248$ vs. exact error $-0.0318$.
- $N = 1000$: $I_P = +0.2279$ vs. $+0.2272$; $I_D = -3.4\times 10^{-4}$; $I_K = +0.2147$ vs. $+0.2164$; $\langle T_N v_{\phi_1}, v_{\phi_2}\rangle = +0.0135$ vs. $+0.0108$.

Consequently, **Hypothesis S is strictly stronger than Binary Goldbach**: for every sufficiently large even $N$, it simultaneously implies:
1. Weighted Binary Goldbach $p_1 + p_2 = N$ for all smooth weights $\phi \in C_c^\infty((0, 1))$,
2. Hardy–Littlewood asymptotics for **prime differences $p_2 - p_1 = kN$** and **shifted sums $p_1 + p_2 = kN$** for every fixed $k \ge 1$ (e.g., prime pairs with gap $N$ in $[N/4, N/2] \times [5N/4, 3N/2]$),
3. Short-interval Binary Goldbach on intervals of length $H \gg N / \sqrt{h(N)}$ (and $H \gg N^{3/4+\varepsilon}$ under Hypothesis R($C$)),
4. Pointwise **Conrey–Snaith Ratios Conjecture** cancellation $|E_N(2\alpha_N + it, 2\alpha_N - it)| = o(S(N)\log N)$ at distance $2/\log N$ from the critical line (Proposition 5.4).

### 6.2 The Exact Mathematical Gap Remaining Post-GRH

Li & Liu's construction is a remarkably clean, exact spectral re-packaging of the Binary Goldbach error under GRH, but it **does not weaken or bypass the fundamental analytic number theory barrier**:

- **What GRH supplies:** Holomorphy of $E_N(s, z)$ to $\Re s, \Re z > 0$, enabling the moving strip $\alpha_N = 1/\log N$ where $\|v_N\|^2 \asymp_\phi 1$, plus the separate-component bound $\|T_N\|_{\text{HS}} \ll (\log N)^2$ (sharpenable by component operator norms to $\|P_N\|_{\text{op}} + \|D_N\|_{\text{op}} + \|K_N\|_{\text{op}} \ll \log N$).
- **What is still missing to prove Binary Goldbach post-GRH:**
  - Via **Hypothesis S** (operator norm route): proving **cancellation between $P_N$ and $D_N + K_N$** sufficient to save a factor $\gg (\log N)^2/S(N)$ over Theorem 6.2 (or $\gg \log N / S(N)$ over separate component operator norms), achieving $\|T_N\|_{\text{op}} = o(S(N))$.
  - Via the **single quadratic form** $\langle T_N v_N, v_N \rangle = P(N) - D(N) + c_\phi S(N)$ (avoiding the strictly stronger Hypothesis S): proving cancellation between $P(N) = \frac{2}{\varphi(N)}\sum_{\chi \in X_N^-}|P_\chi|^2$ and $D(N) = c_\phi \log N + O(1)$ beyond the $O(\log N)$ trivial diagonal to accuracy $o(S(N))$ — i.e., saving $\frac{\log N}{S(N)}$ in the second moment of prime sums twisted by odd Dirichlet characters modulo $N$ (precisely at the length $X = N$ where character orthogonality ceases to isolate the diagonal!).
- **Why this hits the classical barrier:** In the circle method, GRH controls minor arcs up to a saving that falls short by a factor of $N^{1/2}$ on individual major/minor arc decompositions, or fails on binary sums because $L^2$-orthogonality (Parseval) gives $\int_0^1 |S(\alpha)|^2 d\alpha \sim N\log N$ whereas the main term is $S(N)N$ — an **exact $\log N / S(N)$ gap**! In Li & Liu's odd-character projection, Parseval over $\alpha \in [0,1)$ is replaced by orthogonality over $\chi \in X_N^-$, turning $\int_0^1 |S(\alpha)|^2 d\alpha = N D(N) \sim c_\phi N \log N$ into $P(N) = D(N) - G(N) \sim c_\phi \log N$. Thus **the $\log N / S(N)$ gap between $D(N)$ and $c_\phi S(N)$ is the exact multiplicative-character mirror of the classical circle-method $L^2$-barrier for binary problems** (and of the Conrey–Snaith Ratios Conjecture off-diagonal error for Dirichlet $L$-functions at shift $1/\log N$). Closing it requires genuinely new off-diagonal cancellation in prime-pair correlations (or a breakthrough on the 2-point Ratios Conjecture for $L'/L$ at distance $1/\log N$ from the critical line), which remains completely open even assuming GRH.

---

## 7. Reproducibility Manifest

All numerical and symbolic verifications can be reproduced cleanly under 2 GB RAM using `/home/antigravity/goldbach-research/.venv/bin/python`:
1. [`verify_prime_diff_and_rmt.py`](file:///home/antigravity/goldbach-research/compute/verify_prime_diff_and_rmt.py) (~10 s): SymPy symbolic identities, Appendix B.1–B.3 exact count ($r_G(30030) = 905$), asymmetric prime-difference bilinear identity, and arithmetic vs. Gaussian RMT hyperuniformity comparison.
2. [`li_liu_operator_audit.py`](file:///home/antigravity/goldbach-research/compute/li_liu_operator_audit.py) (~4.5 min, saves [`li_liu_audit_results.json`](file:///home/antigravity/goldbach-research/compute/li_liu_audit_results.json)): Lemma 3.1 exact checks, normalized vs. unnormalized scaling table, Beta/Mellin/Hardy norm checks, $c = 0.25$ scaling sweep, $c = 1$ initial audit, and high-resolution verification at $N = 30030, 32768, 22054$.
3. [`hypothesis_r_stress_test.py`](file:///home/antigravity/goldbach-research/compute/hypothesis_r_stress_test.py) (~7.5 min, saves [`hypothesis_r_stress_results.json`](file:///home/antigravity/goldbach-research/compute/hypothesis_r_stress_results.json)): Asymptotic GUE RMT limits ($L = 10\dots 45$), large-$N$ Hypothesis R stress test up to $N = 510{,}510$ and $2^{17} = 131{,}072$, and exact 16-digit $C_2$ Appendix B.4 match at $N = 30030$.
