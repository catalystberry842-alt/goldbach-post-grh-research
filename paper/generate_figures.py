#!/usr/bin/env python3
"""
Generate 4 publication-grade vector PDF + 300 DPI PNG figures directly from the
verified Goldbach research JSON datasets in /home/antigravity/goldbach-research/compute/.

Outputs in /home/antigravity/goldbach-research/paper/figures/:
  1. fig1_hypothesis_r_counterexamples.{pdf,png}
  2. fig2_vaughan_operator_hierarchy.{pdf,png}
  3. fig3_l2_maynard_tao_phase.{pdf,png}
  4. fig4_voronoi_and_kloosterman_wall.{pdf,png}
"""

import json
import math
import pathlib
import numpy as np
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

BASE_DIR = pathlib.Path("/home/antigravity/goldbach-research")
COMPUTE_DIR = BASE_DIR / "compute"
FIG_DIR = BASE_DIR / "paper" / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

# Publication-grade Matplotlib styling (Computer Modern math + clean serif)
plt.rcParams.update({
    "font.family": "serif",
    "font.serif": ["DejaVu Serif", "Times New Roman", "Computer Modern Roman"],
    "mathtext.fontset": "cm",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.5,
    "xtick.labelsize": 8.5,
    "ytick.labelsize": 8.5,
    "legend.fontsize": 7.8,
    "legend.frameon": True,
    "legend.framealpha": 0.95,
    "legend.edgecolor": "#cccccc",
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "grid.linewidth": 0.6,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.08,
})

# Colorblind-safe Okabe-Ito / Science palette
C_BLUE = "#0072B2"
C_RED = "#D55E00"
C_CRIMSON = "#B22222"
C_GREEN = "#009E73"
C_ORANGE = "#E69F00"
C_PURPLE = "#882255"
C_CYAN = "#56B4E9"
C_SLATE = "#4A5568"
C_GRAY = "#718096"


def save_fig(fig, stem: str):
    pdf_path = FIG_DIR / f"{stem}.pdf"
    png_path = FIG_DIR / f"{stem}.png"
    fig.savefig(pdf_path, format="pdf")
    fig.savefig(png_path, format="png", dpi=300)
    plt.close(fig)
    print(f"[OK] Saved {pdf_path.name} ({pdf_path.stat().st_size/1024:.1f} KB) "
          f"and {png_path.name} ({png_path.stat().st_size/1024:.1f} KB)")


def load_json(name: str):
    with open(COMPUTE_DIR / name, "r") as f:
        return json.load(f)


# =============================================================================
# FIGURE 1: Hypothesis R Counterexamples, Zeros of X_N(q), and Primorial Bias
# =============================================================================
def make_fig1():
    d_audit = load_json("li_liu_audit_results.json")
    d_stress = load_json("hypothesis_r_stress_results.json")

    C2_exact = d_stress["C2_exact"]

    by_N = {}
    for r in d_audit["res_c1"]:
        by_N[r["N"]] = dict(r)
    for r in d_stress["largeN_rows"]:
        by_N[r["N"]] = dict(r)
    for r in d_audit["res_hires"]:
        by_N[r["N"]] = dict(r)
    ab4 = d_stress["app_b4_exact"]
    by_N[30030].update({
        "op_T": ab4["op_T"],
        "delta_N": ab4["delta_N"],
        "ratio_op_delta": ab4["ratio_op_delta"],
        "eig_min": ab4["eig_min"],
        "eig_max": ab4["eig_max"],
    })

    assert abs(by_N[30030]["ratio_op_delta"] - 0.826864) < 1e-5
    assert abs(by_N[32768]["ratio_op_delta"] - 1.30252) < 1e-4
    assert abs(by_N[65536]["ratio_op_delta"] - 1.51583) < 1e-4

    # Verified sub-e^{10} 2^k moduli from Track A Table 5.3 (alpha_N < 1/9)
    for r in [
        {"N": 8192, "phi_N": 4096, "S_N": 2 * C2_exact, "op_T": 0.35912,
         "delta_N": 0.34340, "ratio_op_delta": 1.04578},
        {"N": 16384, "phi_N": 8192, "S_N": 2 * C2_exact, "op_T": 0.33072,
         "delta_N": 0.27137, "ratio_op_delta": 1.21870},
    ]:
        by_N[r["N"]] = r

    primorial_Ns = [23100, 25200, 27720, 30030, 60060, 90090, 510510]
    intermed_Ns = [24576]
    pow2_Ns = [8192, 16384, 32768, 65536, 131072]
    twop_Ns = [22054, 40022, 60022]

    fig = plt.figure(figsize=(13.0, 5.5))
    gs = gridspec.GridSpec(2, 2, width_ratios=[1.40, 1.0], height_ratios=[1.05, 1.0],
                           wspace=0.28, hspace=0.40)

    # --- Panel (A): ||T_N||_op / delta_N across all 16 moduli ---
    axA = fig.add_subplot(gs[:, 0])
    axA.axhspan(1.0, 1.72, color=C_CRIMSON, alpha=0.065, zorder=0)
    axA.axhline(1.0, color=C_CRIMSON, linestyle="--", linewidth=1.6, zorder=2,
                label=r"Literal Hypothesis R ($\|T_N\|_{\mathrm{op}} = \delta_N$)")
    axA.axvline(math.exp(10), color=C_GRAY, linestyle=":", linewidth=1.1, zorder=1)
    axA.text(math.exp(10) * 0.91, 0.675, r"$N = e^{10}$", color=C_SLATE,
             fontsize=7.8, ha="right", va="bottom", rotation=90)

    def plot_group(Ns, color, marker, label, size=56, connect=False, zorder=4):
        xs = [n for n in Ns]
        ys = [by_N[n]["ratio_op_delta"] for n in Ns]
        if connect:
            axA.plot(xs, ys, color=color, linewidth=1.15, alpha=0.55, zorder=zorder - 1)
        axA.scatter(xs, ys, c=color, marker=marker, s=size, edgecolor="white",
                    linewidth=0.7, label=label, zorder=zorder)

    plot_group(primorial_Ns, C_BLUE, "o", r"Primorial / HC ($0/7 > 1$)", size=60)
    plot_group(intermed_Ns, C_GRAY, "D", r"$3 \cdot 2^{13} = 24{,}576$", size=50)
    plot_group(pow2_Ns, C_RED, "s", r"$2^{13}\text{--}2^{17}$ ($5/5 > 1$)", size=58, connect=True)
    plot_group(twop_Ns, C_PURPLE, "^", r"$2p$ moduli ($3/3 > 1$)", size=66, connect=True)

    # Highlight Appendix B.4 (30030) with star
    axA.scatter([30030], [by_N[30030]["ratio_op_delta"]], c=C_BLUE, marker="*",
                s=210, edgecolor="black", linewidth=0.75, zorder=6)

    annots = [
        (30030, by_N[30030]["ratio_op_delta"], "30,030\n(App. B.4: 0.827)", (12, -32), C_BLUE),
        (510510, by_N[510510]["ratio_op_delta"], "510,510\n(0.781)", (-42, -26), C_BLUE),
        (90090, by_N[90090]["ratio_op_delta"], "90,090 (0.992)", (10, -14), C_BLUE),
        (8192, by_N[8192]["ratio_op_delta"], r"$2^{13*}$ (1.046)", (9, 7), C_RED),
        (16384, by_N[16384]["ratio_op_delta"], r"$2^{14*}$ (1.219)", (-44, 15), C_RED),
        (32768, by_N[32768]["ratio_op_delta"], r"$2^{15}$ (1.303)", (-58, 13), C_RED),
        (65536, by_N[65536]["ratio_op_delta"], r"$2^{16}$ (1.516)", (-64, 5), C_RED),
        (131072, by_N[131072]["ratio_op_delta"], r"$2^{17}$ (1.152)", (10, 6), C_RED),
        (22054, by_N[22054]["ratio_op_delta"], r"$2\cdot 11027$ (1.187)", (-42, -26), C_PURPLE),
        (40022, by_N[40022]["ratio_op_delta"], r"$2\cdot 20011$ (1.376)", (10, 5), C_PURPLE),
        (60022, by_N[60022]["ratio_op_delta"], r"$2\cdot 30011$ (1.206)", (6, -24), C_PURPLE),
    ]
    for x, y, txt, (dx, dy), col in annots:
        axA.annotate(
            txt, xy=(x, y), xytext=(dx, dy), textcoords="offset points",
            fontsize=7.3, color=col, fontweight="bold",
            arrowprops=dict(arrowstyle="-", color=col, lw=0.65, alpha=0.75),
            zorder=7,
        )

    axA.text(7600, 1.66, "8/8 violations on $2^k$ & $2p$\n(real zeros off $\\Re q = 1/2$)",
             color=C_CRIMSON, fontsize=8.0, fontweight="bold", va="top")

    axA.set_xscale("log")
    axA.set_xlim(6500, 820000)
    axA.set_ylim(0.65, 1.71)
    axA.set_xlabel(r"Even modulus $N$ (log scale; $*$ denotes $N < e^{10}$ with $\alpha_N < 1/9$)")
    axA.set_ylabel(r"Normalized spectral norm $\|T_N\|_{\mathrm{op}} / \delta_N$")
    axA.set_title(r"(A) Counterexamples to Literal Hypothesis R ($\alpha_N = 1/\log N$)")
    axA.legend(loc="upper right", fontsize=7.35)

    # --- Panel (B): Complex q-plane zeros of X_N(q) for converged hi-res moduli ---
    axB = fig.add_subplot(gs[0, 1])
    axB.axvline(0.5, color=C_SLATE, linestyle="--", linewidth=1.15, alpha=0.8)
    axB.axhline(0.0, color=C_GRAY, linestyle="-", linewidth=0.7, alpha=0.6)

    for r in d_audit["res_hires"]:
        N = r["N"]
        delta = r["delta_N"]
        re_pts, im_pts = [], []
        for mu in r["top_eigs"]:
            d_j = (delta / mu) ** 2
            if d_j >= 1.0:
                im = 0.5 * math.sqrt(d_j - 1.0)
                if im <= 1.2:
                    re_pts.extend([0.5, 0.5])
                    im_pts.extend([im, -im])
            else:
                shift = 0.5 * math.sqrt(1.0 - d_j)
                re_pts.extend([0.5 - shift, 0.5 + shift])
                y_jit = 0.0 if N == 32768 else 0.045
                im_pts.extend([y_jit, y_jit])
        if N == 30030:
            axB.scatter(re_pts, im_pts, facecolors="none", edgecolors=C_BLUE,
                        marker="o", s=58, linewidth=1.35, label=r"$30{,}030$ (all on $\Re q=\frac{1}{2}$)", zorder=6)
        elif N == 32768:
            axB.scatter(re_pts, im_pts, c=C_RED, marker="s", s=34, alpha=0.92,
                        edgecolor="white", linewidth=0.45, label=r"$2^{15}$ (2 real pairs off line)", zorder=5)
        elif N == 22054:
            axB.scatter(re_pts, im_pts, c=C_PURPLE, marker="^", s=40, alpha=0.92,
                        edgecolor="white", linewidth=0.45, label=r"$2\cdot 11027$ (3 real pairs off line)", zorder=5)

    axB.annotate(r"$2^{15}$: $q \approx 0.180, 0.182$", xy=(0.181, 0.0),
                 xytext=(0.02, -0.78), fontsize=7.2, color=C_RED, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_RED, lw=0.85))
    axB.annotate(r"$2\cdot 11027$: $q \approx 0.769, 0.733, 0.610$", xy=(0.769, 0.045),
                 xytext=(0.54, -0.82), fontsize=7.0, color=C_PURPLE, fontweight="bold",
                 arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=0.85))

    axB.set_xlim(-0.02, 1.02)
    axB.set_ylim(-1.10, 1.32)
    axB.set_xlabel(r"$\Re q$")
    axB.set_ylabel(r"$\Im q$ (slice $\mathbb{C} \subset \mathbb{H}$)")
    axB.set_title(r"(B) Zeros of $X_N(q)$ Off $\Re q = 1/2$ (High-Res)")
    axB.legend(loc="upper left", fontsize=6.6, ncol=1)

    # --- Panel (C): Primorial Selection Bias C_op(N) vs C_delta(N) ---
    axC = fig.add_subplot(gs[1, 1])
    x_diag = np.linspace(0.785, 1.015, 100)
    axC.plot(x_diag, x_diag, color=C_CRIMSON, linestyle="--", linewidth=1.35)
    axC.fill_between(x_diag, x_diag, 1.32, color=C_CRIMSON, alpha=0.065)

    def plot_bias_group(Ns, col, mkr):
        c_deltas, c_ops = [], []
        for n in Ns:
            r = by_N[n]
            c_d = math.sqrt(r["S_N"] * r["phi_N"] / n)
            c_o = r["op_T"] * math.sqrt(r["phi_N"]) / (math.log(n) ** 1.5)
            c_deltas.append(c_d)
            c_ops.append(c_o)
        axC.scatter(c_deltas, c_ops, c=col, marker=mkr, s=48, edgecolor="white",
                    linewidth=0.6, zorder=5)

    plot_bias_group(primorial_Ns, C_BLUE, "o")
    plot_bias_group(intermed_Ns, C_GRAY, "D")
    plot_bias_group(pow2_Ns, C_RED, "s")
    plot_bias_group(twop_Ns, C_PURPLE, "^")

    axC.axvline(math.sqrt(C2_exact), color=C_RED, linestyle=":", linewidth=0.95, alpha=0.75)
    axC.text(math.sqrt(C2_exact) + 0.004, 0.705, r"$\sqrt{C_2} \approx 0.8125$",
             color=C_RED, fontsize=7.4, fontweight="bold")
    axC.text(0.966, 0.705, "Primorials\n($C_\\delta \\approx 0.99$)",
             color=C_BLUE, fontsize=7.2, ha="right", fontweight="bold")
    axC.text(0.840, 1.18, r"Fails Hyp. R ($C_{\mathrm{op}} > C_\delta$)",
             color=C_CRIMSON, fontsize=7.5, fontweight="bold")
    axC.text(0.892, 0.835, "Passes", color=C_BLUE, fontsize=7.5, fontweight="bold")

    axC.set_xlim(0.79, 1.015)
    axC.set_ylim(0.68, 1.31)
    axC.set_xlabel(r"Primorial scale factor $C_\delta(N) = \sqrt{S(N)\varphi(N)/N}$")
    axC.set_ylabel(r"$C_{\mathrm{op}}(N) = \frac{\|T_N\|_{\mathrm{op}}\sqrt{\varphi(N)}}{(\log N)^{3/2}}$")
    axC.set_title(r"(C) Primorial Selection Bias Mechanism")

    save_fig(fig, "fig1_hypothesis_r_counterexamples")


# =============================================================================
# FIGURE 2: Vaughan Operator Hierarchy & 3x3 Block Bottleneck
# =============================================================================
def make_fig2():
    d2 = load_json("cand2_vaughan_operator_results.json")
    exp1 = d2["exp1_short_long"]
    exp2 = d2["exp2_vaughan"]

    Ns = [r["N"] for r in exp1]
    logNs = [math.log(n) for n in Ns]
    D_norm = [r["D"]["op"] / math.log(r["N"]) for r in exp1]
    DK_norm = [r["D_plus_K"]["op"] / math.log(r["N"]) for r in exp1]
    K_norm = [r["K"]["op"] / math.log(r["N"]) for r in exp1]
    T_op = [r["T"]["op"] for r in exp1]
    delta_N = [r["delta_N"] for r in exp1]

    assert Ns == [1000, 4096, 16384, 30030, 32768, 65536]
    assert abs(D_norm[-1] - 1.3650) < 1e-3
    assert abs(K_norm[-1] - 0.2647) < 1e-3

    rec65 = [r for r in exp2 if r["N"] == 65536][0]
    cfg_bv = [c for c in rec65["configs"] if c["label"] == "BV-Smooth (1/3, 1/3)"][0]
    assert abs(cfg_bv["T_CC"]["op"] - 10.0162) < 1e-3
    assert abs(cfg_bv["T_BC"]["op"] - 26.2681) < 1e-3

    fig = plt.figure(figsize=(14.2, 4.7))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.16, 0.94, 1.14], wspace=0.36)

    # --- Panel (A): Operator Norm Scaling Across N ---
    axA = fig.add_subplot(gs[0, 0])
    axA.plot(logNs, D_norm, color=C_BLUE, marker="o", linewidth=1.8, markersize=6,
             label=r"$\|D_N\|_{\mathrm{op}} / \log N$ (Thm. 1A: $O(1)$)")
    axA.plot(logNs, DK_norm, color=C_CYAN, marker="D", linestyle="--", linewidth=1.5, markersize=5.2,
             label=r"$\|D_N + K_N\|_{\mathrm{op}} / \log N$ (bounds $-\lambda_{\min}$)")
    axA.plot(logNs, K_norm, color=C_GREEN, marker="^", linewidth=1.8, markersize=6,
             label=r"$\|K_N\|_{\mathrm{op}} / \log N$ (Thm. 1B: $O(1)$)")
    axA.plot(logNs, T_op, color=C_RED, marker="s", linewidth=1.8, markersize=5.8,
             label=r"Actual $\|T_N\|_{\mathrm{op}}$ (decays $\asymp \delta_N$)")
    axA.plot(logNs, delta_N, color=C_SLATE, linestyle=":", linewidth=1.25,
             label=r"Scale $\delta_N = \sqrt{S(N)/N}(\log N)^{3/2}$")
    axA.axhline(math.pi / math.e, color=C_BLUE, linestyle=":", linewidth=1.05, alpha=0.7)
    axA.text(11.35, math.pi / math.e + 0.03, r"Left-line limit $\pi/e \approx 1.156$",
             color=C_BLUE, fontsize=7.2, ha="right")

    axA_top = axA.twiny()
    axA_top.set_xlim(6.6, 11.45)
    axA_top.set_xticks([math.log(n) for n in [1000, 4096, 16384, 32768, 65536]])
    axA_top.set_xticklabels([r"$10^3$", r"$2^{12}$", r"$2^{14}$", r"$2^{15}$", r"$2^{16}$"], fontsize=7.6)
    axA_top.spines["top"].set_visible(True)
    axA_top.spines["top"].set_color("#888888")
    axA_top.spines["right"].set_visible(False)

    axA.set_xlim(6.6, 11.45)
    axA.set_ylim(0.0, 1.72)
    axA.set_xlabel(r"$\log N$")
    axA.set_ylabel(r"Normalized operator norm")
    axA.set_title(r"(A) Sharp $O(\log N)$ Component Scaling (Thms. 1–2)", pad=14)
    axA.legend(loc="center right", bbox_to_anchor=(0.99, 0.49), fontsize=7.0)

    # --- Panel (B): 3x3 Barban-Vehov Vaughan Block Provable GRH Exponent Heatmap ---
    axB = fig.add_subplot(gs[0, 1])
    exp_mat = np.array([
        [0.0, 1.0, 1.5],
        [1.0, 1.0, 1.5],
        [1.5, 1.5, 2.0],
    ])
    p_vals = [
        [cfg_bv["P_AA"]["op"], cfg_bv["P_AB"]["op"] / 2.0, cfg_bv["P_AC"]["op"] / 2.0],
        [cfg_bv["P_AB"]["op"] / 2.0, cfg_bv["P_BB"]["op"], cfg_bv["P_BC"]["op"] / 2.0],
        [cfg_bv["P_AC"]["op"] / 2.0, cfg_bv["P_BC"]["op"] / 2.0, cfg_bv["P_CC"]["op"]],
    ]
    cell_labels = [
        [r"$T^{AA}\!\equiv\!0$" + f"\n(uncond.)\n" + r"$\|P\|$" + f"={p_vals[0][0]:.2f}",
         r"$O(\log N)$" + f"\n(uncond.)\n" + f"{p_vals[0][1]:.2f}",
         r"$O(\log^{3/2}\!N)$" + f"\n(GRH CS)\n" + f"{p_vals[0][2]:.3f}"],
        [r"$O(\log N)$" + f"\n(uncond.)\n" + f"{p_vals[1][0]:.2f}",
         r"$O(\log N)$" + f"\n(uncond.)\n" + f"{p_vals[1][1]:.2f}",
         r"$O(\log^{3/2}\!N)$" + f"\n(GRH CS)\n" + f"{p_vals[1][2]:.2f}"],
        [r"$O(\log^{3/2}\!N)$" + f"\n(GRH CS)\n" + f"{p_vals[2][0]:.3f}",
         r"$O(\log^{3/2}\!N)$" + f"\n(GRH CS)\n" + f"{p_vals[2][1]:.2f}",
         r"$\mathbf{O(\log^2\!N)}$" + "\nSOLE WALL\n" + f"{p_vals[2][2]:.2f}"],
    ]

    cmap = mpl.colors.ListedColormap(["#E6F4EA", "#CFE8F7", "#FDE8C8", "#F4B6B6"])
    bounds = [-0.25, 0.5, 1.25, 1.75, 2.25]
    norm = mpl.colors.BoundaryNorm(bounds, cmap.N)
    axB.imshow(exp_mat, cmap=cmap, norm=norm, aspect="equal")
    axB.grid(False)

    for i in range(3):
        for j in range(3):
            is_wall = (i == 2 and j == 2)
            axB.text(j, i, cell_labels[i][j], ha="center", va="center",
                     fontsize=7.3 if not is_wall else 7.6,
                     color=C_CRIMSON if is_wall else "#1A202C",
                     fontweight="bold" if is_wall else "normal")
    rect = mpl.patches.Rectangle((1.52, 1.52), 0.96, 0.96, fill=False,
                                 edgecolor=C_CRIMSON, linewidth=2.2, zorder=5)
    axB.add_patch(rect)
    for k in [0.5, 1.5]:
        axB.axhline(k, color="white", linewidth=1.8)
        axB.axvline(k, color="white", linewidth=1.8)

    axB.set_xticks([0, 1, 2])
    axB.set_yticks([0, 1, 2])
    axB.set_xticklabels([r"$A_U$" + "\n(Short)", r"$B_{U,V}$" + "\n(Type I)", r"$C_{U,V}$" + "\n(Type II)"], fontsize=8.0)
    axB.set_yticklabels([r"$A_U$", r"$B_{U,V}$", r"$C_{U,V}$"], fontsize=8.5)
    axB.spines["top"].set_visible(False)
    axB.spines["right"].set_visible(False)
    axB.set_title(r"(B) $3\times 3$ BV-Vaughan GRH Matrix", pad=14)

    # --- Panel (C): Three-Way Swap Split at N = 65536 (BV-Smooth 1/3, 1/3) ---
    axC = fig.add_subplot(gs[0, 2])
    names = [
        r"$T_N^{AA}$",
        r"$T_N^{AB}$",
        r"$T_N^{AC}$",
        r"Full $T_N$",
        r"$T_N^{CC}$",
        r"$T_N^{BB}\!-\!K_N$",
        r"$T_N^{BC}$",
    ]
    vals = [
        max(cfg_bv["T_AA"]["op"], 1e-15),
        cfg_bv["T_AB"]["op"],
        cfg_bv["T_AC"]["op"],
        rec65["T_op"],
        cfg_bv["T_CC"]["op"],
        cfg_bv["T_BB_withK"]["op"],
        cfg_bv["T_BC"]["op"],
    ]
    cols = [C_GREEN, C_BLUE, C_BLUE, C_SLATE, C_CRIMSON, C_ORANGE, C_PURPLE]

    y_pos = np.arange(len(names))
    bars = axC.barh(y_pos, vals, color=cols, alpha=0.88, edgecolor="white", height=0.62)

    for idx, (bar, v) in enumerate(zip(bars, vals)):
        if idx == 0:
            axC.text(0.45, idx, r"$1.4\times 10^{-15}$ (exact $0$)", va="center", ha="left",
                     fontsize=7.3, color=C_GREEN, fontweight="bold")
        elif idx == 3:
            axC.text(v + 0.45, idx, f"{v:.3f} (total residual)", va="center", ha="left",
                     fontsize=7.4, color=C_SLATE, fontweight="bold")
        elif idx in (1, 2):
            axC.text(v + 0.45, idx, f"{v:.3f} (no swap)", va="center", ha="left",
                     fontsize=7.2, color=C_BLUE)
        else:
            tr_txt = {
                4: f"{v:.2f}  (tr={cfg_bv['T_CC']['tr']:+.1f})",
                5: f"{v:.2f}  (tr noK={cfg_bv['T_BB_noK']['tr']:+.1f})",
                6: f"{v:.2f}  (tr={cfg_bv['T_BC']['tr']:+.1f})",
            }[idx]
            axC.text(v + 0.45, idx, tr_txt, va="center", ha="left", fontsize=7.2,
                     color=cols[idx], fontweight="bold")

    tr_sum = cfg_bv["T_BB_noK"]["tr"] + cfg_bv["T_CC"]["tr"] + cfg_bv["T_BC"]["tr"]
    axC.text(
        15.0, 1.08,
        "Three-way swap balance:\n"
        r"$\mathrm{tr}(T^{BB,\mathrm{noK}} + T^{CC} + T^{BC})$" + "\n"
        f"$= {cfg_bv['T_BB_noK']['tr']:.1f} {cfg_bv['T_CC']['tr']:.1f} + {cfg_bv['T_BC']['tr']:.1f}$\n"
        f"$= {tr_sum:.2f} \\approx \\mathrm{{tr}}(K_N) = -20.85$",
        fontsize=7.1, color="#1A202C",
        bbox=dict(boxstyle="round,pad=0.36", facecolor="#FFFBF0", edgecolor=C_ORANGE, lw=0.9),
    )

    axC.set_yticks(y_pos)
    axC.set_yticklabels(names, fontsize=8.3)
    axC.set_xlim(0, 42.5)
    axC.set_xlabel(r"Operator norm $\|\cdot\|_{\mathrm{op}}$ at $N = 65{,}536$")
    axC.set_title(r"(C) Three-Way $\Theta(\log N)$ Swap Split ($U\!=\!V\!=\!40$)", pad=14)

    save_fig(fig, "fig2_vaughan_operator_hierarchy")


# =============================================================================
# FIGURE 3: L^2 Positivity 1D vs 2D Maynard-Tao Collapse & Bilinear Phase Transition
# =============================================================================
def make_fig3():
    d3 = load_json("cand3_l2_positivity_results.json")
    N_grid = d3["metadata"]["N_grid"]
    Ns_str = [str(n) for n in N_grid]
    M2_exact = d3["part_1b_weighted"]["M2_exact"]
    assert abs(M2_exact - 1.385933276) < 1e-6

    def extract_series(section, key_match, val_key):
        out = []
        for ns in Ns_str:
            rows = section[ns]
            matched = [r for r in rows if all(abs(r[k] - v) < 1e-3 if isinstance(v, float) else r[k] == v for k, v in key_match.items())]
            assert len(matched) == 1
            out.append(matched[0][val_key])
        return out

    rho_sel_13 = extract_series(d3["part_1a_selberg_gy"]["selberg_sweep"], {"theta": 1/3}, "rho")
    rho_sel_12 = extract_series(d3["part_1a_selberg_gy"]["selberg_sweep"], {"theta": 0.5}, "rho")
    rho_1d_rough = extract_series(d3["part_1b_weighted"]["1d_rough"], {"alpha": 1/3}, "rho_cw")
    rho_1d_sel2 = extract_series(d3["part_1b_weighted"]["1d_selberg_sq"], {"theta": 1/3}, "rho_cw")
    rho_2d_mt_14 = extract_series(d3["part_1b_weighted"]["2d_maynard_tao"], {"family": "mt_opt", "Theta_tot": 0.25}, "rho_v_palin")
    rho_2d_mt_12 = extract_series(d3["part_1b_weighted"]["2d_maynard_tao"], {"family": "mt_opt", "Theta_tot": 0.5}, "rho_v_palin")
    rho_2d_rough = extract_series(d3["part_1b_weighted"]["2d_rough"], {"alpha": 1/3}, "rho")

    assert abs(rho_2d_mt_12[-1] - 1.2465) < 1e-3
    assert abs(rho_2d_rough[-1] - 0.4891) < 1e-3

    c1_unsc = [d3["part_1c_bilinear_vaughan"]["model_C1_rough_semiprime"][ns]["beta_crit_unscaled"] for ns in Ns_str]
    c1_opt = [d3["part_1c_bilinear_vaughan"]["model_C1_rough_semiprime"][ns]["beta_crit_opt_scalar"] for ns in Ns_str]
    v13_unsc = [d3["part_1c_bilinear_vaughan"]["model_C3_vaughan_gamma_1_3"][ns]["beta_crit_unscaled"] for ns in Ns_str]
    v14_unsc = [d3["part_1c_bilinear_vaughan"]["model_C3_vaughan_gamma_1_4"][ns]["beta_crit_unscaled"] for ns in Ns_str]
    ss_check = d3["part_1c_bilinear_vaughan"]["singular_series_check"]

    fig, (axA, axB) = plt.subplots(1, 2, figsize=(13.0, 5.1))
    plt.subplots_adjust(wspace=0.26)

    # --- Panel (A): Goldbach Positivity Ratio rho(A; N) ---
    axA.axhspan(0.0, 1.0, color=C_GREEN, alpha=0.08, zorder=0)
    axA.axhline(1.0, color=C_CRIMSON, linestyle="--", linewidth=1.6, zorder=2)
    axA.text(1120, 0.90, r"Certifies $N = p+q$ ($\rho < 1$)", color=C_GREEN,
             fontsize=7.8, fontweight="bold", va="top")

    axA.plot(N_grid, rho_sel_13, color=C_SLATE, linestyle="--", marker="v", lw=1.5, ms=5.5,
             label=r"Unweighted Selberg $\Lambda_{N^{1/3}}$ ($\sim O(\log N)$)")
    axA.plot(N_grid, rho_1d_sel2, color=C_PURPLE, linestyle="--", marker="s", lw=1.5, ms=5.2,
             label=r"1D Selberg $\lambda^2$ ($\theta=\frac{1}{3}$, $\sim O(\log N)$)")
    axA.plot(N_grid, rho_sel_12, color=C_BLUE, linestyle="-.", marker="o", lw=1.5, ms=5.2,
             label=r"Unweighted Selberg $\Lambda_{N^{1/2}}$ ($\sim O(\log N)$)")
    axA.plot(N_grid, rho_1d_rough, color=C_CYAN, linestyle="-.", marker="^", lw=1.6, ms=5.8,
             label=r"1D $N^{1/3}$-rough weight ($\sim O(\log N)$)")

    axA.plot(N_grid, rho_2d_mt_14, color=C_ORANGE, linestyle="-", marker="D", lw=2.1, ms=6.0,
             label=r"2D Maynard–Tao ($\vartheta=\frac{1}{2}$ GRH/BV $\to 4.772$)")
    axA.plot(N_grid, rho_2d_mt_12, color=C_RED, linestyle="-", marker="o", lw=2.2, ms=6.2,
             label=r"2D Maynard–Tao ($\vartheta=1$ Full EH $\to 1.886$)")
    axA.plot(N_grid, rho_2d_rough, color=C_GREEN, linestyle="-", marker="*", lw=2.2, ms=9.0,
             label=r"2D $N^{1/3}$-rough parity-hard ($\to \log 2 = 0.693$)")

    # Asymptotic reference lines with zero overlap
    y_grh = 4.0 / (0.5 * M2_exact) - 1.0
    y_eh = 4.0 / M2_exact - 1.0
    y_r2d = math.log(2.0)
    axA.axhline(y_grh, color=C_ORANGE, linestyle=":", linewidth=1.15, alpha=0.85)
    axA.text(122000, y_grh + 0.08, r"GRH/BV limit $4.772$", color=C_ORANGE,
             fontsize=7.3, ha="right", fontweight="bold")
    axA.axhline(y_eh, color=C_RED, linestyle=":", linewidth=1.15, alpha=0.85)
    axA.text(122000, y_eh - 0.14, r"Full EH limit $1.886$ ($M_2\!=\!1.386$)", color=C_RED,
             fontsize=7.2, ha="right", va="top", fontweight="bold",
             bbox=dict(boxstyle="square,pad=0.12", facecolor="white", edgecolor="none", alpha=0.85))
    axA.axhline(y_r2d, color=C_GREEN, linestyle=":", linewidth=1.15, alpha=0.85)
    axA.text(122000, y_r2d + 0.06, r"2D rough limit $\log 2 \approx 0.693$", color=C_GREEN,
             fontsize=7.2, ha="right", fontweight="bold")

    axA.set_xscale("log")
    axA.set_xlim(800, 150000)
    axA.set_ylim(0.0, 5.25)
    axA.set_xlabel(r"Even integer $N$ (log scale, $S(N) = 1.7604$)")
    axA.set_ylabel(r"Goldbach Positivity Ratio $\rho(A; N) = E_A(N)/M_A(N)$")
    axA.set_title(r"(A) 1D Divergence vs. 2D Maynard–Tao $O(1)$ Collapse")
    axA.legend(loc="upper left", fontsize=7.0)

    # --- Panel (B): Bilinear Semiprime-Subtraction & Vaughan Phase Transition ---
    axB.axhline(0.5, color=C_CRIMSON, linestyle="--", linewidth=1.55, zorder=2,
                label=r"Balanced Type II wall $\beta = 1/2$")
    N_dense = np.geomspace(900, 140000, 200)
    S_std = d3["baselines"]["100000"]["S_N"]
    axB.plot(N_dense, 0.5 - S_std / (4.0 * np.log(N_dense)), color="black",
             linestyle="-.", linewidth=1.5,
             label=r"Thm. 4.1 asymptote $\frac{1}{2} - \frac{S(N)}{4\log N}$")

    axB.plot(N_grid, v14_unsc, color=C_CRIMSON, marker="s", lw=2.0, ms=6.0,
             label=r"Vaughan ($\gamma=\frac{1}{4}$) $\beta_{\mathrm{crit}}^{\mathrm{unsc}}$")
    axB.plot(N_grid, v13_unsc, color=C_ORANGE, marker="D", lw=2.0, ms=5.6,
             label=r"Vaughan ($\gamma=\frac{1}{3}$) $\beta_{\mathrm{crit}}^{\mathrm{unsc}}$")
    axB.plot(N_grid, c1_unsc, color=C_BLUE, marker="o", lw=1.9, ms=5.8,
             label=r"Model C1 ($N^{1/3}$-rough $-$ semi)")
    axB.plot(N_grid, c1_opt, color=C_GREEN, marker="^", lw=1.8, ms=6.0,
             label=r"Model C1 optimal scalar $c^*$")

    axB.annotate(f"0.4463", xy=(100000, v14_unsc[-1]), xytext=(-36, 9),
                 textcoords="offset points", fontsize=7.4, color=C_CRIMSON, fontweight="bold")
    axB.annotate(f"0.4222", xy=(100000, c1_unsc[-1]), xytext=(-36, -13),
                 textcoords="offset points", fontsize=7.4, color=C_BLUE, fontweight="bold")
    axB.annotate(f"0.4068", xy=(100000, c1_opt[-1]), xytext=(-36, -14),
                 textcoords="offset points", fontsize=7.4, color=C_GREEN, fontweight="bold")

    # Compact S(N) sensitivity box placed cleanly in open top-left region above asymptote
    ss_lines = [r"$S(N)$ shift at $N \approx 10^5$ (C1 opt):"]
    for item in ss_check:
        short_lbl = ("Poor $2p$" if "poor" in item["label"].lower()
                     else "Rich $99{,}990$" if "rich" in item["label"].lower()
                     else "Std $10^5$")
        ss_lines.append(f"{short_lbl} ($S={item['S_N']:.2f}$): ${item['beta_crit_C1_opt']:.4f}$")
    axB.text(
        950, 0.494, "\n".join(ss_lines), fontsize=6.9, color="#1A202C", va="top",
        bbox=dict(boxstyle="round,pad=0.30", facecolor="#F7FAFC", edgecolor=C_SLATE, lw=0.8),
    )

    axB.set_xscale("log")
    axB.set_xlim(800, 150000)
    axB.set_ylim(0.285, 0.528)
    axB.set_xlabel(r"Even integer $N$ (log scale)")
    axB.set_ylabel(r"Critical semiprime / Type II exponent $\beta_{\mathrm{crit}}(N)$")
    axB.set_title(r"(B) Bilinear Phase Transition $\beta_{\mathrm{crit}}(N) \to \frac{1}{2}^-$")
    axB.legend(loc="lower right", fontsize=7.0)

    save_fig(fig, "fig3_l2_maynard_tao_phase")


# =============================================================================
# FIGURE 4: 354x Missing Voronoi Wall, 2,355x Kloosterman Gap & L_{1/3}/N_{1/3}
# =============================================================================
def compute_exact_L13_band_198k_200k(expected_stats):
    N_MAX = 200000
    spf = np.arange(N_MAX + 1, dtype=np.int32)
    for i in range(2, int(N_MAX ** 0.5) + 1):
        if spf[i] == i:
            spf[i * i :: i] = np.minimum(spf[i * i :: i], i)
    is_prime = (spf == np.arange(N_MAX + 1))
    is_prime[0] = is_prime[1] = False
    primes = np.nonzero(is_prime)[0]

    lam = np.ones(N_MAX + 1, dtype=np.int8)
    for n in range(2, N_MAX + 1):
        lam[n] = -lam[n // spf[n]]

    ratios = []
    for N in range(198000, 200001, 2):
        z = int(N ** (1.0 / 3.0))
        while (z + 1) ** 3 <= N:
            z += 1
        while z ** 3 > N:
            z -= 1
        p_sub = primes[primes < N]
        m = N - p_sub
        mask = (m >= 2) & (spf[m] > z)
        m_rough = m[mask]
        ratios.append(int(np.sum(lam[m_rough])) / int(m_rough.size))
    arr = np.array(ratios, dtype=np.float64)
    assert len(arr) == 1001
    assert abs(float(arr.mean()) - expected_stats["mean"]) < 1e-10
    assert abs(float(arr.min()) - expected_stats["min"]) < 1e-10
    assert abs(float(arr.max()) - expected_stats["max"]) < 1e-10
    return arr


def make_fig4():
    d4 = load_json("round3_gl2_parity_results.json")

    vwall = d4["bottleneck2"]["voronoi_wall"]
    v_Ns = [r["N"] for r in vwall]
    seq_keys = ["balanced_TypeII", "primes_Lambda", "full_TypeII", "smooth_divisor_d"]
    v_series = {
        k: [r["moduli"]["q_0.35_sqrtN"]["sequences"][k]["voronoi_ratio_rms_over_l2"] for r in vwall]
        for k in seq_keys
    }
    gap_100k = v_series["balanced_TypeII"][-1] / v_series["smooth_divisor_d"][-1]
    assert abs(gap_100k - 354.22) < 1.0

    kaudit = [r for r in d4["bottleneck2"]["kloosterman_and_dispersion"] if r["N"] == 100000][0]["kloosterman_audit"]
    deltas = [r["delta"] for r in kaudit]
    Hs = [r["H_dual"] for r in kaudit]
    k_actual = [r["rms_Sigma_actual"] for r in kaudit]
    k_ideal = [r["ideal_sqrt_H"] for r in kaudit]
    k_gl2 = [r["Kuznetsov_GL2_GRH_scale_K_sqrtH"] for r in kaudit]
    k_weil = [r["mean_Weil_bound"] for r in kaudit]
    assert abs(k_actual[-1] - 1.3498) < 1e-3
    assert abs(k_gl2[-1] - 3178.05) < 0.2
    assert abs(k_weil[-1] - 4758.29) < 0.2

    scan_stats = d4["bottleneck1"]["scan_198k_200k"]["L13_over_N13_stats"]
    ratios_198_200 = compute_exact_L13_band_198k_200k(scan_stats)
    asymp_L13 = d4["metadata"]["constants"]["asymp_L13_over_N13"]

    fig = plt.figure(figsize=(14.2, 4.8))
    gs = gridspec.GridSpec(1, 3, width_ratios=[1.08, 1.14, 1.04], wspace=0.29)

    # --- Panel (A): 354x Missing Voronoi Wall ---
    axA = fig.add_subplot(gs[0, 0])
    axA.plot(v_Ns, v_series["balanced_TypeII"], color=C_RED, marker="s", lw=2.1, ms=6.2,
             label=r"Balanced Type II $c_{\mathrm{bal}} W$")
    axA.plot(v_Ns, v_series["primes_Lambda"], color=C_ORANGE, marker="o", lw=1.9, ms=5.8,
             label=r"Primes $\Lambda W$ ($\to 1/\sqrt{2}$)")
    axA.plot(v_Ns, v_series["full_TypeII"], color=C_PURPLE, marker="^", linestyle="--", lw=1.7, ms=5.8,
             label=r"Full Vaughan Type II $c W$")
    axA.plot(v_Ns, v_series["smooth_divisor_d"], color=C_BLUE, marker="D", lw=2.2, ms=6.0,
             label=r"Smooth automorphic $d(n) W$")

    axA.axhline(1.0 / math.sqrt(2.0), color=C_ORANGE, linestyle=":", lw=1.05, alpha=0.8)
    axA.text(24000, 0.64, r"BDH limit $1/\sqrt{2}$", color=C_ORANGE, fontsize=7.1,
             ha="center", va="top", fontweight="bold")

    axA.annotate(
        "", xy=(100000, v_series["balanced_TypeII"][-1]),
        xytext=(100000, v_series["smooth_divisor_d"][-1]),
        arrowprops=dict(arrowstyle="<->", color=C_CRIMSON, lw=1.8),
    )
    axA.text(
        82000, 0.044, f"{gap_100k:.0f}$\\times$\nMissing\nVoronoi\nWall\n($q=109$)",
        color=C_CRIMSON, fontsize=7.8, fontweight="bold", ha="right", va="center",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF5F5", edgecolor=C_CRIMSON, lw=0.85),
    )

    axA.set_xscale("log")
    axA.set_yscale("log")
    axA.set_xlim(1500, 155000)
    axA.set_ylim(1.2e-3, 2.2)
    axA.set_xlabel(r"$N$ (log scale; prime $q \approx 0.35\sqrt{N}$)")
    axA.set_ylabel(r"Coprime Fourier RMS $|S^{\mathrm{osc}}(a/q)| / \|f\|_2$")
    axA.set_title(r"(A) The $354\times$ Missing Voronoi Wall")
    axA.legend(loc="lower left", fontsize=7.05)

    # --- Panel (B): 2,355x Bilinear Kloosterman Spectral Gap (N = 100,000) ---
    axB = fig.add_subplot(gs[0, 1])
    x = np.arange(len(deltas))
    w = 0.19
    b1 = axB.bar(x - 1.5 * w, k_actual, width=w, color=C_GREEN, edgecolor="white",
                 label=r"Actual RMS $|\Sigma|$")
    b2 = axB.bar(x - 0.5 * w, k_ideal, width=w, color=C_CYAN, edgecolor="white",
                 label=r"Ideal family $\sqrt{H}$")
    b3 = axB.bar(x + 0.5 * w, k_gl2, width=w, color=C_RED, edgecolor="white",
                 label=r"Kuznetsov + Ram + Selb + GL(2)-GRH ($K\sqrt{H}$)")
    b4 = axB.bar(x + 1.5 * w, k_weil, width=w, color=C_SLATE, edgecolor="white",
                 label=r"Pointwise Weil bound")

    for bars, fmt in [(b1, "{:.2f}"), (b2, "{:.1f}"), (b3, "{:,.0f}"), (b4, "{:,.0f}")]:
        for bar in bars:
            h = bar.get_height()
            axB.text(bar.get_x() + bar.get_width() / 2.0, h * 1.15, fmt.format(h),
                     ha="center", va="bottom", fontsize=6.6)

    axB.annotate(
        r"$\mathbf{2{,}355\times}$ GL(2)-GRH gap" + "\n" + r"($N^{1/4}$ loss in $|\mathcal{E}|$)",
        xy=(2 - 1.5 * w, k_actual[-1] * 1.75), xytext=(0.95, 36.0),
        fontsize=7.3, color=C_CRIMSON, fontweight="bold", ha="center",
        bbox=dict(boxstyle="round,pad=0.26", facecolor="#FFF5F5", edgecolor=C_CRIMSON, lw=0.85),
        arrowprops=dict(arrowstyle="->", color=C_CRIMSON, lw=1.25, connectionstyle="arc3,rad=0.18"),
    )

    axB.set_yscale("log")
    axB.set_ylim(0.5, 95000)
    axB.set_xticks(x)
    axB.set_xticklabels([f"$\\delta={d:.2f}$\n($H={h}$)" for d, h in zip(deltas, Hs)], fontsize=8.0)
    axB.set_xlabel(r"Dispersion modulus exponent $\delta$ ($D = N^\delta$ at $N=10^5$)")
    axB.set_ylabel(r"Kloosterman sum magnitude $|\Sigma|$ (log scale)")
    axB.set_title(r"(B) $2{,}355\times$ Bilinear Kloosterman Spectral Gap")
    axB.legend(loc="upper left", fontsize=6.75)

    # --- Panel (C): L_{1/3}(N) / N_{1/3}(N) Distribution on [198k, 200k] ---
    axC = fig.add_subplot(gs[0, 2])
    axC.hist(ratios_198_200, bins=26, color=C_BLUE, alpha=0.82, edgecolor="white", linewidth=0.6,
             label=r"All 1,001 even $N \in [198\mathrm{k}, 200\mathrm{k}]$")
    axC.axvline(scan_stats["mean"], color="#003F6B", linestyle="-", lw=1.6,
                label=f"Mean = ${scan_stats['mean']:.4f}$ ($\\sigma={scan_stats['std']:.4f}$)")
    axC.axvline(asymp_L13, color=C_ORANGE, linestyle="-.", lw=1.7,
                label=r"Asymp. $\frac{\log 2 - 1}{1 + \log 2} = -0.1812$")
    axC.axvline(0.0, color=C_CRIMSON, linestyle="--", lw=1.5,
                label=r"Parity wall $\mathcal{L}_{1/3} = 0$")

    axC.text(
        -0.245, 134,
        "1,001 / 1,001 strictly $< 0$\n"
        f"Range: $[{scan_stats['min']:.4f},\\; {scan_stats['max']:.4f}]$\n"
        r"$>18\sigma$ below $0$",
        fontsize=7.2, color="#003F6B", fontweight="bold", ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#EBF8FF", edgecolor=C_BLUE, lw=0.8),
    )
    axC.text(
        -0.245, 86,
        "Neutralized twist\n($C_\\lambda \\equiv 0, R_{\\mathrm{prime}}=0$):\n"
        r"$\mathcal{L}_{1/3}/\mathcal{N}_{1/3} = +1.000\;\longrightarrow$",
        fontsize=7.1, color=C_CRIMSON, fontweight="bold", ha="left", va="center",
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FFF5F5", edgecolor=C_CRIMSON, lw=0.8),
    )

    axC.set_xlim(-0.39, 0.14)
    axC.set_ylim(0, 162)
    axC.set_xlabel(r"Rough-band parity signature $\mathcal{L}_{1/3}(N) / \mathcal{N}_{1/3}(N)$")
    axC.set_ylabel("Count of even integers $N$")
    axC.set_title(r"(C) $\mathcal{L}_{1/3}/\mathcal{N}_{1/3}$ on $[198\mathrm{k}, 200\mathrm{k}]$ (100% $< 0$)")
    axC.legend(loc="lower right", fontsize=6.65)

    save_fig(fig, "fig4_voronoi_and_kloosterman_wall")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    print("[ALL 4 FIGURES GENERATED AND VERIFIED]")
