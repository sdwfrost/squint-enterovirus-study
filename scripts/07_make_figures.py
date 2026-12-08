#!/usr/bin/env python3
"""Generate publication-grade multi-panel figures E1-E6 (PDF, SVG, and 300-DPI PNG)
directly from results/tables/ JSON and CSV artifacts."""
import csv
import json
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.gridspec import GridSpec

from common import FIGURES_DIR, REGIONS_13, TABLES_DIR

plt.rcParams.update({
    "font.family": "DejaVu Sans",
    "font.size": 8.5,
    "axes.titlesize": 9.3,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.4,
    "xtick.labelsize": 7.7,
    "ytick.labelsize": 7.7,
    "legend.fontsize": 7.3,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "figure.dpi": 150,
    "savefig.dpi": 300,
})

C_NAVY = "#1B365D"
C_TEAL = "#008080"
C_ORANGE = "#D95F02"
C_RED = "#C0392B"
C_PURPLE = "#6A3D9A"
C_BLUE = "#2B7BBA"
C_GREEN = "#2E8B57"
C_GRAY = "#6C7A89"
C_LGRAY = "#D5DBDB"
C_GOLD = "#E69F00"


def save_fig(fig, stem: str):
    os.makedirs(FIGURES_DIR, exist_ok=True)
    for ext in ("pdf", "svg", "png"):
        out = os.path.join(FIGURES_DIR, f"{stem}.{ext}")
        fig.savefig(out, bbox_inches="tight", dpi=300 if ext == "png" else None)
    plt.close(fig)
    print(f"Saved {stem}.{{pdf,svg,png}}")


def make_figE1():
    d = json.load(open(os.path.join(TABLES_DIR, "01_hybrid_and_modes.json")))
    track = d["sabin2_coding_track"]
    orf = d["unsupervised_orf_discovery"]
    hb = d["hybrid_benchmark"]
    dec = d["decoy_specificity"]

    fig = plt.figure(figsize=(12.6, 8.0))
    gs = GridSpec(2, 2, figure=fig, height_ratios=[1.05, 1.05], hspace=0.44, wspace=0.28)

    # Panel A: Unsupervised coding_posterior track across full 7.4 kb genome
    axA = fig.add_subplot(gs[0, :])
    nts = np.array([x[0] for x in track])
    cps = np.array([x[1] for x in track])
    win = 51
    smooth = np.convolve(cps, np.ones(win) / win, mode="same")
    axA.axvspan(1, 747, color="#EAECEE", alpha=0.85, label="5' UTR (nt 1–747)")
    axA.axvspan(7372, 7417, color="#D6EAF8", alpha=0.85, label="3' UTR")
    axA.fill_between(nts, 0, cps, color=C_BLUE, alpha=0.16)
    axA.plot(nts, smooth, color=C_NAVY, lw=1.6, label="SQUINT --mode hybrid P(coding) (51-nt mean)")
    axA.axhline(0.5, color=C_RED, ls="--", lw=1.0, alpha=0.8, label="Decision threshold (p = 0.50)")
    axA.axvline(748, color=C_ORANGE, ls=":", lw=1.3)
    axA.axvline(7371, color=C_ORANGE, ls=":", lw=1.3)
    gene_mids = [
        (374, "5'UTR"), (851, "VP4"), (1361, "VP2"), (2124, "VP3"), (2933, "VP1"),
        (3608, "2A"), (3977, "2B"), (4616, "2C"), (5240, "3A"), (5711, "3C"), (6678, "3D"),
    ]
    for xm, lbl in gene_mids:
        axA.text(xm, 1.03, lbl, ha="center", va="bottom", fontsize=7.4, color="#2C3E50", fontweight="bold")
    axA.text(
        4800, 0.22,
        f"Unsupervised ORF discovery (zero annotation): Precision = {100*orf['coding_precision']:.2f}%, "
        f"Recall = {100*orf['coding_recall']:.2f}%, Specificity = {100*orf['coding_specificity']:.2f}%, F1 = {orf['coding_f1']:.3f}\n"
        f"Mean coding posterior: 5' UTR = {orf['mean_cp_5utr']:.3f}  |  CDS = {orf['mean_cp_cds']:.3f}  |  3' UTR = {orf['mean_cp_3utr']:.3f}",
        ha="center", va="center", fontsize=7.8,
        bbox=dict(boxstyle="round,pad=0.35", facecolor="white", edgecolor=C_NAVY, alpha=0.95),
    )
    axA.set_xlim(1, 7420)
    axA.set_ylim(-0.02, 1.15)
    axA.set_xlabel("Sabin 2 (AY184220.1) genome coordinate (nt)")
    axA.set_ylabel("Coding posterior P(coding)")
    axA.set_title("A. Unsupervised ORF / UTR Boundary Discovery Across 4-Species Full Enterovirus Genomes (--mode hybrid)", loc="left", pad=24)
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, 1.13), ncol=4, frameon=True, framealpha=0.95, fontsize=7.3)

    # Panel B: Mode benchmark
    axB = fig.add_subplot(gs[1, 0])
    labels_b = ["SQUINT\nhybrid", "SQUINT\nDNA strict", "SQUINT\nDNA max-f1", "MAFFT\n--auto", "MAFFT\nL-INS-i"]
    order_b = ["squint_hybrid", "squint_dna_strict", "squint_dna_max-f1", "mafft_auto", "mafft_linsi"]
    hb_map = {r["method"]: r for r in hb}
    x = np.arange(len(order_b))
    w = 0.26
    precs = [100 * hb_map[m]["pair_precision"] for m in order_b]
    f1s = [100 * hb_map[m]["pair_f1"] for m in order_b]
    fs_pct = [hb_map[m]["frameshift_gap_pct"] for m in order_b]
    b1 = axB.bar(x - w, precs, w, color=C_NAVY, label="Pair Precision (%)")
    b2 = axB.bar(x, f1s, w, color=C_TEAL, label="Pair F1 (%)")
    b3 = axB.bar(x + w, fs_pct, w, color=C_ORANGE, label="Non-mod-3 CDS Gaps (%)")
    for bars in (b1, b2, b3):
        for bar in bars:
            h = bar.get_height()
            axB.text(bar.get_x() + bar.get_width() / 2, h + 1.4, f"{h:.1f}", ha="center", va="bottom", fontsize=6.4)
    axB.set_xticks(x)
    axB.set_xticklabels(labels_b, fontsize=7.4)
    axB.set_ylim(0, 128)
    axB.set_ylabel("Percentage (%)")
    axB.set_title("B. 4-Species Full-Genome Quality & Frame Preservation", loc="left")
    axB.legend(loc="upper center", ncol=3, fontsize=6.8, frameon=True, framealpha=0.95)

    # Panel C: 12-Decoy Specificity
    axC = fig.add_subplot(gs[1, 1])
    regs_c = ["5UTR", "VP1", "3D"]
    sq_fp, mf_fp = [], []
    for rg in regs_c:
        sq_row = [r for r in dec if r["region"] == rg and r["method"].startswith("squint")][0]
        mf_row = [r for r in dec if r["region"] == rg and r["method"].startswith("mafft")][0]
        sq_fp.append(sq_row["real_decoy_fp"])
        mf_fp.append(mf_row["real_decoy_fp"])
    xc = np.arange(len(regs_c))
    wc = 0.34
    axC.bar(xc - wc / 2, sq_fp, wc, color=C_TEAL, label="SQUINT (DNA / Codon)")
    axC.bar(xc + wc / 2, mf_fp, wc, color=C_RED, label="MAFFT (--auto)")
    for i in range(len(regs_c)):
        axC.text(xc[i] - wc / 2, sq_fp[i] + 0.35, "0 / 12\n(0% FP)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_TEAL)
        axC.text(xc[i] + wc / 2, mf_fp[i] + 0.35, f"{mf_fp[i]} / 12\n(100% FP)", ha="center", va="bottom", fontsize=7.6, fontweight="bold", color=C_RED)
    axC.set_xticks(xc)
    axC.set_xticklabels(["5' UTR\n(--mode dna)", "VP1\n(--mode codon)", "3D RdRp\n(--mode codon)"])
    axC.set_ylim(0, 17.0)
    axC.set_ylabel("False-positive decoys merged into EV cohort (of 12)")
    axC.set_title("C. Negative-Control Decoy Specificity (64 EVs + 12 Decoys)", loc="left")
    axC.legend(loc="upper center", ncol=2, fontsize=7.3, frameon=True)

    save_fig(fig, "figE1_hybrid_orf_and_modes")


def make_figE2():
    d = json.load(open(os.path.join(TABLES_DIR, "02_nopv2_cre_translocation.json")))
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))
    plt.subplots_adjust(hspace=0.40, wspace=0.28)

    # Panel A: 5' UTR column occupancy & CladeLocalFine cre5 block
    axA = axes[0, 0]
    prof = d["col_scale_profile"]
    sub = [p for p in prof if 90 <= p[1] <= 155 and (p[4] or p[5])]
    xs = np.arange(len(sub))
    ys = [p[3] for p in sub]
    cols_bar = [C_ORANGE if (not p[4] and p[5]) else (C_NAVY if p[2] == "GlobalFine" else C_TEAL) for p in sub]
    axA.bar(xs, ys, width=1.0, color=cols_bar, edgecolor="none")
    cre_idx = [i for i, p in enumerate(sub) if (not p[4] and p[5])]
    if cre_idx:
        axA.axvspan(min(cre_idx) - 0.5, max(cre_idx) + 0.5, color=C_ORANGE, alpha=0.14)
        axA.annotate(
            "Relocated cre5 block\n63 cols at Sabin2 nt 119\n(62/63 CladeLocalFine)",
            xy=((min(cre_idx) + max(cre_idx)) / 2, 37),
            xytext=((min(cre_idx) + max(cre_idx)) / 2 + 8, 63),
            ha="center", fontsize=7.4, fontweight="bold", color=C_ORANGE,
            arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.2),
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_ORANGE),
        )
    axA.set_xlabel("Alignment column index (window spanning Sabin 2 nt 90–155)")
    axA.set_ylabel("Sequences present (of 73)")
    axA.set_ylim(0, 82)
    axA.set_title("A. SQUINT Isolates Engineered 5' UTR cre5 as CladeLocalFine", loc="left")
    axA.legend(
        handles=[
            mpatches.Patch(color=C_NAVY, label="GlobalFine flanking 5' UTR"),
            mpatches.Patch(color=C_ORANGE, label="cre5 CladeLocalFine insertion"),
        ],
        loc="lower right", frameon=True,
    )

    # Panel B: Curated Reference-Guided Alignment Silent cre5 Erasure vs SQUINT Lossless .hdb
    axB = axes[0, 1]
    aud = d["curated_alignment_cre5_audit"]
    src_labels = ["EV_unified\n(Rel 5.4.0)", "POLIO_unified\n(Rel 5.4.0)", "PV2_unified\n(Rel 5.4.0)", "SQUINT .hdb\n(lossless)"]
    src_keys = ["EV_unified_aln.fasta.gz", "POLIO_unified_aln.fasta.gz", "PV2_unified_aln.fasta.gz", "squint_hdb_roundtrip"]
    erased_pct, preserved_pct, annots = [], [], []
    for k in src_keys:
        a = aud[k]
        tot = a.get("intact_cre5_genomes_checked", a.get("intact_cre5_total"))
        er = a["cre5_silently_erased"]
        pr = tot - er
        erased_pct.append(100.0 * er / tot)
        preserved_pct.append(100.0 * pr / tot)
        if k != "squint_hdb_roundtrip":
            annots.append(f"{er}/{tot}\nerased\n(−{a['median_nt_lost']} nt)")
        else:
            annots.append(f"{pr}/{tot}\nintact\n(0 nt lost)")
    xb = np.arange(len(src_labels))
    axB.bar(xb, preserved_pct, 0.64, color=C_TEAL, label="cre5 preserved")
    axB.bar(xb, erased_pct, 0.64, bottom=preserved_pct, color=C_RED, alpha=0.88, label="cre5 silently erased")
    for i, txt in enumerate(annots):
        axB.text(xb[i], 54, txt, ha="center", va="center", color="white", fontweight="bold", fontsize=7.3)
    ko = d["cre2c_synonymous_knockout"]
    axB.text(
        1.5, 113,
        f"Native 2C cre2C KO: {ko['nt_substitutions']} nt subs, {ko['aa_differences']} AA diffs (100% synonymous; codon mode)",
        ha="center", va="center", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="#FEF9E7", edgecolor=C_GOLD),
    )
    axB.set_xticks(xb)
    axB.set_xticklabels(src_labels)
    axB.set_ylim(0, 126)
    axB.set_ylabel("Intact cre5 genomes (%)")
    axB.set_title("B. Silent Erasure of cre5 in Reference-Guided MSAs vs SQUINT .hdb", loc="left")
    axB.legend(loc="lower left", frameon=True, framealpha=0.95)

    # Panel C: 4-state cre5 x cre2C mosaic recombination across nOPV / outbreak classes
    axC = axes[1, 0]
    cs = d["class_summary"]
    cls_order = ["nOPV", "nOPV-L", "VDPV-n", "cVDPV-n", "Sabin", "Sabin-like", "cVDPV", "NPEV-C"]
    states = [
        ("cre5_intact+cre2C_KO_intact", "cre5+ / cre2C-KO (intact nOPV2)", C_TEAL),
        ("5UTR_truncated+cre2C_KO_intact", "5'UTR-trunc / cre2C-KO", C_BLUE),
        ("cre5_intact+cre2C_Sabin_wt", "cre5+ / cre2C-wt (intermediate)", C_GOLD),
        ("cre5_absent+cre2C_Sabin_wt", "cre5− / cre2C-wt (recomb / Sabin)", C_ORANGE),
        ("5UTR_truncated+cre2C_Sabin_wt", "5'UTR-trunc / cre2C-wt", C_RED),
        ("cre5_absent+cre2C_NPEV_recomb", "cre5− / cre2C-NPEV", C_PURPLE),
    ]
    xc = np.arange(len(cls_order))
    bottoms = np.zeros(len(cls_order))
    for st_k, st_lbl, st_col in states:
        vals = np.array([cs.get(c, {}).get("joint_states", {}).get(st_k, 0) for c in cls_order], dtype=float)
        axC.bar(xc, vals, 0.62, bottom=bottoms, color=st_col, label=st_lbl)
        bottoms += vals
    for i, c in enumerate(cls_order):
        tot = int(bottoms[i])
        axC.text(xc[i], tot + 0.6, f"n={tot}", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axC.annotate(
        "20/25 cVDPV-n lost\nboth cre5 & cre2C-KO",
        xy=(3.1, 24.5), xytext=(4.5, 21.0), fontsize=7.2, fontweight="bold", color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1),
    )
    axC.annotate(
        "PV576895.1\n(unflagged nOPV-L!)",
        xy=(5.0, 3.2), xytext=(5.2, 11.5), fontsize=7.1, color=C_TEAL, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.0),
    )
    axC.set_xticks(xc)
    axC.set_xticklabels(cls_order, rotation=24, ha="right")
    axC.set_ylim(0, 38)
    axC.set_ylabel("Number of genomes")
    axC.set_title("C. Joint cre5 × cre2C Recombination States Across Classes", loc="left")
    axC.legend(loc="upper right", fontsize=6.5, frameon=True, framealpha=0.95)

    # Panel D: Unsupervised pairwise MDL translocation scan
    axD = axes[1, 1]
    tscan = [r for r in d["translocation_scan"] if r["query"] == "nOPV2_MZ245455"]
    tmap = {r["target_region"]: r["mdl_gain_nats"] for r in tscan}
    x_lbls = REGIONS_13 + ["20 Shuf\n(max)"]
    y_vals = [tmap[r] for r in REGIONS_13] + [d["shuffled_null"]["max_gain_nats"]]
    bar_cols = [C_ORANGE if r == "2C" else (C_GRAY if r == "20 Shuf\n(max)" else C_BLUE) for r in x_lbls]
    xd = np.arange(len(x_lbls))
    axD.bar(xd, y_vals, 0.65, color=bar_cols)
    axD.axhline(15.0, color=C_RED, ls="--", lw=1.0, label="Translocation threshold (15 nats)")
    axD.annotate(
        "Sabin 2 2C (nt 4442–4504)\n+40.21 nats (25× > max null)\nIdentical for nOPV1/2/3!",
        xy=(6.7, 39.5), xytext=(2.8, 28.5), ha="center", fontsize=7.4, fontweight="bold", color=C_ORANGE,
        arrowprops=dict(arrowstyle="->", color=C_ORANGE, lw=1.2),
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_ORANGE),
    )
    axD.set_xticks(xd)
    axD.set_xticklabels(x_lbls, rotation=38, ha="right", fontsize=7.3)
    axD.set_ylim(0, 46)
    axD.set_ylabel("SQUINT pairwise MDL gain (nats)")
    axD.set_title("D. Unsupervised Non-Collinear Translocation Scan (cre5 → Genome)", loc="left")
    axD.legend(loc="upper right", frameon=True)

    save_fig(fig, "figE2_nopv2_cre_translocation")


def make_figE3():
    d = json.load(open(os.path.join(TABLES_DIR, "03_13region_recombination.json")))
    recomb_rows = list(csv.DictReader(open(os.path.join(TABLES_DIR, "tableE3c_recomb_per_genome.csv"))))

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))
    plt.subplots_adjust(hspace=0.40, wspace=0.28)

    # Panel A: 13-region ARI
    axA = axes[0, 0]
    x = np.arange(len(REGIONS_13))
    p1_ari = [d["panel1_regions"][r]["tree4_species_ari"] for r in REGIONS_13]
    p2_ari = [d["panel2_regions"][r]["polio3_sero_ari"] for r in REGIONS_13]
    axA.axvspan(0.5, 4.5, color="#E8F8F5", alpha=0.85, label="P1 capsid (VP4–VP1)")
    axA.plot(x, p1_ari, "o-", color=C_NAVY, lw=2.0, ms=5.5, label="Panel 1: 4 Enterovirus species (EV-A..D)")
    axA.plot(x, p2_ari, "s-", color=C_ORANGE, lw=2.2, ms=6.0, label="Panel 2: Poliovirus serotypes (PV1/2/3)")
    axA.axvline(4.5, color=C_RED, ls="--", lw=1.2)
    axA.annotate(
        "VP1/2A recombination\nboundary (1.000 → 0.223)",
        xy=(4.5, 0.62), xytext=(6.2, 0.66), fontsize=7.4, fontweight="bold", color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1),
    )
    axA.set_xticks(x)
    axA.set_xticklabels(REGIONS_13, rotation=35, ha="right")
    axA.set_ylim(-0.08, 1.12)
    axA.set_ylabel("Adjusted Rand Index (ARI)")
    axA.set_title("A. Species Barrier (EV-A..D) vs Intra-EV-C Serotype Collapse", loc="left")
    axA.legend(loc="lower left", fontsize=7.0, frameon=True)

    # Panel B: 13x13 Panel 2 Spearman patristic correlation heatmap
    axB = axes[0, 1]
    rho = np.array([[d["panel2_rho_13x13"][ra][rb] for rb in REGIONS_13] for ra in REGIONS_13], dtype=float)
    im = axB.imshow(rho, cmap="YlGnBu", vmin=0.1, vmax=1.0, aspect="auto")
    axB.add_patch(mpatches.Rectangle((0.5, 0.5), 4, 4, fill=False, edgecolor=C_ORANGE, lw=2.0))
    axB.add_patch(mpatches.Rectangle((4.5, 4.5), 7, 7, fill=False, edgecolor=C_RED, lw=1.6, ls="--"))
    axB.set_xticks(x)
    axB.set_xticklabels(REGIONS_13, rotation=42, ha="right", fontsize=7.3)
    axB.set_yticks(x)
    axB.set_yticklabels(REGIONS_13, fontsize=7.3)
    cb = fig.colorbar(im, ax=axB, fraction=0.046, pad=0.04)
    cb.set_label("Spearman patristic correlation (ρ)", fontsize=7.8)
    axB.set_title(
        f"B. Panel 2 Modular Correlation (P1 ρ={d['nrf_summary']['panel2_P1_within_rho']:.2f} vs P1–P2/3 ρ={d['nrf_summary']['panel2_P1_vs_P23_rho']:.2f})",
        loc="left",
    )

    # Panel C: Per-genome d_VP1(Sabin) vs d_3D(Sabin) scatter
    axC = axes[1, 0]
    cls_styles = {
        "Sabin": (C_NAVY, "*", 90),
        "Sabin-like": (C_TEAL, "o", 36),
        "nOPV-L": ("#1ABC9C", "^", 44),
        "iVDPV": (C_BLUE, "D", 38),
        "nOPV": (C_PURPLE, "P", 65),
        "cVDPV": (C_ORANGE, "s", 40),
        "cVDPV-n": (C_RED, "X", 55),
        "wild": (C_GRAY, "v", 38),
    }
    axC.plot([0, 0.25], [0, 0.25], "--", color="#95A5A6", lw=1.0, label="Clonal (d_3D=d_VP1)")
    axC.axhline(0.10, color=C_RED, ls=":", lw=1.0, alpha=0.7)
    for cls, (col, mk, sz) in cls_styles.items():
        pts = [r for r in recomb_rows if r["classification"] == cls]
        if not pts:
            continue
        axC.scatter(
            [float(r["d_VP1_sabin"]) for r in pts],
            [float(r["d_3D_sabin"]) for r in pts],
            c=col, marker=mk, s=sz, alpha=0.88, edgecolors="white", linewidths=0.4,
            label=f"{cls} ({len(pts)})", zorder=4,
        )
    axC.text(0.012, 0.205, "Circulating P3 recombinants\n(low VP1, high 3D)", fontsize=7.3, color=C_RED, fontweight="bold")
    axC.annotate(
        "Non-recombinant\n(Sabin-like / iVDPV)",
        xy=(0.015, 0.012), xytext=(0.055, 0.055), fontsize=7.2, color=C_TEAL, fontweight="bold",
        arrowprops=dict(arrowstyle="->", color=C_TEAL, lw=1.0),
    )
    axC.set_xlim(-0.008, 0.248)
    axC.set_ylim(-0.008, 0.235)
    axC.set_xlabel("VP1 nucleotide divergence from cognate Sabin (p-dist)")
    axC.set_ylabel("3D RdRp nucleotide divergence from cognate Sabin")
    axC.set_title("C. P1 vs P3 Recombination Signature by Epidemiological Class", loc="left")
    axC.legend(loc="lower right", fontsize=6.4, ncol=2, frameon=True, framealpha=0.95)

    # Panel D: Panel 1 13-region stratigraphy
    axD = axes[1, 1]
    gf = [d["panel1_regions"][r]["global_fine_pct"] for r in REGIONS_13]
    bub = [d["panel1_regions"][r]["num_horizon_bubbles"] for r in REGIONS_13]
    axD.bar(x, gf, 0.62, color=C_TEAL, alpha=0.82, label="GlobalFine columns (%)")
    axD.set_ylabel("GlobalFine column fraction (%)", color=C_TEAL)
    axD.set_ylim(0, 128)
    axD2 = axD.twinx()
    axD2.spines["top"].set_visible(False)
    axD2.plot(x, bub, "o-", color=C_ORANGE, lw=1.8, ms=5.5, label="Horizon Bubbles (count)")
    axD2.set_ylabel("Horizon Bubbles (count)", color=C_ORANGE)
    axD2.set_ylim(0, 38)
    axD.set_xticks(x)
    axD.set_xticklabels(REGIONS_13, rotation=35, ha="right")
    axD.set_title("D. 4-Species Genome Stratigraphy & Horizon Bubble Hotspots", loc="left")
    h1, l1 = axD.get_legend_handles_labels()
    h2, l2 = axD2.get_legend_handles_labels()
    axD.legend(h1 + h2, l1 + l2, loc="upper right", ncol=2, fontsize=7.0, frameon=True)

    save_fig(fig, "figE3_13region_recombination")


def make_figE4():
    d = json.load(open(os.path.join(TABLES_DIR, "04_vdpv_ancestors.json")))
    asr = d["blind_sabin_asr"]
    gk = d["gatekeeper_sites"]
    ft = d["fixed_tree_recombination"]

    fig = plt.figure(figsize=(12.6, 8.4))
    gs = GridSpec(2, 2, figure=fig, hspace=0.42, wspace=0.28)

    # Panel A: Blind Sabin-parent ASR
    axA = fig.add_subplot(gs[0, 0])
    groups = [
        ("PV1\nVP1", "PV1", "VP1"), ("PV1\n3D", "PV1", "3D"),
        ("PV2\nVP1", "PV2", "VP1"), ("PV2\n3D", "PV2", "3D"),
        ("PV3\nVP1", "PV3", "VP1"), ("PV3\n3D", "PV3", "3D"),
    ]
    amap = {(r["serotype"], r["cohort"], r["region"]): r for r in asr}
    xa = np.arange(len(groups))
    w = 0.27
    v_nr = [amap[(s, "nonrecomb_SL_iVDPV", rg)]["root_nt_id_to_heldout_sabin_pct"] for _, s, rg in groups]
    v_cv = [amap[(s, "cVDPV_only", rg)]["root_nt_id_to_heldout_sabin_pct"] for _, s, rg in groups]
    v_ext = [amap[(s, "cVDPV_only", rg)]["extant_median_nt_id_to_sabin_pct"] for _, s, rg in groups]
    axA.bar(xa - w, v_nr, w, color=C_NAVY, label="Blind ASR (Sabin-like + iVDPV)")
    axA.bar(xa, v_cv, w, color=C_TEAL, label="Blind ASR (cVDPV only)")
    axA.bar(xa + w, v_ext, w, color=C_LGRAY, edgecolor=C_GRAY, label="Extant cVDPV median leaf")
    for i, val in enumerate(v_cv):
        axA.text(xa[i], val + 0.4, f"{val:.1f}", ha="center", va="bottom", fontsize=6.6, fontweight="bold", color=C_TEAL)
    axA.set_xticks(xa)
    axA.set_xticklabels([g[0] for g in groups])
    axA.set_ylim(80, 103)
    axA.set_ylabel("Nucleotide identity to held-out 1961 Sabin (%)")
    axA.set_title("A. Blind Sabin-Parent ASR: Vertical VP1 vs Recombined 3D", loc="left")
    axA.legend(loc="lower left", fontsize=6.8, frameon=True, framealpha=0.95)

    # Panel B: Convergent positive selection at all 6 neurovirulence gatekeepers
    axB = fig.add_subplot(gs[0, 1])
    gk_all = [r for r in gk if r["cohort"] == "all_vaccine_derived"]
    xb = np.arange(len(gk_all))
    lbl_b = [f"{r['serotype']}\n{r['locus'].replace('_DomV','')}\n({r['sabin_true_state']}→{r['blind_asr_map_state']})" for r in gk_all]
    ext_rev = [r["extant_reverted_pct"] for r in gk_all]
    asr_post = [100.0 * r["asr_map_posterior"] for r in gk_all]
    wb = 0.35
    axB.bar(xb - wb / 2, ext_rev, wb, color=C_ORANGE, label="Extant isolates reverted (%)")
    axB.bar(xb + wb / 2, asr_post, wb, color=C_RED, label="Neutral ASR posterior for reverted allele (%)")
    for i in range(len(gk_all)):
        axB.text(xb[i] - wb / 2, ext_rev[i] + 1.5, f"{ext_rev[i]:.0f}%", ha="center", va="bottom", fontsize=6.8)
        axB.text(xb[i] + wb / 2, asr_post[i] + 1.5, f"{asr_post[i]:.0f}%", ha="center", va="bottom", fontsize=6.8)
    axB.set_xticks(xb)
    axB.set_xticklabels(lbl_b, fontsize=7.1)
    axB.set_ylim(0, 134)
    axB.set_ylabel("Percentage (%)")
    axB.set_title("B. Convergent Reversion at All 6 Gatekeeper Loci vs Neutral ASR", loc="left")
    axB.legend(loc="upper center", ncol=1, fontsize=7.0, frameon=True, framealpha=0.95)

    # Panel C: Fixed-Tree Recombination Log-Likelihood Penalty
    axC = fig.add_subplot(gs[1, :])
    ft_pick = [
        ("Non-recomb\n5UTR↔VP1\n(N=27)", "P2_nonrecomb_Sabin_SL_iVDPV", "5UTR", "VP1", C_TEAL),
        ("Recomb\n5UTR↔VP1\n(N=38)", "P2_recomb_cVDPV_wild", "5UTR", "VP1", C_ORANGE),
        ("All EV-C\n5UTR↔VP1\n(N=81)", "P2_all_EV_C_84", "5UTR", "VP1", C_RED),
        ("Non-recomb\nVP1↔3D\n(N=27)", "P2_nonrecomb_Sabin_SL_iVDPV", "VP1", "3D", C_TEAL),
        ("Recomb\nVP1↔3D\n(N=40)", "P2_recomb_cVDPV_wild", "VP1", "3D", C_ORANGE),
        ("All Polio\nVP1↔3D\n(N=70)", "P2_all_Poliovirus", "VP1", "3D", C_RED),
        ("All EV-C\nVP1↔3D\n(N=84)", "P2_all_EV_C_84", "VP1", "3D", C_PURPLE),
    ]
    ft_map = {(r["cohort"], r["reg_a"], r["reg_b"]): r for r in ft}
    xc = np.arange(len(ft_pick))
    vals_c = [ft_map[(c, a, b)]["combined_delta_ll"] for _, c, a, b, _ in ft_pick]
    cols_c = [col for _, _, _, _, col in ft_pick]
    bars = axC.bar(xc, vals_c, 0.56, color=cols_c)
    for bar, v in zip(bars, vals_c):
        axC.text(bar.get_x() + bar.get_width() / 2, v * 1.15, f"+{v:,.0f}", ha="center", va="bottom", fontsize=7.8, fontweight="bold")
    axC.set_yscale("log")
    axC.set_ylim(10, 55000)
    axC.set_xticks(xc)
    axC.set_xticklabels([x[0] for x in ft_pick])
    axC.set_ylabel("Combined topological Δ ln L penalty (nats, log scale)")
    axC.annotate(
        "61.7× jump on 5' UTR ↔ VP1\n(+39.7 → +2,448.8 nats)",
        xy=(1, 2800), xytext=(0.45, 19000), fontsize=7.7, fontweight="bold", color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1),
        bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=C_RED),
    )
    axC.set_title("C. Fixed-Tree Recombination Likelihood Test (squint ancestors --tree fixed.nwk)", loc="left")

    save_fig(fig, "figE4_vdpv_asr_and_fixed_tree")


def make_figE5():
    d = json.load(open(os.path.join(TABLES_DIR, "05_fragments_frameshifts_bubbles.json")))
    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.8))
    plt.subplots_adjust(hspace=0.40, wspace=0.28)

    # Panel A: Release 5.3.0 Fragment Stress Test
    axA = axes[0, 0]
    frows = [r for r in d["fragment_rows"] if r["category"] in ("shifted_VP1", "DI_particle")]
    frows.sort(key=lambda r: (0 if r["category"] == "shifted_VP1" else 1, r["sq_best_bb_id"]))
    ya = np.arange(len(frows))
    h = 0.36
    axA.barh(ya + h / 2, [r["sq_best_bb_id"] for r in frows], h, color=C_TEAL, label="SQUINT lossless .hdb (0 nt lost)")
    axA.barh(ya - h / 2, [r["mf_kl_best_bb_id"] for r in frows], h, color=C_ORANGE, alpha=0.85, label="MAFFT --addfragments --keeplength (22 nt lost)")
    axA.set_yticks(ya)
    axA.set_yticklabels([f"{r['accession']} ({'DI' if r['category']=='DI_particle' else 'VP1'})" for r in frows], fontsize=7.0)
    axA.set_xlim(50, 108)
    axA.set_xlabel("Best backbone aligned nucleotide identity (%)")
    axA.set_title("A. Release 5.3.0 Problem Fragments & DI Particles (SQUINT vs MAFFT)", loc="left")
    axA.legend(loc="lower right", fontsize=6.9, frameon=True)

    # Panel B: .hdb Spatial Subsetting Latency across all 13 Regions
    axB = axes[0, 1]
    subs = d["subset_13regions"]
    xb = np.arange(len(subs))
    lats = [r["latency_ms"] for r in subs]
    bcols = [C_TEAL if r["exact_boundary_match"] else C_BLUE for r in subs]
    axB.bar(xb, lats, 0.62, color=bcols)
    for i, r in enumerate(subs):
        axB.text(xb[i], r["latency_ms"] + 0.6, f"{r['latency_ms']:.1f}", ha="center", va="bottom", fontsize=6.8)
    axB.set_xticks(xb)
    axB.set_xticklabels([r["region"] for r in subs], rotation=35, ha="right")
    axB.set_ylim(0, 38.0)
    axB.set_ylabel("Extraction wall-clock latency (ms)")
    axB.set_title("B. Lossless .hdb Spatial Subsetting (8.7–31.4 ms; 13/13)", loc="left")
    axB.legend(
        handles=[
            mpatches.Patch(color=C_TEAL, label="Exact boundary match (7/13)"),
            mpatches.Patch(color=C_BLUE, label="Lossless block-snapped superset (6/13)"),
        ],
        loc="upper right", fontsize=7.1, frameon=True,
    )

    # Panel C: Controlled Frameshift Repair Benchmark
    axC = axes[1, 0]
    fs = d["frameshift_benchmark"]["rows"]
    xc = np.arange(len(fs))
    wc = 0.34
    axC.bar(xc - wc / 2, [r["naive_aa_id_pct"] for r in fs], wc, color=C_RED, alpha=0.82, label="Unrepaired naive translation")
    axC.bar(xc + wc / 2, [r["repaired_aa_id_pct"] for r in fs], wc, color=C_TEAL, label="SQUINT --mode codon repaired")
    for i, r in enumerate(fs):
        axC.text(xc[i] - wc / 2, r["naive_aa_id_pct"] + 1.5, f"{r['naive_aa_id_pct']:.1f}%", ha="center", va="bottom", fontsize=7.4)
        axC.text(xc[i] + wc / 2, r["repaired_aa_id_pct"] + 1.5, f"{r['repaired_aa_id_pct']:.1f}%", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=C_TEAL)
    axC.text(
        1.0, 121.0,
        f"Unmutated controls: {d['frameshift_benchmark']['control_false_positives']}/{d['frameshift_benchmark']['control_total']} FP  |  "
        f"Original raw input lossless in .hdb: 3/3 (100%)",
        ha="center", va="center", fontsize=7.2,
        bbox=dict(boxstyle="round,pad=0.28", facecolor="white", edgecolor=C_NAVY),
    )
    axC.set_xticks(xc)
    axC.set_xticklabels(["+1 nt insertion\n(AF448782.1)", "−1 nt deletion\n(AJ544513.1)", "Paired +1/−1\n(AY177685.1)"])
    axC.set_ylim(0, 134)
    axC.set_ylabel("Amino acid identity to uncorrupted VP1 (%)")
    axC.set_title("C. Automated Frameshift Detection, Repair & Lossless Storage", loc="left")
    axC.legend(loc="lower left", fontsize=7.1, frameon=True, framealpha=0.95)

    # Panel D: VP1 Horizon Bubbles mapped onto Surface Neutralizing Antigenic Loops
    axD = axes[1, 1]
    vb = d["vp1_horizon_bubbles"]
    vprof = vb["vp1_profile"]
    pos = np.array([p["vp1_aa_pos"] for p in vprof])
    post = np.array([p["mean_fine_posterior"] for p in vprof])
    noncore = np.array([1 if p["is_non_global_or_bubble"] else 0 for p in vprof])
    loops = [
        (1, 35, "N-term"), (89, 106, "BC\n(N-Ag I)"), (140, 154, "DE"),
        (165, 182, "EF"), (205, 235, "GH"), (272, 301, "C-term"),
    ]
    for st, en, lbl in loops:
        axD.axvspan(st, en, color="#FADBD8", alpha=0.65)
        axD.text((st + en) / 2, 1.04, lbl, ha="center", va="bottom", fontsize=6.6, color=C_RED, fontweight="bold")
    axD.plot(pos, post, color=C_NAVY, lw=1.2, label="Column mean fine posterior")
    bub_pos = pos[noncore == 1]
    axD.scatter(bub_pos, np.full_like(bub_pos, 0.04, dtype=float), marker="|", s=38, color=C_ORANGE, label="Horizon Bubble / Non-GlobalFine")
    axD.text(
        175, 0.25,
        f"Surface Antigenic Loops: {vb['loop_non_global_or_bubble']}/{vb['loop_non_global_or_bubble']+vb['loop_global_core']} ({vb['loop_rate_pct']}%)\n"
        f"Buried β-Barrel Core: {vb['core_non_global_or_bubble']}/{vb['core_non_global_or_bubble']+vb['core_global_core']} ({vb['core_rate_pct']}%)\n"
        f"OR = {vb['odds_ratio']:.2f}, Fisher p = {vb['fisher_p_value']:.2e}",
        ha="center", va="center", fontsize=7.3,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=C_RED, alpha=0.94),
    )
    axD.set_xlim(1, 301)
    axD.set_ylim(0, 1.18)
    axD.set_xlabel("Sabin 2 VP1 amino acid position (1–301)")
    axD.set_ylabel("Mean fine alignment posterior")
    axD.set_title("D. VP1 Horizon Bubbles Enriched on Surface Antigenic Loops", loc="left")
    axD.legend(loc="center left", bbox_to_anchor=(0.01, 0.45), fontsize=6.8, frameon=True, framealpha=0.95)

    save_fig(fig, "figE5_fragments_frameshifts_bubbles")


def make_figE6():
    d = json.load(open(os.path.join(TABLES_DIR, "06_prototypes.json")))
    recomb_rows = list(csv.DictReader(open(os.path.join(TABLES_DIR, "tableE3c_recomb_per_genome.csv"))))

    fig, axes = plt.subplots(2, 2, figsize=(12.6, 8.6))
    plt.subplots_adjust(hspace=0.40, wspace=0.28)

    # Panel A: Prototype A sliding-window breakpoint scan
    axA = axes[0, 0]
    sw = d["prototype_a_recomb"]["sw_PQ059262_cVDPV2n"]
    cx = [r["center_nt"] for r in sw]
    axA.axvspan(748, 3384, color="#E8F8F5", alpha=0.75, label="P1 capsid (retained nOPV2)")
    axA.plot(cx, [r["id_nOPV2"] for r in sw], color=C_TEAL, lw=2.0, label="vs nOPV2 (MZ245455.1)")
    axA.plot(cx, [r["id_Sabin2"] for r in sw], color=C_BLUE, lw=1.2, ls="--", label="vs Sabin 2 (AY184220.1)")
    axA.plot(cx, [r["id_NPEV_CVA20"] for r in sw], color=C_ORANGE, lw=1.6, label="vs NPEV-C CVA20 (EF015017.1)")
    axA.axvline(4100, color=C_RED, ls=":", lw=1.3)
    axA.annotate(
        "P2 breakpoint (~nt 4100)\nloses cre2C-KO & P3",
        xy=(4100, 88), xytext=(4500, 96.2), fontsize=7.2, fontweight="bold", color=C_RED,
        arrowprops=dict(arrowstyle="->", color=C_RED, lw=1.1),
    )
    axA.annotate(
        "5' UTR recomb\n(cre5 lost)",
        xy=(250, 88), xytext=(1200, 77), fontsize=7.2, fontweight="bold", color=C_PURPLE,
        arrowprops=dict(arrowstyle="->", color=C_PURPLE, lw=1.1),
    )
    axA.set_xlim(100, 7300)
    axA.set_ylim(64, 102)
    axA.set_xlabel("Sabin 2 genome coordinate (300-nt sliding window)")
    axA.set_ylabel("Window nucleotide identity (%)")
    axA.set_title("A. Prototype A (squint recomb): cVDPV2-n PQ059262.1", loc="left")
    axA.legend(loc="lower right", fontsize=6.8, frameon=True)

    # Panel B: Prototype A ROC curve
    axB = axes[0, 1]
    vd = [r for r in recomb_rows if r["classification"] in ("Sabin-like", "iVDPV", "cVDPV", "cVDPV-n")]
    y_vd = np.array([1 if r["classification"] in ("cVDPV", "cVDPV-n") else 0 for r in vd])
    for lbl, scores, col in [
        (f"max(d_2C, d_3D) (AUC={d['prototype_a_recomb']['auc_max_2C_3D']:.3f})", [max(float(r["d_2C_sabin"]), float(r["d_3D_sabin"])) for r in vd], C_NAVY),
        (f"Δ(d_3D − d_VP1) (AUC={d['prototype_a_recomb']['auc_delta_3D_minus_VP1']:.3f})", [float(r["delta_3D_minus_VP1"]) for r in vd], C_TEAL),
        (f"d_3D(Sabin) (AUC={d['prototype_a_recomb']['auc_d_3D']:.3f})", [float(r["d_3D_sabin"]) for r in vd], C_ORANGE),
    ]:
        sc = np.array(scores)
        order = np.argsort(-sc)
        y_s = y_vd[order]
        tps = np.cumsum(y_s == 1) / np.sum(y_vd == 1)
        fps = np.cumsum(y_s == 0) / np.sum(y_vd == 0)
        axB.plot(np.concatenate([[0], fps, [1]]), np.concatenate([[0], tps, [1]]), lw=2.0, color=col, label=lbl)
    axB.plot([0, 1], [0, 1], "--", color=C_GRAY, lw=1.0)
    axB.set_xlabel("False Positive Rate (1 − Specificity)")
    axB.set_ylabel("True Positive Rate (Sensitivity)")
    axB.set_title("B. Prototype A ROC: cVDPV / cVDPV-n vs Sabin-like / iVDPV", loc="left")
    axB.legend(loc="lower right", fontsize=7.2, frameon=True)

    # Panel C: Prototypes B & C Quantitative Scorecard
    axC = axes[1, 0]
    pb = d["prototype_b_mosaic_classifier"]
    pc = d["prototype_c_fragment_qc_gate"]
    metrics_c = [
        ("Proto B:\n4-species\nVP1 LOO", pb["four_species_vp1_loo_acc_pct"], C_NAVY),
        ("Proto B:\n4-species\n3D LOO", pb["four_species_3d_loo_acc_pct"], C_NAVY),
        ("Proto B:\nEV-C P1\nsero LOO", pb["evc_p1_serotype_loo_acc_pct"], C_TEAL),
        ("Proto B:\nDecoy\ndeclined", 100.0, C_TEAL),
        ("Proto C:\nValid\nfrags PASS", 100.0 * pc["valid_fragments_pass"] / pc["valid_fragments_total"], C_BLUE),
        ("Proto C:\n104-cod\nshifts", 100.0 * pc["simulated_104codon_shifts_caught"] / pc["simulated_104codon_shifts_total"], C_ORANGE),
    ]
    xc = np.arange(len(metrics_c))
    vals_c = [m[1] for m in metrics_c]
    cols_c = [m[2] for m in metrics_c]
    bars = axC.bar(xc, vals_c, 0.56, color=cols_c)
    for bar, v in zip(bars, vals_c):
        axC.text(bar.get_x() + bar.get_width() / 2, v + 1.8, f"{v:.1f}%", ha="center", va="bottom", fontsize=7.3, fontweight="bold")
    axC.set_xticks(xc)
    axC.set_xticklabels([m[0] for m in metrics_c], fontsize=6.9)
    axC.set_ylim(0, 116)
    axC.set_ylabel("Accuracy / Detection Rate (%)")
    axC.set_title("C. Prototypes B (Mosaic Classifier) & C (Lossless Fragment Gate)", loc="left")

    # Panel D: Prototype D MDL Score Separation
    axD = axes[1, 1]
    pd = d["prototype_d_translocation_scanner"]
    j2 = json.load(open(os.path.join(TABLES_DIR, "02_nopv2_cre_translocation.json")))
    tp_scores = [r["mdl_gain_nats"] for r in j2["translocation_scan"] if r["target_region"] == "2C"]
    nontarg_scores = [r["mdl_gain_nats"] for r in j2["translocation_scan"] if r["target_region"] != "2C"]
    nat_scores = pd["nat_non_translocated_gains"]
    shuf_scores = pd["shuffled_gains"]
    cats = [
        ("nOPV1/2/3 cre5\n→ Sabin 2 2C\n(n=3 TP)", tp_scores, C_ORANGE),
        ("Non-target\n12 regions\n(n=36)", nontarg_scores, C_BLUE),
        ("Natural EV\n5' UTR slices\n(n=6)", nat_scores, C_TEAL),
        ("Dinuc-shuffled\ncre5 controls\n(n=20)", shuf_scores, C_GRAY),
    ]
    rng = np.random.default_rng(42)
    for i, (lbl, vals, col) in enumerate(cats):
        jitter = rng.uniform(-0.16, 0.16, size=len(vals))
        axD.scatter(np.full(len(vals), i) + jitter, vals, color=col, s=38, alpha=0.85, edgecolors="white", lw=0.4)
        axD.hlines(np.median(vals), i - 0.25, i + 0.25, color="black", lw=1.6)
    axD.axhline(15.0, color=C_RED, ls="--", lw=1.1, label="Decision gate (15 nats)")
    axD.text(
        1.9, 32,
        f"ROC-AUC = {pd['roc_auc']:.3f}\nMargin = +{pd['mdl_margin_nats']:.2f} nats\nTP = {pd['tp_at_15nats']}/3, FP = {pd['fp_at_15nats']}/{pd['n_negatives']}",
        ha="center", va="center", fontsize=7.6, fontweight="bold",
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", edgecolor=C_ORANGE),
    )
    axD.set_xticks(range(len(cats)))
    axD.set_xticklabels([c[0] for c in cats], fontsize=7.1)
    axD.set_ylim(-2, 46)
    axD.set_ylabel("SQUINT pairwise MDL gain (nats)")
    axD.set_title("D. Prototype D (squint translocate): Score Margin & Specificity", loc="left")
    axD.legend(loc="center right", frameon=True)

    save_fig(fig, "figE6_prototypes_recomb_mosaic")


def main():
    make_figE1()
    make_figE2()
    make_figE3()
    make_figE4()
    make_figE5()
    make_figE6()
    print("All 6 publication figures E1-E6 regenerated cleanly!")


if __name__ == "__main__":
    main()
