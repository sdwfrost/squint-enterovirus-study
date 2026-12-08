#!/usr/bin/env python3
"""Investigation 3 (Multi-Region Modular Recombination Across All 13 Genomic Regions):
Runs SQUINT (--mode dna on 5UTR/3UTR; --mode codon on VP4..3D + P1/P2/P3) on:
  - Panel 1 (ev_genus, N=64: 16 each EV-A/B/C/D)
  - Panel 2 (evc_polio_recomb, N=84: PV1/PV2/PV3 across Sabin/nOPV/Sabin-like/iVDPV/cVDPV/cVDPV-n/wild + NPEV-C)
Quantifies:
  1. Per-region stratigraphy (GlobalFine / CladeLocalFine / LineagePrivate / Horizon Bubbles / runtime)
  2. Natural-group species (EV-A..D) and Polio serotype (PV1/PV2/PV3/NPEV-C) patristic clustering ARI/NMI/NN-purity across 5UTR..3UTR
  3. 13x13 normalized Robinson-Foulds (nRF) & Spearman patristic-distance correlation matrices
  4. Per-genome P1(VP1) vs P3(3D) & 5UTR patristic divergence from cognate Sabin vs nearest NPEV-C,
     cleanly separating non-recombinant (Sabin-like, iVDPV) from circulating recombinant (cVDPV, cVDPV-n, wild) lineages.
"""
import csv
import json
import math
import os
import subprocess
import tempfile
import time
from collections import Counter, defaultdict

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    REGIONS_13,
    TABLES_DIR,
    clustering_metrics,
    find_squint_bin,
    normalized_rf,
    parse_newick_splits_and_dists,
    restrict_splits,
)

SABIN_BY_SERO = {
    "PV1": "AY184219.1",
    "PV2": "AY184220.1",
    "PV3": "AY184221.1",
}


def rank_array(vals: list) -> list:
    n = len(vals)
    order = sorted(range(n), key=lambda i: vals[i])
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and vals[order[j + 1]] == vals[order[i]]:
            j += 1
        avg_r = 0.5 * (i + j) + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = avg_r
        i = j + 1
    return ranks


def spearman_corr(x: list, y: list) -> float:
    if len(x) < 3:
        return 0.0
    rx = rank_array(x)
    ry = rank_array(y)
    mx = sum(rx) / len(rx)
    my = sum(ry) / len(ry)
    num = sum((a - mx) * (b - my) for a, b in zip(rx, ry))
    dx = math.sqrt(sum((a - mx) ** 2 for a in rx))
    dy = math.sqrt(sum((b - my) ** 2 for b in ry))
    return (num / (dx * dy)) if (dx > 0 and dy > 0) else 0.0


def upgma_k_clusters(leaves: list, patristic: dict, k: int) -> dict:
    """Deterministic UPGMA cut at exactly k clusters from a patristic distance dict."""
    clusters = {i: [lf] for i, lf in enumerate(leaves)}
    if len(clusters) <= k:
        return {lf: idx for idx, (cid, lfs) in enumerate(clusters.items()) for lf in lfs}

    def pdist(a, b):
        if a == b:
            return 0.0
        key = (a, b) if a < b else (b, a)
        return patristic.get(key, 5.0)

    # Precompute cluster-pair average distances
    cids = list(clusters.keys())
    dists = {}
    for i in range(len(cids)):
        for j in range(i + 1, len(cids)):
            a, b = cids[i], cids[j]
            dists[(a, b)] = pdist(clusters[a][0], clusters[b][0])

    next_id = len(leaves)
    while len(clusters) > k:
        best_pair = min(dists, key=lambda pr: (dists[pr], pr))
        a, b = best_pair
        na, nb = len(clusters[a]), len(clusters[b])
        new_members = clusters[a] + clusters[b]
        del clusters[a]
        del clusters[b]
        # Remove old pairs and compute new average distances
        rem_ids = list(clusters.keys())
        new_dists = {}
        for x in rem_ids:
            da = dists[(a, x) if a < x else (x, a)]
            db = dists[(b, x) if b < x else (x, b)]
            d_new = (na * da + nb * db) / (na + nb)
            new_dists[(x, next_id)] = d_new
        dists = {
            pr: v for pr, v in dists.items()
            if a not in pr and b not in pr
        }
        dists.update(new_dists)
        clusters[next_id] = new_members
        next_id += 1

    out = {}
    for idx, cid in enumerate(sorted(clusters)):
        for lf in clusters[cid]:
            out[lf] = idx
    return out


def nn_accuracy(leaves: list, patristic: dict, label_fn, exclude_fn=None) -> float:
    """Leave-one-out nearest-neighbor label accuracy on patristic tree distances."""
    hits = 0
    tot = 0
    for a in leaves:
        if exclude_fn and exclude_fn(a):
            continue
        la = label_fn(a)
        best_b, best_d = None, 1e9
        for b in leaves:
            if b == a:
                continue
            key = (a, b) if a < b else (b, a)
            d = patristic.get(key, 1e9)
            if d < best_d:
                best_d = d
                best_b = b
        if best_b is not None:
            tot += 1
            if label_fn(best_b) == la:
                hits += 1
    return round(100.0 * hits / max(1, tot), 2)


def run_panel_regions(panel_name: str, regions: list, sq_bin: str, meta: dict, save_hdbs: dict = None):
    reg_dir = os.path.join(COHORT_DIR, f"{panel_name}_regions")
    results = {}
    trees = {}
    with tempfile.TemporaryDirectory(prefix=f"ev_reg_{panel_name}_") as td:
        for reg in regions:
            fa = os.path.join(reg_dir, f"{reg}.unaligned.fa")
            if not os.path.isfile(fa):
                continue
            mode = "dna" if reg in ("5UTR", "3UTR") else "codon"
            jout = os.path.join(td, f"{reg}.json")
            cmd = [sq_bin, fa, "--mode", mode, "-T", "8", "-j", jout]
            if save_hdbs and reg in save_hdbs:
                cmd += ["--hdb", save_hdbs[reg]]
            t0 = time.perf_counter()
            subprocess.run(cmd, check=True, capture_output=True)
            dt = time.perf_counter() - t0
            jd = json.load(open(jout))
            comps = jd["components"]
            main_c = max(comps, key=lambda c: len(c["sequence_ids"]))
            tot_cols = sum(c["num_columns"] for c in comps)
            gf = sum(c["num_global_fine_cols"] for c in comps)
            cl = sum(c["num_clade_local_cols"] for c in comps)
            lp = sum(c["num_lineage_private_cols"] for c in comps)
            n_bub = sum(len(c.get("horizon_bubbles", [])) for c in comps)
            n_fs = sum(len(c.get("frameshifts_repaired", [])) for c in comps)

            # Parse main component tree (and build combined patristic dict across components)
            all_leaves = []
            all_patristic = {}
            main_leaves, main_splits, main_pat = [], set(), {}
            comp_assign = {}
            for ci, c in enumerate(comps):
                for sid in c["sequence_ids"]:
                    comp_assign[sid] = ci
                if c.get("newick_tree"):
                    lfs, sps, pat = parse_newick_splits_and_dists(c["newick_tree"])
                    all_leaves.extend(lfs)
                    all_patristic.update(pat)
                    if c["component_id"] == main_c["component_id"]:
                        main_leaves, main_splits, main_pat = lfs, sps, pat

            trees[reg] = {
                "main_leaves": main_leaves,
                "main_splits": main_splits,
                "patristic": all_patristic,
                "comp_assign": comp_assign,
                "newick": main_c.get("newick_tree", ""),
                "aligned_fasta": {p[0]: p[1].upper() for p in main_c.get("aligned_fasta", [])},
            }
            results[reg] = {
                "panel": panel_name,
                "region": reg,
                "mode": mode,
                "n_seqs": jd["num_sequences"],
                "runtime_s": round(dt, 2),
                "n_components": jd["num_homology_components"],
                "main_comp_size": len(main_c["sequence_ids"]),
                "num_columns": tot_cols,
                "global_fine_cols": gf,
                "clade_local_cols": cl,
                "lineage_private_cols": lp,
                "global_fine_pct": round(100.0 * gf / max(1, tot_cols), 2),
                "clade_local_pct": round(100.0 * cl / max(1, tot_cols), 2),
                "lineage_private_pct": round(100.0 * lp / max(1, tot_cols), 2),
                "mean_core_posterior": round(main_c["mean_core_posterior"], 4),
                "num_horizon_bubbles": n_bub,
                "num_frameshifts_repaired": n_fs,
                "net_mdl_gain_nats": round(jd["net_cohort_gain_nats"], 2),
            }
    return results, trees


def compute_13x13_matrices(regions: list, trees: dict):
    nrf_mat = {}
    rho_mat = {}
    for ra in regions:
        nrf_mat[ra] = {}
        rho_mat[ra] = {}
        ta = trees[ra]
        la = set(ta["main_leaves"])
        for rb in regions:
            if ra == rb:
                nrf_mat[ra][rb] = 0.0
                rho_mat[ra][rb] = 1.0
                continue
            tb = trees[rb]
            shared = frozenset(la & set(tb["main_leaves"]))
            if len(shared) >= 4:
                sa = restrict_splits(ta["main_splits"], shared)
                sb = restrict_splits(tb["main_splits"], shared)
                nrf_mat[ra][rb] = round(normalized_rf(sa, sb, len(shared)), 4)
            else:
                nrf_mat[ra][rb] = None
            # Spearman patristic correlation over all pairs present in both
            shared_sorted = sorted(shared)
            xa, xb = [], []
            for i in range(len(shared_sorted)):
                for j in range(i + 1, len(shared_sorted)):
                    pr = (shared_sorted[i], shared_sorted[j])
                    if pr in ta["patristic"] and pr in tb["patristic"]:
                        xa.append(ta["patristic"][pr])
                        xb.append(tb["patristic"][pr])
            rho_mat[ra][rb] = round(spearman_corr(xa, xb), 4) if len(xa) >= 10 else None
    return nrf_mat, rho_mat


def main():
    sq_bin = find_squint_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    os.makedirs(ARCHIVES_DIR, exist_ok=True)

    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r

    all_regs = REGIONS_13 + ["P1", "P2", "P3"]

    # ------------------------------------------------------------------
    # 3A: Panel 1 (EV-A, EV-B, EV-C, EV-D; N=64) across 13 regions + P1/P2/P3
    # ------------------------------------------------------------------
    print("=== 3A: Panel 1 (4-species Enterovirus genus, N=64) across 16 regions ===", flush=True)
    p1_res, p1_trees = run_panel_regions("panel1_ev_genus", all_regs, sq_bin, meta)
    for reg in all_regs:
        r = p1_res[reg]
        t = p1_trees[reg]
        leaves = sorted(t["comp_assign"].keys())
        sp_labels = [meta[v]["species"] for v in leaves]
        # Component-level species clustering
        comp_pred = [t["comp_assign"][v] for v in leaves]
        cm_comp = clustering_metrics(sp_labels, comp_pred)
        # 4-cluster UPGMA cut on SQUINT BioNJ patristic distances
        if t["main_leaves"]:
            k4 = upgma_k_clusters(leaves, t["patristic"], 4)
            cm_tree = clustering_metrics(sp_labels, [k4[v] for v in leaves])
            nn_sp = nn_accuracy(leaves, t["patristic"], lambda v: meta[v]["species"])
        else:
            cm_tree = {"purity_pct": 0.0, "ari": 0.0, "nmi": 0.0, "v_measure": 0.0}
            nn_sp = 0.0
        r["comp_species_ari"] = cm_comp["ari"]
        r["tree4_species_purity_pct"] = cm_tree["purity_pct"]
        r["tree4_species_ari"] = cm_tree["ari"]
        r["tree4_species_nmi"] = cm_tree["nmi"]
        r["tree_nn_species_acc_pct"] = nn_sp
        print(
            f"  P1 {reg:4s} ({r['mode']:5s}): t={r['runtime_s']:5.2f}s comps={r['n_components']} "
            f"cols={r['num_columns']:4d} GF={r['global_fine_pct']:5.1f}% bub={r['num_horizon_bubbles']:2d} | "
            f"4-species tree ARI={r['tree4_species_ari']:.3f} NMI={r['tree4_species_nmi']:.3f} NN={nn_sp:5.1f}%",
            flush=True,
        )

    p1_nrf, p1_rho = compute_13x13_matrices(REGIONS_13, p1_trees)

    # ------------------------------------------------------------------
    # 3B: Panel 2 (Species C: PV1/PV2/PV3 + NPEV-C; N=84) across 16 regions
    # ------------------------------------------------------------------
    print("\n=== 3B: Panel 2 (Species C Poliovirus + NPEV-C recombination, N=84) across 16 regions ===", flush=True)
    save_p2 = {
        "VP1": os.path.join(ARCHIVES_DIR, "evc_polio_vp1.hdb"),
        "3D": os.path.join(ARCHIVES_DIR, "evc_polio_3d.hdb"),
    }
    p2_res, p2_trees = run_panel_regions("panel2_evc_polio_recomb", all_regs, sq_bin, meta, save_hdbs=save_p2)

    def p2_group4(v):
        vt = meta[v]["virus_type"]
        return vt if vt in ("PV1", "PV2", "PV3") else "NPEV-C"

    for reg in all_regs:
        r = p2_res[reg]
        t = p2_trees[reg]
        leaves = sorted(t["comp_assign"].keys())
        g4_labels = [p2_group4(v) for v in leaves]
        polio_only = [v for v in leaves if p2_group4(v) != "NPEV-C"]
        polio_sero = [p2_group4(v) for v in polio_only]
        k4 = upgma_k_clusters(leaves, t["patristic"], 4)
        cm4 = clustering_metrics(g4_labels, [k4[v] for v in leaves])
        k3_pol = upgma_k_clusters(polio_only, t["patristic"], 3)
        cm3 = clustering_metrics(polio_sero, [k3_pol[v] for v in polio_only])
        nn_g4 = nn_accuracy(leaves, t["patristic"], p2_group4)
        nn_pol = nn_accuracy(polio_only, t["patristic"], p2_group4)
        # Fraction of Polio sequences whose nearest neighbor across ALL 84 EV-C is an NPEV-C!
        pol_nn_is_npev = 0
        for a in polio_only:
            best_b, best_d = None, 1e9
            for b in leaves:
                if b == a:
                    continue
                key = (a, b) if a < b else (b, a)
                d = t["patristic"].get(key, 1e9)
                if d < best_d:
                    best_d = d
                    best_b = b
            if best_b and p2_group4(best_b) == "NPEV-C":
                pol_nn_is_npev += 1
        r["tree4_evc_ari"] = cm4["ari"]
        r["tree4_evc_nmi"] = cm4["nmi"]
        r["tree4_evc_purity_pct"] = cm4["purity_pct"]
        r["polio3_sero_ari"] = cm3["ari"]
        r["polio3_sero_nmi"] = cm3["nmi"]
        r["polio3_sero_purity_pct"] = cm3["purity_pct"]
        r["nn_evc4_acc_pct"] = nn_g4
        r["nn_polio3_acc_pct"] = nn_pol
        r["polio_nn_is_npev_count"] = pol_nn_is_npev
        print(
            f"  P2 {reg:4s} ({r['mode']:5s}): t={r['runtime_s']:5.2f}s comps={r['n_components']} "
            f"cols={r['num_columns']:4d} GF={r['global_fine_pct']:5.1f}% | "
            f"Polio-3 sero ARI={cm3['ari']:.3f} Pur={cm3['purity_pct']:5.1f}% NN={nn_pol:5.1f}% | "
            f"Polio->NPEV NN={pol_nn_is_npev}/{len(polio_only)}",
            flush=True,
        )

    p2_nrf, p2_rho = compute_13x13_matrices(REGIONS_13, p2_trees)

    # ------------------------------------------------------------------
    # 3C: Per-genome P1(VP1) vs P3(3D) vs 5UTR & 2C Sabin-vs-NPEV divergence
    # ------------------------------------------------------------------
    npev_ids = [v for v in p2_trees["VP1"]["comp_assign"] if p2_group4(v) == "NPEV-C"]
    recomb_rows = []
    class_buckets = defaultdict(list)

    def pat_d(reg, a, b):
        if a == b:
            return 0.0
        key = (a, b) if a < b else (b, a)
        return p2_trees[reg]["patristic"].get(key, None)

    def nt_pdist(reg, a, b):
        if a == b:
            return 0.0
        al = p2_trees[reg]["aligned_fasta"]
        if a not in al or b not in al:
            return None
        sa, sb = al[a], al[b]
        ov, diff = 0, 0
        for ca, cb in zip(sa, sb):
            if ca != "-" and cb != "-":
                ov += 1
                if ca != cb:
                    diff += 1
        return (diff / ov) if ov >= 30 else None

    for v in sorted(p2_trees["VP1"]["comp_assign"]):
        vt = meta[v]["virus_type"]
        cls = meta[v]["poliovirus_classification"] or "NPEV-C"
        if v in SABIN_BY_SERO.values():
            cls = "Sabin"
        if vt not in ("PV1", "PV2", "PV3"):
            continue
        sab = SABIN_BY_SERO[vt]
        d_5utr_sab = nt_pdist("5UTR", v, sab)
        d_vp1_sab = nt_pdist("VP1", v, sab)
        d_p1_sab = nt_pdist("P1", v, sab)
        d_2c_sab = nt_pdist("2C", v, sab)
        d_3d_sab = nt_pdist("3D", v, sab)
        d_p3_sab = nt_pdist("P3", v, sab)
        # Nearest NPEV-C in VP1 and in 3D (aligned nucleotide p-distance from SQUINT codon MSA)
        d_vp1_npev = min((nt_pdist("VP1", v, nv) for nv in npev_ids if nt_pdist("VP1", v, nv) is not None), default=None)
        d_3d_npev = min((nt_pdist("3D", v, nv) for nv in npev_ids if nt_pdist("3D", v, nv) is not None), default=None)
        # Recombination discordance index: (d_3D_sabin - d_VP1_sabin) and ratio
        delta_3d_vp1 = round(d_3d_sab - d_vp1_sab, 4) if (d_3d_sab is not None and d_vp1_sab is not None) else None
        ratio_3d_vp1 = round(d_3d_sab / max(0.005, d_vp1_sab), 3) if (d_3d_sab is not None and d_vp1_sab is not None) else None
        closer_npev_3d = (d_3d_npev < d_3d_sab) if (d_3d_npev is not None and d_3d_sab is not None) else False
        row = {
            "version": v,
            "serotype": vt,
            "classification": cls,
            "country": meta[v]["country"],
            "year": meta[v]["collection_year_earliest"],
            "d_5UTR_sabin": round(d_5utr_sab, 4) if d_5utr_sab is not None else None,
            "d_VP1_sabin": round(d_vp1_sab, 4) if d_vp1_sab is not None else None,
            "d_P1_sabin": round(d_p1_sab, 4) if d_p1_sab is not None else None,
            "d_2C_sabin": round(d_2c_sab, 4) if d_2c_sab is not None else None,
            "d_3D_sabin": round(d_3d_sab, 4) if d_3d_sab is not None else None,
            "d_P3_sabin": round(d_p3_sab, 4) if d_p3_sab is not None else None,
            "d_VP1_nearest_NPEV": round(d_vp1_npev, 4) if d_vp1_npev is not None else None,
            "d_3D_nearest_NPEV": round(d_3d_npev, 4) if d_3d_npev is not None else None,
            "delta_3D_minus_VP1": delta_3d_vp1,
            "ratio_3D_over_VP1": ratio_3d_vp1,
            "closer_to_NPEV_in_3D": closer_npev_3d,
        }
        recomb_rows.append(row)
        class_buckets[cls].append(row)

    print("\n=== 3C: Per-Class Poliovirus P1(VP1) vs P3(3D) & 5UTR Recombination Signature ===", flush=True)
    class_recomb_summary = {}
    for cls in ("Sabin", "nOPV", "nOPV-L", "Sabin-like", "iVDPV", "cVDPV", "cVDPV-n", "wild"):
        b = class_buckets.get(cls, [])
        if not b:
            continue
        med = lambda xs: round(sorted(xs)[len(xs) // 2], 4) if xs else None
        s = {
            "n": len(b),
            "med_d_5UTR_sabin": med([r["d_5UTR_sabin"] for r in b if r["d_5UTR_sabin"] is not None]),
            "med_d_VP1_sabin": med([r["d_VP1_sabin"] for r in b if r["d_VP1_sabin"] is not None]),
            "med_d_2C_sabin": med([r["d_2C_sabin"] for r in b if r["d_2C_sabin"] is not None]),
            "med_d_3D_sabin": med([r["d_3D_sabin"] for r in b if r["d_3D_sabin"] is not None]),
            "med_d_3D_nearest_NPEV": med([r["d_3D_nearest_NPEV"] for r in b if r["d_3D_nearest_NPEV"] is not None]),
            "med_delta_3D_minus_VP1": med([r["delta_3D_minus_VP1"] for r in b if r["delta_3D_minus_VP1"] is not None]),
            "frac_3D_ge_0.10": round(sum(1 for r in b if (r["d_3D_sabin"] or 0) >= 0.10) / len(b), 3),
            "frac_closer_NPEV_in_3D": round(sum(1 for r in b if r["closer_to_NPEV_in_3D"]) / len(b), 3),
        }
        class_recomb_summary[cls] = s
        print(
            f"  {cls:11s} (N={s['n']:2d}): med d_5UTR={s['med_d_5UTR_sabin']:.3f} "
            f"d_VP1={s['med_d_VP1_sabin']:.3f} d_2C={s['med_d_2C_sabin']:.3f} d_3D={s['med_d_3D_sabin']:.3f} | "
            f"delta(3D-VP1)={s['med_delta_3D_minus_VP1']:+.3f} | 3D>=0.10: {100*s['frac_3D_ge_0.10']:5.1f}% | "
            f"closer NPEV in 3D: {100*s['frac_closer_NPEV_in_3D']:5.1f}%",
            flush=True,
        )

    # Compute P1-internal vs P1-vs-P2/P3 mean nRF summary
    p1_set = ["VP4", "VP2", "VP3", "VP1"]
    p23_set = ["2A", "2B", "2C", "3A", "3B", "3C", "3D"]

    def block_mean(mat, rs1, rs2):
        vals = [mat[a][b] for a in rs1 for b in rs2 if a != b and mat[a][b] is not None]
        return round(sum(vals) / len(vals), 4) if vals else None

    nrf_summary = {
        "panel1_P1_within_nRF": block_mean(p1_nrf, p1_set, p1_set),
        "panel1_P23_within_nRF": block_mean(p1_nrf, p23_set, p23_set),
        "panel1_P1_vs_P23_nRF": block_mean(p1_nrf, p1_set, p23_set),
        "panel1_P1_within_rho": block_mean(p1_rho, p1_set, p1_set),
        "panel1_P1_vs_P23_rho": block_mean(p1_rho, p1_set, p23_set),
        "panel2_P1_within_nRF": block_mean(p2_nrf, p1_set, p1_set),
        "panel2_P23_within_nRF": block_mean(p2_nrf, p23_set, p23_set),
        "panel2_P1_vs_P23_nRF": block_mean(p2_nrf, p1_set, p23_set),
        "panel2_P1_within_rho": block_mean(p2_rho, p1_set, p1_set),
        "panel2_P23_within_rho": block_mean(p2_rho, p23_set, p23_set),
        "panel2_P1_vs_P23_rho": block_mean(p2_rho, p1_set, p23_set),
    }
    print("\n=== 13x13 Tree-Incongruence Summary ===", nrf_summary, flush=True)

    # Save CSVs & JSON
    all_stat_rows = [p1_res[r] for r in all_regs] + [p2_res[r] for r in all_regs]
    # Union of keys
    all_keys = []
    for row in all_stat_rows:
        for k in row:
            if k not in all_keys:
                all_keys.append(k)
    with open(os.path.join(TABLES_DIR, "tableE3_13region_stats.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=all_keys)
        w.writeheader()
        w.writerows(all_stat_rows)

    with open(os.path.join(TABLES_DIR, "tableE3b_panel2_nrf_matrix.csv"), "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["region"] + REGIONS_13)
        for ra in REGIONS_13:
            w.writerow([ra] + [p2_nrf[ra][rb] for rb in REGIONS_13])

    with open(os.path.join(TABLES_DIR, "tableE3c_recomb_per_genome.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(recomb_rows[0].keys()))
        w.writeheader()
        w.writerows(recomb_rows)

    with open(os.path.join(TABLES_DIR, "03_13region_recombination.json"), "w") as f:
        json.dump({
            "panel1_regions": p1_res,
            "panel2_regions": p2_res,
            "panel1_nrf_13x13": p1_nrf,
            "panel1_rho_13x13": p1_rho,
            "panel2_nrf_13x13": p2_nrf,
            "panel2_rho_13x13": p2_rho,
            "nrf_summary": nrf_summary,
            "class_recomb_summary": class_recomb_summary,
            "panel2_newicks": {r: p2_trees[r]["newick"] for r in ("5UTR", "VP1", "2C", "3D", "P1", "P3")},
        }, f, indent=2)
    print("Saved 03_13region_recombination.json, tableE3_13region_stats.csv, tableE3b_panel2_nrf_matrix.csv, tableE3c_recomb_per_genome.csv!")


if __name__ == "__main__":
    main()
