#!/usr/bin/env python3
"""Investigation 1: Whole-genome SQUINT --mode hybrid vs --mode dna vs MAFFT
(unsupervised 5' UTR / polyprotein ORF / 3' UTR discovery, frame integrity,
and 12-decoy specificity across 5UTR, VP1, and 3D).
"""
import csv
import json
import os
import subprocess
import tempfile
import time
from collections import Counter

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    TABLES_DIR,
    clustering_metrics,
    eval_msa_against_ref,
    find_mafft_bin,
    find_squint_bin,
    read_fa,
    read_fa_dict,
    write_fa,
)


def count_non_mod3_internal_gaps(aln: dict, ref_id: str, cds_start_1b: int, cds_end_1b: int) -> dict:
    """Count internal gap runs strictly inside the reference polyprotein CDS whose length % 3 != 0."""
    ref = aln[ref_id]
    nt = 0
    c_start, c_end = None, None
    for ci, ch in enumerate(ref):
        if ch != "-":
            nt += 1
            if nt == cds_start_1b:
                c_start = ci
            if nt == cds_end_1b:
                c_end = ci
                break
    total_runs = 0
    non_mod3 = 0
    total_gap_nt = 0
    for sid, seq in aln.items():
        sub = seq[c_start : c_end + 1]
        # Ignore leading/trailing gaps of this sequence within CDS
        s2 = sub.strip("-")
        i = 0
        while i < len(s2):
            if s2[i] == "-":
                j = i
                while j < len(s2) and s2[j] == "-":
                    j += 1
                gl = j - i
                total_runs += 1
                total_gap_nt += gl
                if gl % 3 != 0:
                    non_mod3 += 1
                i = j
            else:
                i += 1
    return {
        "cds_gap_runs": total_runs,
        "non_mod3_gap_runs": non_mod3,
        "frameshift_gap_pct": round(100.0 * non_mod3 / max(1, total_runs), 2),
        "cds_gap_nt": total_gap_nt,
    }


def main():
    sq_bin = find_squint_bin()
    mf_bin = find_mafft_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    os.makedirs(ARCHIVES_DIR, exist_ok=True)

    # Load metadata
    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r

    # Select balanced 12-genome 4-species full-genome subset (3 EV-A, 3 EV-B, 3 EV-C Sabin 1-3, 3 EV-D)
    # from panel6_hybrid_genomes so --mode hybrid runs cleanly in ~45-70s while spanning all 4 species!
    p6_full = read_fa(os.path.join(COHORT_DIR, "panel6_hybrid_genomes.full.fa"))
    p6_ref = read_fa_dict(os.path.join(COHORT_DIR, "panel6_hybrid_genomes.ref_full_aln.fa"))
    by_sp = {"EV-A": [], "EV-B": [], "EV-C": [], "EV-D": []}
    for h, s in p6_full:
        vid = h.split()[0]
        by_sp[meta[vid]["species"]].append((vid, s))
    sub12 = []
    for sp in ("EV-A", "EV-B", "EV-C", "EV-D"):
        if sp == "EV-C":
            sabs = [x for x in by_sp[sp] if x[0].startswith(("AY184219", "AY184220", "AY184221"))]
            sub12 += sabs[:3]
        else:
            sub12 += by_sp[sp][:3]
    sub12_ids = {x[0] for x in sub12}
    # Trim ref to sub12 and strip all-gap cols
    sub12_ref_raw = {k: p6_ref[k] for k in sub12_ids if k in p6_ref}
    L_r = len(next(iter(sub12_ref_raw.values())))
    keep_r = [i for i in range(L_r) if any(sub12_ref_raw[k][i] != "-" for k in sub12_ref_raw)]
    sub12_ref = {k: "".join(sub12_ref_raw[k][i] for i in keep_r) for k in sub12_ref_raw}
    # Also ensure input sequences match the exact poly-A-trimmed ungapped length of sub12_ref for fair pair-F1 eval
    sub12_eval_in = [(k, sub12_ref[k].replace("-", "")) for k in sorted(sub12_ref)]

    # Sabin 2 true CDS boundaries (1-based nt): 5UTR 1..747, CDS 748..7371, 3UTR 7372..7417
    S2_ID = "AY184220.1"
    CDS_START, CDS_END = 748, 7371

    hybrid_bench = []
    s2_coding_track = []

    with tempfile.TemporaryDirectory(prefix="ev_hyb_") as td:
        in_fa = os.path.join(td, "sub12.fa")
        write_fa(in_fa, sub12_eval_in)

        # 1. SQUINT --mode hybrid (save showcase .hdb!)
        h_json = os.path.join(td, "hybrid.json")
        h_hdb = os.path.join(ARCHIVES_DIR, "ev_4species_12genomes_hybrid.hdb")
        t0 = time.perf_counter()
        subprocess.run([sq_bin, in_fa, "--mode", "hybrid", "-T", "8", "-j", h_json, "--hdb", h_hdb], check=True, capture_output=True)
        dt_hyb = time.perf_counter() - t0
        jh = json.load(open(h_json))
        c0 = jh["components"][0]
        aln_hyb = {p[0]: p[1].upper() for p in c0["aligned_fasta"]}
        ev_hyb = eval_msa_against_ref(sub12_ref, aln_hyb)
        fs_hyb = count_non_mod3_internal_gaps(aln_hyb, S2_ID, CDS_START, CDS_END)

        # Extract unsupervised coding_posterior along Sabin 2 nt 1..len(S2)
        s2_aln = aln_hyb[S2_ID]
        cols_meta = c0["columns"]
        nt_idx = 0
        tp = fp = tn = fn = 0
        pred_cds_nts = []
        for ci, ch in enumerate(s2_aln):
            if ch != "-":
                nt_idx += 1
                cp = float(cols_meta[ci].get("coding_posterior", 0.0))
                sc = cols_meta[ci].get("scale", "")
                true_cod = CDS_START <= nt_idx <= CDS_END
                pred_cod = cp >= 0.50
                if true_cod and pred_cod: tp += 1
                elif not true_cod and pred_cod: fp += 1
                elif not true_cod and not pred_cod: tn += 1
                else: fn += 1
                if pred_cod:
                    pred_cds_nts.append(nt_idx)
                s2_coding_track.append((nt_idx, round(cp, 4), sc, int(true_cod)))

        # Largest contiguous coding run (50-nt smoothed) for start/stop boundary error
        win_cod = []
        for i in range(len(s2_coding_track)):
            lo, hi = max(0, i - 15), min(len(s2_coding_track), i + 16)
            m_cp = sum(x[1] for x in s2_coding_track[lo:hi]) / (hi - lo)
            win_cod.append(m_cp >= 0.50)
        best_run = (0, 0)
        i = 0
        while i < len(win_cod):
            if win_cod[i]:
                j = i
                while j < len(win_cod) and win_cod[j]:
                    j += 1
                if j - i > best_run[1] - best_run[0]:
                    best_run = (i + 1, j)
                i = j
            else:
                i += 1
        cod_prec = tp / max(1, tp + fp)
        cod_rec = tp / max(1, tp + fn)
        cod_f1 = 2 * cod_prec * cod_rec / max(1e-9, cod_prec + cod_rec)
        cod_spec = tn / max(1, tn + fp)
        orf_discovery = {
            "true_cds_start": CDS_START,
            "true_cds_end": CDS_END,
            "pred_cds_start": best_run[0],
            "pred_cds_end": best_run[1],
            "start_error_nt": best_run[0] - CDS_START,
            "end_error_nt": best_run[1] - CDS_END,
            "coding_precision": round(cod_prec, 4),
            "coding_recall": round(cod_rec, 4),
            "coding_specificity": round(cod_spec, 4),
            "coding_f1": round(cod_f1, 4),
            "mean_cp_5utr": round(sum(x[1] for x in s2_coding_track if x[0] < CDS_START) / (CDS_START - 1), 4),
            "mean_cp_cds": round(sum(x[1] for x in s2_coding_track if CDS_START <= x[0] <= CDS_END) / (CDS_END - CDS_START + 1), 4),
            "mean_cp_3utr": round(sum(x[1] for x in s2_coding_track if x[0] > CDS_END) / max(1, len(s2_coding_track) - CDS_END), 4),
        }
        print("Hybrid unsupervised ORF discovery:", orf_discovery, flush=True)

        hybrid_bench.append({
            "method": "squint_hybrid",
            "runtime_s": round(dt_hyb, 2),
            "num_components": jh["num_homology_components"],
            "num_columns": c0["num_columns"],
            "num_global_fine_cols": c0["num_global_fine_cols"],
            "net_gain_nats": round(jh["net_cohort_gain_nats"], 1),
            **ev_hyb,
            **fs_hyb,
        })

        # 2. SQUINT --mode dna (strict & max-f1)
        for sens in ("strict", "max-f1"):
            d_json = os.path.join(td, f"dna_{sens}.json")
            t0 = time.perf_counter()
            subprocess.run([sq_bin, in_fa, "--mode", "dna", "--sensitivity", sens, "-T", "8", "-j", d_json], check=True, capture_output=True)
            dt_d = time.perf_counter() - t0
            jd = json.load(open(d_json))
            cd0 = jd["components"][0]
            aln_d = {p[0]: p[1].upper() for p in cd0["aligned_fasta"]}
            ev_d = eval_msa_against_ref(sub12_ref, aln_d)
            fs_d = count_non_mod3_internal_gaps(aln_d, S2_ID, CDS_START, CDS_END)
            hybrid_bench.append({
                "method": f"squint_dna_{sens}",
                "runtime_s": round(dt_d, 2),
                "num_components": jd["num_homology_components"],
                "num_columns": cd0["num_columns"],
                "num_global_fine_cols": cd0["num_global_fine_cols"],
                "net_gain_nats": round(jd["net_cohort_gain_nats"], 1),
                **ev_d,
                **fs_d,
            })

        # 3. MAFFT --auto and MAFFT L-INS-i on the exact same 12 full genomes
        for m_lbl, m_args in [("mafft_auto", ["--auto"]), ("mafft_linsi", ["--localpair", "--maxiterate", "1000"])]:
            m_out = os.path.join(td, f"{m_lbl}.fa")
            t0 = time.perf_counter()
            p = subprocess.run([mf_bin, "--thread", "8", "--quiet"] + m_args + [in_fa], capture_output=True, text=True, check=True)
            dt_m = time.perf_counter() - t0
            with open(m_out, "w") as f:
                f.write(p.stdout)
            aln_m = read_fa_dict(m_out)
            ev_m = eval_msa_against_ref(sub12_ref, aln_m)
            fs_m = count_non_mod3_internal_gaps(aln_m, S2_ID, CDS_START, CDS_END)
            hybrid_bench.append({
                "method": m_lbl,
                "runtime_s": round(dt_m, 2),
                "num_components": 1,
                "num_columns": len(next(iter(aln_m.values()))),
                "num_global_fine_cols": len(next(iter(aln_m.values()))),
                "net_gain_nats": 0.0,
                **ev_m,
                **fs_m,
            })

        for r in hybrid_bench:
            print(
                f"  {r['method']:18s} t={r['runtime_s']:5.2f}s cols={r['num_columns']:5d} "
                f"P={r['pair_precision']:.3f} R={r['pair_recall']:.3f} F1={r['pair_f1']:.3f} TC={r['exact_col_tc']:.3f} "
                f"non_mod3_gaps={r['non_mod3_gap_runs']}/{r['cds_gap_runs']} ({r['frameshift_gap_pct']:.1f}%)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # Experiment 1B: 12-Decoy Specificity Benchmark (64 real EV-A/B/C/D + 12 decoys)
        # ------------------------------------------------------------------
        decoy_rows = []
        for reg, sq_mode in [("5UTR", "dna"), ("VP1", "codon"), ("3D", "codon")]:
            dec_fa = os.path.join(COHORT_DIR, f"panel1_decoy_{reg}.fa")
            dj_path = os.path.join(td, f"dec_{reg}.json")
            t0 = time.perf_counter()
            subprocess.run([sq_bin, dec_fa, "--mode", sq_mode, "-T", "8", "-j", dj_path], check=True, capture_output=True)
            dt_sq = time.perf_counter() - t0
            dj = json.load(open(dj_path))
            fp_real_dec = 0
            dec_singletons = 0
            real_true, real_pred = [], []
            for ci, comp in enumerate(dj["components"]):
                ids = comp["sequence_ids"]
                has_real = any(not s.startswith(("DECOY_REV|", "DECOY_SHUF|")) for s in ids)
                for s in ids:
                    if s.startswith(("DECOY_REV|", "DECOY_SHUF|")):
                        if has_real:
                            fp_real_dec += 1
                        if len(ids) == 1:
                            dec_singletons += 1
                    else:
                        real_true.append(meta[s]["species"])
                        real_pred.append(ci)
            cm = clustering_metrics(real_true, real_pred)
            real_comps = len(set(real_pred))
            decoy_rows.append({
                "region": reg,
                "mode": sq_mode,
                "method": f"squint_{sq_mode}",
                "runtime_s": round(dt_sq, 2),
                "total_components": dj["num_homology_components"],
                "real_components": real_comps,
                "real_decoy_fp": fp_real_dec,
                "decoy_singletons": dec_singletons,
                "decoy_total": 12,
                "species_purity_pct": cm["purity_pct"],
                "species_ari": cm["ari"],
                "species_nmi": cm["nmi"],
            })

            # MAFFT L-INS-i on the exact same 76-seq decoy pool (force-aligns all 76 into 1 MSA!)
            t0 = time.perf_counter()
            p = subprocess.run([mf_bin, "--thread", "8", "--quiet", "--localpair", "--maxiterate", "1000", dec_fa], capture_output=True, text=True, check=True)
            dt_mf = time.perf_counter() - t0
            mf_cols = len(p.stdout.split(">")[1].split("\n", 1)[1].replace("\n", ""))
            decoy_rows.append({
                "region": reg,
                "mode": "nt",
                "method": "mafft_linsi",
                "runtime_s": round(dt_mf, 2),
                "total_components": 1,
                "real_components": 1,
                "real_decoy_fp": 12,
                "decoy_singletons": 0,
                "decoy_total": 12,
                "species_purity_pct": 25.0,
                "species_ari": 0.0,
                "species_nmi": 0.0,
                "mafft_forced_cols": mf_cols,
            })
            print(
                f"  Decoy {reg:4s} ({sq_mode:5s}): SQ t={dt_sq:.2f}s real_comps={real_comps} "
                f"FP={fp_real_dec}/12 sing={dec_singletons}/12 sp_pur={cm['purity_pct']:.1f}% ARI={cm['ari']:.3f} | "
                f"MAFFT t={dt_mf:.2f}s FP=12/12 ({mf_cols} cols)",
                flush=True,
            )

    # Save outputs
    with open(os.path.join(TABLES_DIR, "tableE1_hybrid_and_modes.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(hybrid_bench[0].keys()))
        w.writeheader()
        w.writerows(hybrid_bench)
    with open(os.path.join(TABLES_DIR, "tableE1b_decoy_specificity.csv"), "w", newline="") as f:
        keys = ["region", "mode", "method", "runtime_s", "total_components", "real_components", "real_decoy_fp", "decoy_singletons", "decoy_total", "species_purity_pct", "species_ari", "species_nmi"]
        w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore")
        w.writeheader()
        w.writerows(decoy_rows)
    with open(os.path.join(TABLES_DIR, "01_hybrid_and_modes.json"), "w") as f:
        json.dump({
            "hybrid_benchmark": hybrid_bench,
            "unsupervised_orf_discovery": orf_discovery,
            "sabin2_coding_track": s2_coding_track,
            "decoy_specificity": decoy_rows,
        }, f, indent=2)
    print("Saved 01_hybrid_and_modes.json, tableE1_hybrid_and_modes.csv, tableE1b_decoy_specificity.csv!")


if __name__ == "__main__":
    main()
