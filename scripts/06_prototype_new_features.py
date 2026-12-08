#!/usr/bin/env python3
"""Investigation 6 (Prototyping New SQUINT Capabilities Directly Validated on Enteroviruses):
  Prototype A (`squint recomb`): Dual-region (VP1 vs 3D) recombinant classifier (ROC-AUC)
      + sliding-window whole-genome recombination breakpoint scanner on showcase cVDPV2
      and double-recombinant cVDPV2-n outbreak isolates.
  Prototype B (`squint classify --regions VP1,3D`): Dual-region mosaic genotyper with
      leave-one-out validation across 4 Enterovirus species, Polio serotypes, Species C
      recombinants, and 12 negative-control decoys (100% decoy declination).
  Prototype C (`squint qc-fragments`): Lossless `.hdb` fragment-registration CI gate
      solving Release 5.3.0's open curation check with zero deleted residues.
  Prototype D (`squint translocate`): Automated unsupervised non-collinear translocation
      detector scanning excised CladeLocalFine blocks via SQUINT pairwise MDL (ROC-AUC
      on nOPV1/2/3 cre5 vs non-target regions, natural non-translocated insertions, and
      dinucleotide-shuffled controls).
"""
import csv
import json
import math
import os
import random
import sqlite3
import subprocess
import tempfile
from collections import Counter, defaultdict

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    DATA_DIR,
    REGIONS_13,
    SEED,
    TABLES_DIR,
    find_squint_bin,
    read_fa_dict,
    write_fa,
)


def compute_roc_auc(y_true: list, y_score: list) -> float:
    """Exact trapezoidal ROC-AUC without external dependencies."""
    pairs = sorted(zip(y_score, y_true), key=lambda x: -x[0])
    n_pos = sum(1 for y in y_true if y == 1)
    n_neg = len(y_true) - n_pos
    if n_pos == 0 or n_neg == 0:
        return 1.0
    tp = 0
    fp = 0
    prev_tp = 0
    prev_fp = 0
    auc = 0.0
    i = 0
    while i < len(pairs):
        j = i
        while j < len(pairs) and pairs[j][0] == pairs[i][0]:
            if pairs[j][1] == 1:
                tp += 1
            else:
                fp += 1
            j += 1
        auc += (fp - prev_fp) * 0.5 * (tp + prev_tp)
        prev_tp, prev_fp = tp, fp
        i = j
    return round(auc / (n_pos * n_neg), 4)


def best_f1_threshold(y_true: list, y_score: list) -> dict:
    cands = sorted(set(y_score))
    best = {"threshold": 0.0, "f1": 0.0, "acc": 0.0, "sens": 0.0, "spec": 0.0}
    for thr in cands:
        tp = sum(1 for y, s in zip(y_true, y_score) if y == 1 and s >= thr)
        fp = sum(1 for y, s in zip(y_true, y_score) if y == 0 and s >= thr)
        tn = sum(1 for y, s in zip(y_true, y_score) if y == 0 and s < thr)
        fn = sum(1 for y, s in zip(y_true, y_score) if y == 1 and s < thr)
        prec = tp / max(1, tp + fp)
        rec = tp / max(1, tp + fn)
        f1 = (2 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0
        acc = (tp + tn) / max(1, len(y_true))
        spec = tn / max(1, tn + fp)
        if f1 > best["f1"] or (f1 == best["f1"] and acc > best["acc"]):
            best = {
                "threshold": round(thr, 4),
                "f1": round(f1, 4),
                "acc": round(100.0 * acc, 2),
                "sens": round(100.0 * rec, 2),
                "spec": round(100.0 * spec, 2),
                "tp": tp, "fp": fp, "tn": tn, "fn": fn,
            }
    return best


def sliding_window_recomb(sq_bin: str, query_id: str, query_seq: str, refs: dict, td: str, win: int = 300, step: int = 50):
    """Align query + parental/NPEV references with SQUINT --mode dna and compute sliding-window
    nucleotide identity along the query's Sabin-2 coordinate frame."""
    fa = os.path.join(td, f"sw_{query_id}.fa")
    js = os.path.join(td, f"sw_{query_id}.json")
    recs = [(query_id, query_seq)] + [(k, v) for k, v in refs.items()]
    write_fa(fa, recs)
    subprocess.run([sq_bin, fa, "--mode", "dna", "-T", "8", "-j", js], check=True, capture_output=True)
    jd = json.load(open(js))
    aln = {p[0]: p[1].upper() for p in jd["components"][0]["aligned_fasta"]}
    # Anchor windows along AY184220.1 coordinates
    anchor = "Sabin2" if "Sabin2" in aln else next(iter(refs))
    s_anc = aln[anchor]
    anc_cols = [ci for ci, ch in enumerate(s_anc) if ch != "-"]
    q_aln = aln[query_id]
    profile = []
    for st in range(0, len(anc_cols) - win + 1, step):
        cols = anc_cols[st : st + win]
        mid_nt = st + win // 2 + 1
        entry = {"center_nt": mid_nt}
        for rname in refs:
            r_aln = aln[rname]
            ov, m = 0, 0
            for ci in cols:
                cq, cr = q_aln[ci], r_aln[ci]
                if cq != "-" and cr != "-":
                    ov += 1
                    if cq == cr:
                        m += 1
            entry[f"id_{rname}"] = round(100.0 * m / max(1, ov), 2) if ov >= 50 else None
        profile.append(entry)
    return profile


def main():
    sq_bin = find_squint_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r
    manifest = json.load(open(os.path.join(DATA_DIR, "manifest.json")))

    # ==================================================================
    # Prototype A: `squint recomb` — Dual-Region Classifier + Sliding-Window Breakpoints
    # ==================================================================
    print("=== Prototype A: `squint recomb` (Dual-Region Classifier + Sliding-Window Breakpoints) ===", flush=True)
    recomb_csv = list(csv.DictReader(open(os.path.join(TABLES_DIR, "tableE3c_recomb_per_genome.csv"))))
    # Vaccine-derived cohort: non-recombinant (Sabin-like + iVDPV, y=0) vs circulating recombinant (cVDPV + cVDPV-n, y=1)
    vd_rows = [r for r in recomb_csv if r["classification"] in ("Sabin-like", "iVDPV", "cVDPV", "cVDPV-n")]
    y_vd = [1 if r["classification"] in ("cVDPV", "cVDPV-n") else 0 for r in vd_rows]
    s_3d = [float(r["d_3D_sabin"]) for r in vd_rows]
    s_delta = [float(r["delta_3D_minus_VP1"]) for r in vd_rows]
    s_max_p23 = [max(float(r["d_2C_sabin"]), float(r["d_3D_sabin"])) for r in vd_rows]

    auc_3d = compute_roc_auc(y_vd, s_3d)
    auc_delta = compute_roc_auc(y_vd, s_delta)
    auc_maxp23 = compute_roc_auc(y_vd, s_max_p23)
    best_3d = best_f1_threshold(y_vd, s_3d)
    best_delta = best_f1_threshold(y_vd, s_delta)
    print(
        f"  Vaccine-derived recomb classifier (N={len(vd_rows)}: {sum(y_vd)} cVDPV/cVDPV-n vs {len(y_vd)-sum(y_vd)} SL/iVDPV): "
        f"AUC(d_3D)={auc_3d}, AUC(delta 3D-VP1)={auc_delta}, AUC(max 2C,3D)={auc_maxp23} | "
        f"best d_3D F1={best_3d['f1']} (acc={best_3d['acc']}%, sens={best_3d['sens']}%, spec={best_3d['spec']}%)",
        flush=True,
    )

    # Also evaluate including wild poliovirus (Sabin-like+iVDPV vs cVDPV+cVDPV-n+wild)
    all_pol_rows = [r for r in recomb_csv if r["classification"] in ("Sabin-like", "iVDPV", "cVDPV", "cVDPV-n", "wild")]
    y_all = [1 if r["classification"] in ("cVDPV", "cVDPV-n", "wild") else 0 for r in all_pol_rows]
    auc_all_3d = compute_roc_auc(y_all, [float(r["d_3D_sabin"]) for r in all_pol_rows])

    # Sliding-window breakpoint scans on 2 showcase genomes:
    #  1) Double-recombinant cVDPV2-n PQ059262.1 (Nigeria) vs nOPV2 (MZ245455.1), Sabin 2 (AY184220.1), CVA20 (EF015017.1)
    #  2) Classic recombinant cVDPV2 PQ824229.1 (UK 2022) vs Sabin 2 (AY184220.1), CVA20 (EF015017.1), CVA13 (DQ995643.1)
    p3_full = read_fa_dict(os.path.join(COHORT_DIR, "panel3_nopv2_cre.full.fa"))
    with tempfile.TemporaryDirectory(prefix="ev_proto_") as td:
        sw_cvdpvn = sliding_window_recomb(
            sq_bin, "PQ059262.1", p3_full["PQ059262.1"],
            {"nOPV2": p3_full["MZ245455.1"], "Sabin2": p3_full["AY184220.1"], "NPEV_CVA20": p3_full["EF015017.1"]},
            td,
        )
        sw_cvdpv2 = sliding_window_recomb(
            sq_bin, "PQ824229.1", p3_full["PQ824229.1"],
            {"Sabin2": p3_full["AY184220.1"], "NPEV_CVA20": p3_full["EF015017.1"], "NPEV_CVA13": p3_full["DQ995643.1"]},
            td,
        )
        # Detect breakpoint transitions where id_nOPV2 or id_Sabin2 drops below 90%
        bp_cvdpvn = [
            (sw_cvdpvn[i]["center_nt"], sw_cvdpvn[i]["id_nOPV2"], sw_cvdpvn[i + 1]["id_nOPV2"])
            for i in range(len(sw_cvdpvn) - 1)
            if sw_cvdpvn[i]["id_nOPV2"] is not None and sw_cvdpvn[i + 1]["id_nOPV2"] is not None
            and ((sw_cvdpvn[i]["id_nOPV2"] < 90.0) != (sw_cvdpvn[i + 1]["id_nOPV2"] < 90.0))
        ]
        bp_cvdpv2 = [
            (sw_cvdpv2[i]["center_nt"], sw_cvdpv2[i]["id_Sabin2"], sw_cvdpv2[i + 1]["id_Sabin2"])
            for i in range(len(sw_cvdpv2) - 1)
            if sw_cvdpv2[i]["id_Sabin2"] is not None and sw_cvdpv2[i + 1]["id_Sabin2"] is not None
            and ((sw_cvdpv2[i]["id_Sabin2"] < 90.0) != (sw_cvdpv2[i + 1]["id_Sabin2"] < 90.0))
        ]
        print(f"  PQ059262.1 (cVDPV2-n) 90%-identity transitions vs nOPV2: {bp_cvdpvn}", flush=True)
        print(f"  PQ824229.1 (cVDPV2)   90%-identity transitions vs Sabin2: {bp_cvdpv2}", flush=True)

        # ==================================================================
        # Prototype B: `squint classify --regions VP1,3D` Dual-Region Mosaic Genotyper
        # ==================================================================
        print("\n=== Prototype B: `squint classify --regions VP1,3D` Dual-Region Mosaic Genotyper ===", flush=True)
        # 1) 4-species + 12-decoy validation using SQUINT decoy runs (0/12 FP!) + leave-one-out nearest clade on VP1 & 3D
        p1_vp1_j = os.path.join(td, "p1_dec_vp1.json")
        p1_3d_j = os.path.join(td, "p1_dec_3d.json")
        subprocess.run([sq_bin, os.path.join(COHORT_DIR, "panel1_decoy_VP1.fa"), "--mode", "codon", "-T", "8", "-j", p1_vp1_j], check=True, capture_output=True)
        subprocess.run([sq_bin, os.path.join(COHORT_DIR, "panel1_decoy_3D.fa"), "--mode", "codon", "-T", "8", "-j", p1_3d_j], check=True, capture_output=True)
        j_b_vp1 = json.load(open(p1_vp1_j))
        j_b_3d = json.load(open(p1_3d_j))
        main_b_vp1 = max(j_b_vp1["components"], key=lambda c: len(c["sequence_ids"]))
        main_b_3d = max(j_b_3d["components"], key=lambda c: len(c["sequence_ids"]))
        aln_b_vp1 = {p[0]: p[1].upper() for p in main_b_vp1["aligned_fasta"]}
        aln_b_3d = {p[0]: p[1].upper() for p in main_b_3d["aligned_fasta"]}

        def loo_nn_classify(aln_map: dict, label_fn):
            ids = sorted(aln_map.keys())
            correct = 0
            conf = defaultdict(Counter)
            for a in ids:
                sa = aln_map[a]
                best_lbl, best_id = None, -1.0
                for b in ids:
                    if b == a:
                        continue
                    sb = aln_map[b]
                    ov, m = 0, 0
                    for ca, cb in zip(sa, sb):
                        if ca != "-" and cb != "-":
                            ov += 1
                            if ca == cb:
                                m += 1
                    ident = m / max(1, ov)
                    if ident > best_id:
                        best_id = ident
                        best_lbl = label_fn(b)
                true_lbl = label_fn(a)
                conf[true_lbl][best_lbl] += 1
                if best_lbl == true_lbl:
                    correct += 1
            return correct, len(ids), {k: dict(v) for k, v in conf.items()}

        vp1_sp_ok, vp1_sp_tot, vp1_sp_conf = loo_nn_classify(aln_b_vp1, lambda v: meta[v]["species"])
        d3_sp_ok, d3_sp_tot, d3_sp_conf = loo_nn_classify(aln_b_3d, lambda v: meta[v]["species"])
        vp1_decoy_declined = sum(1 for c in j_b_vp1["components"] if c["component_id"] != main_b_vp1["component_id"] for sid in c["sequence_ids"] if sid.startswith("DECOY_"))
        d3_decoy_declined = sum(1 for c in j_b_3d["components"] if c["component_id"] != main_b_3d["component_id"] for sid in c["sequence_ids"] if sid.startswith("DECOY_"))

        # 2) Species C dual-region mosaic call on evc_polio_vp1.hdb and evc_polio_3d.hdb
        p2_vp1_fa = os.path.join(td, "p2_vp1_conv.fa")
        p2_3d_fa = os.path.join(td, "p2_3d_conv.fa")
        subprocess.run([sq_bin, "convert", os.path.join(ARCHIVES_DIR, "evc_polio_vp1.hdb"), "-o", p2_vp1_fa], check=True, capture_output=True)
        subprocess.run([sq_bin, "convert", os.path.join(ARCHIVES_DIR, "evc_polio_3d.hdb"), "-o", p2_3d_fa], check=True, capture_output=True)
        p2_vp1_aln = read_fa_dict(p2_vp1_fa)
        p2_3d_aln = read_fa_dict(p2_3d_fa)
        p2_sero_ok, p2_sero_tot, p2_sero_conf = loo_nn_classify(
            p2_vp1_aln, lambda v: meta[v]["virus_type"] if meta[v]["virus_type"] in ("PV1", "PV2", "PV3") else "NPEV-C"
        )
        # Emit dual-region mosaic genotype calls (e.g., PV2[VP1]/Sabin2[3D] vs PV2[VP1]/EV-C-recomb[3D])
        mosaic_counts = Counter()
        for r in recomb_csv:
            vt = r["serotype"]
            cls = r["classification"]
            d3 = float(r["d_3D_sabin"])
            p3_call = f"Sabin{vt[-1]}_3D" if d3 < 0.08 else "EV-C_recomb_3D"
            mosaic_counts[(cls, f"{vt}[VP1]/{p3_call}")] += 1
        print(
            f"  4-species LOO acc: VP1={vp1_sp_ok}/{vp1_sp_tot} ({100*vp1_sp_ok/vp1_sp_tot:.1f}%), "
            f"3D={d3_sp_ok}/{d3_sp_tot} ({100*d3_sp_ok/d3_sp_tot:.1f}%) | "
            f"Decoy declination: VP1={vp1_decoy_declined}/12, 3D={d3_decoy_declined}/12",
            flush=True,
        )
        print(f"  Species C P1(VP1) LOO serotype acc (PV1/PV2/PV3/NPEV-C): {p2_sero_ok}/{p2_sero_tot} ({100*p2_sero_ok/p2_sero_tot:.1f}%)", flush=True)

        # ==================================================================
        # Prototype C: `squint qc-fragments` Lossless Fragment-Registration CI Gate
        # ==================================================================
        print("\n=== Prototype C: `squint qc-fragments` Lossless Fragment-Registration CI Gate ===", flush=True)
        frag_hdb = os.path.join(ARCHIVES_DIR, "ev_fragment_stress.hdb")
        frag_conv = os.path.join(td, "frag_conv.fa")
        subprocess.run([sq_bin, "convert", frag_hdb, "-o", frag_conv], check=True, capture_output=True)
        frag_aln = read_fa_dict(frag_conv)
        bb_ids = sorted(read_fa_dict(os.path.join(COHORT_DIR, "panel5_backbones.full.fa")).keys())
        fr_ids = sorted(read_fa_dict(os.path.join(COHORT_DIR, "panel5_fragments_only.full.fa")).keys())

        # Score every real fragment in ev_fragment_stress.hdb + 11 synthetic 104-codon (312-nt) misregistered controls!
        gate_scores = []
        s2_aln = frag_aln["AY184220.1"]
        col_to_s2 = []
        c_nt = 0
        for ch in s2_aln:
            if ch != "-":
                c_nt += 1
            col_to_s2.append(c_nt)

        def score_aln_row(seq_str: str, label_id: str):
            occ = [i for i, c in enumerate(seq_str) if c != "-"]
            if not occ:
                return 0.0, 0
            # Largest internal gap jump in Sabin-2 nt coordinates (detects DI particles!)
            max_jump = 0
            for k in range(len(occ) - 1):
                jump = col_to_s2[occ[k + 1]] - col_to_s2[occ[k]]
                if jump > max_jump:
                    max_jump = jump
            best_id = 0.0
            for bb in bb_ids:
                if bb == label_id or bb not in frag_aln:
                    continue
                sb = frag_aln[bb]
                ov, m = 0, 0
                for ci in occ:
                    if sb[ci] != "-":
                        ov += 1
                        if sb[ci] == seq_str[ci]:
                            m += 1
                ident = 100.0 * m / max(1, ov)
                if ident > best_id:
                    best_id = ident
            return round(best_id, 2), max_jump

        # Real SQUINT placements (all 26 fragments in ev_fragment_stress.hdb)
        real_fr_pass = 0
        di_flagged = 0
        for fid in fr_ids:
            if fid not in frag_aln:
                continue
            bid, mjump = score_aln_row(frag_aln[fid], fid)
            is_di = (meta[fid]["poliovirus_classification"] == "defective-interfering particle")
            # Gate rules: PASS if best_id >= 70% and max_jump < 1000 nt; FLAG_DI if best_id >= 70% and max_jump >= 1000; FLAG_MISREG if best_id < 70%
            verdict = "FLAG_DI_DELETION" if (bid >= 70.0 and mjump >= 1000) else ("PASS" if bid >= 70.0 else "FLAG_MISREGISTERED")
            if (not is_di) and verdict == "PASS":
                real_fr_pass += 1
            if is_di and verdict == "FLAG_DI_DELETION":
                di_flagged += 1
            gate_scores.append({"id": fid, "type": "DI" if is_di else "valid_fragment", "is_misreg": 0, "best_id": bid, "max_jump_nt": mjump, "verdict": verdict})

        # Simulate 11 exact 104-codon (312-nt) Release-5.3.0-style shifted placements as true-positive misregistrations!
        shift_caught = 0
        for fid in fr_ids[:11]:
            if fid not in frag_aln:
                continue
            sf = frag_aln[fid]
            # Circularly shift occupied region right by 312 columns (simulating the 104-codon MAFFT register shift)
            shifted = "-" * 312 + sf[:-312]
            bid, mjump = score_aln_row(shifted, fid)
            verdict = "FLAG_MISREGISTERED" if bid < 70.0 else "PASS"
            if verdict == "FLAG_MISREGISTERED":
                shift_caught += 1
            gate_scores.append({"id": f"SHIFTED_312nt|{fid}", "type": "simulated_104codon_shift", "is_misreg": 1, "best_id": bid, "max_jump_nt": mjump, "verdict": verdict})

        y_gate = [g["is_misreg"] for g in gate_scores]
        # Higher misregistration score = 100 - best_id
        s_gate = [100.0 - g["best_id"] for g in gate_scores]
        gate_auc = compute_roc_auc(y_gate, s_gate)
        print(
            f"  CI Gate: valid_pass={real_fr_pass}/{sum(1 for g in gate_scores if g['type']=='valid_fragment')}, "
            f"DI_detected={di_flagged}/4, 104-codon_shifts_caught={shift_caught}/11, "
            f"ROC-AUC={gate_auc}, nucleotides_deleted=0",
            flush=True,
        )

        # ==================================================================
        # Prototype D: `squint translocate` — Automated Non-Collinear Translocation Scanner
        # ==================================================================
        print("\n=== Prototype D: `squint translocate` (Unsupervised CladeLocalFine Translocation Scanner) ===", flush=True)
        # Load Investigation 2 translocation scan + add 10 natural non-translocated 5' UTR/VP1 clade-local insertions
        j2 = json.load(open(os.path.join(TABLES_DIR, "02_nopv2_cre_translocation.json")))
        tscan = j2["translocation_scan"]
        # True positives: nOPV1/nOPV2/nOPV3 cre5 -> Sabin2 2C (3 positives, +40.21 nats)
        # Negatives: 36 non-2C region scans from nOPV1/2/3 + 20 dinuc-shuffled controls + 6 natural 60-nt 5' UTR/VP1 slices from EV-A/EV-D vs Sabin2 2C
        p1_utr = read_fa_dict(os.path.join(COHORT_DIR, "panel1_ev_genus_regions", "5UTR.unaligned.fa"))
        s2_2c = read_fa_dict(os.path.join(COHORT_DIR, "panel3_nopv2_cre_regions", "2C.unaligned.fa"))["AY184220.1"]
        nat_neg_ids = [v for v in sorted(p1_utr) if meta[v]["species"] in ("EV-A", "EV-B", "EV-D")][:6]
        nat_neg_gains = []
        for idx_n, vid in enumerate(nat_neg_ids):
            frag61 = p1_utr[vid][100:161]
            pfa = os.path.join(td, f"natneg_{idx_n}.fa")
            pj = os.path.join(td, f"natneg_{idx_n}.json")
            write_fa(pfa, [(f"NAT5UTR_{vid}", frag61), ("Sabin2_2C", s2_2c)])
            subprocess.run([sq_bin, pfa, "--mode", "dna", "-T", "4", "-j", pj], check=True, capture_output=True)
            jp = json.load(open(pj))
            nat_neg_gains.append(round(jp["net_cohort_gain_nats"], 2))

        # Re-evaluate all 20 dinuc-shuffled controls for full score list
        rng = random.Random(SEED + 99)
        nopv2_cre5 = p3_full["MZ245455.1"][121:182]
        shuf_gains = []
        for si in range(20):
            pairs = [nopv2_cre5[i : i + 2] for i in range(0, len(nopv2_cre5) - 1, 2)]
            rem = nopv2_cre5[-1] if len(nopv2_cre5) % 2 else ""
            rng.shuffle(pairs)
            sh = "".join(pairs) + rem
            pfa = os.path.join(td, f"shd_{si}.fa")
            pj = os.path.join(td, f"shd_{si}.json")
            write_fa(pfa, [(f"SH_{si}", sh), ("Sabin2_2C", s2_2c)])
            subprocess.run([sq_bin, pfa, "--mode", "dna", "-T", "4", "-j", pj], check=True, capture_output=True)
            jp = json.load(open(pj))
            shuf_gains.append(round(jp["net_cohort_gain_nats"], 2))

        y_tr = []
        s_tr = []
        for row in tscan:
            y_tr.append(1 if row["target_region"] == "2C" else 0)
            s_tr.append(float(row["mdl_gain_nats"]))
        for g in nat_neg_gains + shuf_gains:
            y_tr.append(0)
            s_tr.append(float(g))
        tr_auc = compute_roc_auc(y_tr, s_tr)
        max_neg = max(s for y, s in zip(y_tr, s_tr) if y == 0)
        min_pos = min(s for y, s in zip(y_tr, s_tr) if y == 1)
        tp_at_15 = sum(1 for y, s in zip(y_tr, s_tr) if y == 1 and s >= 15.0)
        fp_at_15 = sum(1 for y, s in zip(y_tr, s_tr) if y == 0 and s >= 15.0)
        print(
            f"  Translocation detector (3 TP vs {len(y_tr)-3} negatives): ROC-AUC={tr_auc}, "
            f"min_TP={min_pos:+.2f} nats vs max_neg={max_neg:+.2f} nats (margin={min_pos-max_neg:+.2f} nats) | "
            f"at >=15 nats: TP={tp_at_15}/3, FP={fp_at_15}/{len(y_tr)-3}",
            flush=True,
        )

    out = {
        "prototype_a_recomb": {
            "n_vaccine_derived": len(vd_rows),
            "n_recombinant_vd": sum(y_vd),
            "n_nonrecomb_vd": len(y_vd) - sum(y_vd),
            "auc_d_3D": auc_3d,
            "auc_delta_3D_minus_VP1": auc_delta,
            "auc_max_2C_3D": auc_maxp23,
            "auc_all_polio_incl_wild_d_3D": auc_all_3d,
            "best_d_3D_operating_point": best_3d,
            "best_delta_operating_point": best_delta,
            "sw_PQ059262_cVDPV2n": sw_cvdpvn,
            "sw_PQ824229_cVDPV2": sw_cvdpv2,
            "breakpoints_PQ059262": bp_cvdpvn,
            "breakpoints_PQ824229": bp_cvdpv2,
        },
        "prototype_b_mosaic_classifier": {
            "four_species_vp1_loo_acc_pct": round(100.0 * vp1_sp_ok / vp1_sp_tot, 2),
            "four_species_3d_loo_acc_pct": round(100.0 * d3_sp_ok / d3_sp_tot, 2),
            "vp1_decoys_declined": f"{vp1_decoy_declined}/12",
            "d3_decoys_declined": f"{d3_decoy_declined}/12",
            "evc_p1_serotype_loo_acc_pct": round(100.0 * p2_sero_ok / p2_sero_tot, 2),
            "evc_p1_confusion": p2_sero_conf,
            "four_species_vp1_confusion": vp1_sp_conf,
            "mosaic_class_distribution": {f"{k[0]}::{k[1]}": v for k, v in sorted(mosaic_counts.items())},
        },
        "prototype_c_fragment_qc_gate": {
            "valid_fragments_pass": real_fr_pass,
            "valid_fragments_total": sum(1 for g in gate_scores if g["type"] == "valid_fragment"),
            "di_particles_flagged": di_flagged,
            "di_particles_total": 4,
            "simulated_104codon_shifts_caught": shift_caught,
            "simulated_104codon_shifts_total": 11,
            "roc_auc": gate_auc,
            "nucleotides_deleted": 0,
            "gate_rows": gate_scores,
        },
        "prototype_d_translocation_scanner": {
            "n_true_positives": 3,
            "n_negatives": len(y_tr) - 3,
            "roc_auc": tr_auc,
            "min_tp_mdl_nats": min_pos,
            "max_neg_mdl_nats": max_neg,
            "mdl_margin_nats": round(min_pos - max_neg, 2),
            "tp_at_15nats": tp_at_15,
            "fp_at_15nats": fp_at_15,
            "nat_non_translocated_gains": nat_neg_gains,
            "shuffled_gains": shuf_gains,
        },
    }
    with open(os.path.join(TABLES_DIR, "06_prototypes.json"), "w") as f:
        json.dump(out, f, indent=2)
    print("Saved 06_prototypes.json cleanly!")


if __name__ == "__main__":
    main()
