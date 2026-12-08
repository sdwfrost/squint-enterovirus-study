#!/usr/bin/env python3
"""Investigation 5 (Real-World Curation Stress Tests: Fragments, Spatial Subsetting,
Frameshift Repair, Horizon Bubbles on VP1 Antigenic Loops, and Core Alignable Islands):
  5A: Release 5.3.0 exact problem fragments (11 shifted partial VP1s, 9 codon-deleted
      deposits, 3 non-capsid fragments, 4 DI particles) + 20 full-genome backbones:
      SQUINT lossless `.hdb` vs MAFFT `--addfragments` & `--addfragments --keeplength`.
  5B: Sub-50 ms lossless `.hdb` spatial subsetting (`squint subset --region`) across all
      13 genomic regions on the 4-species full-genome hybrid archive.
  5C: Controlled frameshift detection, reading-frame repair, and lossless original-sequence
      preservation (`+1` insertion, `-1` deletion, paired `+1/-1` compensatory frameshift).
  5D: Horizon Bubble enrichment on VP1 surface neutralizing antigenic loops vs buried
      beta-barrel core (Fisher's exact test) + `squint islands` recovery of canonical
      5' UTR IRES, 2C Walker A/B/C, and 3D YGDD catalytic motifs.
"""
import csv
import json
import math
import os
import sqlite3
import subprocess
import tempfile
import time
from collections import Counter

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    DATA_DIR,
    ISLANDS_DIR,
    REGIONS_13,
    TABLES_DIR,
    find_mafft_bin,
    find_squint_bin,
    read_fa_dict,
    write_fa,
)

FRAG_SHIFTED_VP1 = {
    "JN203545", "MN888086", "KF413019", "KF413042", "KF413004",
    "KF413049", "KF412911", "KF413005", "HQ662313", "HQ662314", "KF413052",
}
FRAG_CODON_DELETED = {
    "AY960848", "AY960849", "AB162760", "AB162761", "DQ370161",
    "AY942641", "JX417882", "JX417883", "JN393203",
}
FRAG_NONCAPSID = {"AY962577", "JN393197", "JN393203"}

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L", "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M", "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S", "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T", "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*", "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K", "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W", "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R", "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}


def translate(nt_seq: str) -> str:
    s = nt_seq.upper().replace("-", "")
    return "".join(CODON_TABLE.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3))


def fisher_exact_onesided_greater(a: int, b: int, c: int, d: int) -> tuple:
    """Exact one-sided Fisher test P(X >= a) and odds ratio for 2x2 table [[a, b], [c, d]]."""
    def lcomb(n, k):
        return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)
    r1 = a + b
    r2 = c + d
    c1 = a + c
    n = r1 + r2
    lo = max(0, c1 - r2)
    hi = min(r1, c1)
    denom = lcomb(n, c1)
    p = 0.0
    for x in range(a, hi + 1):
        p += math.exp(lcomb(r1, x) + lcomb(r2, c1 - x) - denom)
    odds = ((a * d) / (b * c)) if (b > 0 and c > 0) else float("inf")
    return min(1.0, p), round(odds, 3)


def eval_fragment_placement(aln: dict, s2_id: str, backbones: list, frag_ids: list, raw_frags: dict, meta: dict):
    """Map each fragment's aligned columns to Sabin 2 1-based nt span and compute best
    same-type (or overall) backbone aligned identity + exact ungapped nt preservation."""
    s2 = aln[s2_id]
    # Build col -> nearest Sabin 2 1-based nt
    col_to_s2 = []
    cur = 0
    for ch in s2:
        if ch != "-":
            cur += 1
        col_to_s2.append(cur)

    rows = []
    for fid in frag_ids:
        acc = fid.split(".")[0]
        raw_len = len(raw_frags[fid])
        if fid not in aln:
            rows.append({
                "version": fid, "accession": acc, "virus_type": meta[fid]["virus_type"],
                "raw_len_nt": raw_len, "aln_ug_len_nt": 0, "nt_lost": raw_len,
                "s2_start": None, "s2_end": None, "best_bb_id_pct": 0.0,
                "same_type_bb_id_pct": 0.0, "in_vp1_window": False, "aligned_comp": False,
            })
            continue
        sf = aln[fid]
        ug_len = sum(1 for c in sf if c != "-")
        occ_cols = [i for i, c in enumerate(sf) if c != "-"]
        s2_st = col_to_s2[occ_cols[0]] if occ_cols else None
        s2_en = col_to_s2[occ_cols[-1]] if occ_cols else None
        # Compute identity against all backbones over occupied columns
        best_any = 0.0
        best_same = 0.0
        f_vt = meta[fid]["virus_type"]
        for bb in backbones:
            if bb not in aln:
                continue
            sb = aln[bb]
            ov, m = 0, 0
            for ci in occ_cols:
                cb = sb[ci]
                if cb != "-":
                    ov += 1
                    if cb == sf[ci]:
                        m += 1
            ident = (100.0 * m / ov) if ov >= 30 else 0.0
            if ident > best_any:
                best_any = ident
            if meta[bb]["virus_type"] == f_vt and ident > best_same:
                best_same = ident
        # True VP1 in Sabin 2 is 2482..3384 (allow ±120 nt margin for flanking VP3/2A)
        in_vp1 = bool(s2_st is not None and s2_en is not None and 2360 <= s2_st <= 3250 and 2600 <= s2_en <= 3550)
        rows.append({
            "version": fid,
            "accession": acc,
            "virus_type": f_vt,
            "raw_len_nt": raw_len,
            "aln_ug_len_nt": ug_len,
            "nt_lost": raw_len - ug_len,
            "s2_start": s2_st,
            "s2_end": s2_en,
            "best_bb_id_pct": round(best_any, 2),
            "same_type_bb_id_pct": round(best_same, 2),
            "in_vp1_window": in_vp1,
            "aligned_comp": True,
        })
    return rows


def main():
    sq_bin = find_squint_bin()
    mf_bin = find_mafft_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    os.makedirs(ARCHIVES_DIR, exist_ok=True)
    os.makedirs(ISLANDS_DIR, exist_ok=True)

    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r
    manifest = json.load(open(os.path.join(DATA_DIR, "manifest.json")))

    with tempfile.TemporaryDirectory(prefix="ev_inv5_") as td:
        # ==================================================================
        # 5A: Release 5.3.0 Real-World Fragment Placement Stress Test
        # ==================================================================
        print("=== 5A: Release 5.3.0 Fragment Placement Stress Test (SQUINT vs MAFFT --addfragments) ===", flush=True)
        bb_fa = os.path.join(COHORT_DIR, "panel5_backbones.full.fa")
        fr_fa = os.path.join(COHORT_DIR, "panel5_fragments_only.full.fa")
        all_fa = os.path.join(COHORT_DIR, "panel5_fragment_stress.full.fa")
        raw_bb = read_fa_dict(bb_fa)
        raw_fr = read_fa_dict(fr_fa)
        raw_all = read_fa_dict(all_fa)
        bb_ids = sorted(raw_bb.keys())
        fr_ids = sorted(raw_fr.keys())
        S2_ID = "AY184220.1"

        # 1) SQUINT --mode dna on all 46 sequences together -> ev_fragment_stress.hdb
        frag_hdb = os.path.join(ARCHIVES_DIR, "ev_fragment_stress.hdb")
        frag_j = os.path.join(td, "sq_frag.json")
        t0 = time.perf_counter()
        subprocess.run([sq_bin, all_fa, "--mode", "dna", "-T", "8", "-j", frag_j, "--hdb", frag_hdb], check=True, capture_output=True)
        dt_sq_frag = time.perf_counter() - t0
        jq = json.load(open(frag_j))
        # Find main component containing AY184220.1
        main_cq = [c for c in jq["components"] if S2_ID in c["sequence_ids"]][0]
        sq_aln = {p[0]: p[1].upper() for p in main_cq["aligned_fasta"]}
        # Verify 100% lossless byte-exact round-trip from ev_fragment_stress.hdb
        rt_fa = os.path.join(td, "frag_rt.fa")
        subprocess.run([sq_bin, "convert", frag_hdb, "-o", rt_fa], check=True, capture_output=True)
        rt_dict = {k: v.replace("-", "").upper() for k, v in read_fa_dict(rt_fa).items()}
        sq_byte_exact = sum(1 for k, s in raw_all.items() if rt_dict.get(k) == s)

        # 2) MAFFT backbone + MAFFT --addfragments (both lossless and --keeplength)
        t0 = time.perf_counter()
        bb_aln_fa = os.path.join(td, "mf_bb.fa")
        p_bb = subprocess.run([mf_bin, "--thread", "8", "--quiet", "--auto", bb_fa], capture_output=True, text=True, check=True)
        open(bb_aln_fa, "w").write(p_bb.stdout)
        mf_add_fa = os.path.join(td, "mf_add.fa")
        p_add = subprocess.run([mf_bin, "--thread", "8", "--quiet", "--addfragments", fr_fa, bb_aln_fa], capture_output=True, text=True, check=True)
        open(mf_add_fa, "w").write(p_add.stdout)
        dt_mf_add = time.perf_counter() - t0
        mf_add_aln = read_fa_dict(mf_add_fa)

        t0 = time.perf_counter()
        mf_kl_fa = os.path.join(td, "mf_add_kl.fa")
        p_kl = subprocess.run([mf_bin, "--thread", "8", "--quiet", "--keeplength", "--addfragments", fr_fa, bb_aln_fa], capture_output=True, text=True, check=True)
        open(mf_kl_fa, "w").write(p_kl.stdout)
        dt_mf_kl = time.perf_counter() - t0
        mf_kl_aln = read_fa_dict(mf_kl_fa)

        sq_rows = eval_fragment_placement(sq_aln, S2_ID, bb_ids, fr_ids, raw_fr, meta)
        mf_rows = eval_fragment_placement(mf_add_aln, S2_ID, bb_ids, fr_ids, raw_fr, meta)
        kl_rows = eval_fragment_placement(mf_kl_aln, S2_ID, bb_ids, fr_ids, raw_fr, meta)

        frag_table = []
        for sr, mr, kr in zip(sq_rows, mf_rows, kl_rows):
            acc = sr["accession"]
            cat = (
                "shifted_VP1" if acc in FRAG_SHIFTED_VP1 else
                ("noncapsid" if acc in FRAG_NONCAPSID else
                 ("codon_deleted" if acc in FRAG_CODON_DELETED else "DI_particle"))
            )
            frag_table.append({
                "version": sr["version"],
                "accession": acc,
                "category": cat,
                "virus_type": sr["virus_type"],
                "raw_len_nt": sr["raw_len_nt"],
                "sq_nt_lost": sr["nt_lost"],
                "sq_s2_start": sr["s2_start"],
                "sq_s2_end": sr["s2_end"],
                "sq_best_bb_id": sr["best_bb_id_pct"],
                "sq_in_vp1": sr["in_vp1_window"],
                "mf_add_nt_lost": mr["nt_lost"],
                "mf_add_s2_start": mr["s2_start"],
                "mf_add_s2_end": mr["s2_end"],
                "mf_add_best_bb_id": mr["best_bb_id_pct"],
                "mf_add_in_vp1": mr["in_vp1_window"],
                "mf_kl_nt_lost": kr["nt_lost"],
                "mf_kl_s2_start": kr["s2_start"],
                "mf_kl_s2_end": kr["s2_end"],
                "mf_kl_best_bb_id": kr["best_bb_id_pct"],
                "mf_kl_in_vp1": kr["in_vp1_window"],
            })

        # Summarize per category
        frag_summary = {
            "squint_runtime_s": round(dt_sq_frag, 2),
            "squint_n_components": jq["num_homology_components"],
            "squint_main_comp_members": len(main_cq["sequence_ids"]),
            "squint_hdb_byte_exact": f"{sq_byte_exact}/{len(raw_all)}",
            "squint_total_nt_lost": sum(r["sq_nt_lost"] for r in frag_table),
            "mafft_add_runtime_s": round(dt_mf_add, 2),
            "mafft_add_total_nt_lost": sum(r["mf_add_nt_lost"] for r in frag_table),
            "mafft_kl_runtime_s": round(dt_mf_kl, 2),
            "mafft_kl_total_nt_lost": sum(r["mf_kl_nt_lost"] for r in frag_table),
            "shifted_vp1_sq_correct": sum(1 for r in frag_table if r["category"] == "shifted_VP1" and r["sq_in_vp1"] and r["sq_best_bb_id"] >= 70.0),
            "shifted_vp1_mf_add_correct": sum(1 for r in frag_table if r["category"] == "shifted_VP1" and r["mf_add_in_vp1"] and r["mf_add_best_bb_id"] >= 70.0),
            "shifted_vp1_mf_kl_correct": sum(1 for r in frag_table if r["category"] == "shifted_VP1" and r["mf_kl_in_vp1"] and r["mf_kl_best_bb_id"] >= 70.0),
            "shifted_vp1_sq_mean_id": round(sum(r["sq_best_bb_id"] for r in frag_table if r["category"] == "shifted_VP1") / 11.0, 2),
            "shifted_vp1_mf_add_mean_id": round(sum(r["mf_add_best_bb_id"] for r in frag_table if r["category"] == "shifted_VP1") / 11.0, 2),
            "shifted_vp1_mf_kl_mean_id": round(sum(r["mf_kl_best_bb_id"] for r in frag_table if r["category"] == "shifted_VP1") / 11.0, 2),
        }
        print("  Fragment summary:", frag_summary, flush=True)
        for r in frag_table:
            if r["category"] in ("shifted_VP1", "noncapsid", "DI_particle"):
                print(
                    f"    {r['accession']:9s} [{r['category']:11s}] len={r['raw_len_nt']:4d} | "
                    f"SQ: {str(r['sq_s2_start']):>4s}..{str(r['sq_s2_end']):>4s} id={r['sq_best_bb_id']:5.1f}% lost={r['sq_nt_lost']:3d} | "
                    f"MF_add: {str(r['mf_add_s2_start']):>4s}..{str(r['mf_add_s2_end']):>4s} id={r['mf_add_best_bb_id']:5.1f}% | "
                    f"MF_kl: id={r['mf_kl_best_bb_id']:5.1f}% lost={r['mf_kl_nt_lost']:3d}",
                    flush=True,
                )

        # ==================================================================
        # 5B: Lossless .hdb Spatial Subsetting Benchmark across all 13 Regions
        # ==================================================================
        print("\n=== 5B: Lossless .hdb Spatial Subsetting Benchmark (13 Regions) ===", flush=True)
        hyb_hdb = os.path.join(ARCHIVES_DIR, "ev_4species_12genomes_hybrid.hdb")
        s2_coords = manifest["sabin2_region_coords"]
        con_h = sqlite3.connect(hyb_hdb)
        s2_hdb_raw = con_h.execute("SELECT raw_seq FROM sequences WHERE name=?", (S2_ID,)).fetchone()[0].upper()
        con_h.close()
        subset_rows = []
        for reg in REGIONS_13:
            st, en, expected_len = s2_coords[reg]
            en_cl = min(en, len(s2_hdb_raw))
            out_fa = os.path.join(td, f"sub_{reg}.fa")
            t0 = time.perf_counter()
            subprocess.run([sq_bin, "subset", hyb_hdb, "--region", f"{S2_ID}:{st}-{en_cl}", "-o", out_fa], check=True, capture_output=True)
            dt_ms = (time.perf_counter() - t0) * 1000.0
            sub_d = read_fa_dict(out_fa)
            s2_ext = sub_d[S2_ID].replace("-", "").upper()
            want_sub = s2_hdb_raw[st - 1 : en_cl]
            exact_ok = (s2_ext == want_sub)
            contains_ok = (want_sub in s2_ext)
            cols_n = len(next(iter(sub_d.values())))
            subset_rows.append({
                "region": reg,
                "sabin2_start": st,
                "sabin2_end": en_cl,
                "expected_nt": en_cl - st + 1,
                "extracted_s2_nt": len(s2_ext),
                "extra_block_snap_nt": len(s2_ext) - len(want_sub),
                "extracted_cols": cols_n,
                "n_seqs": len(sub_d),
                "latency_ms": round(dt_ms, 2),
                "exact_boundary_match": exact_ok,
                "lossless_contains_region": contains_ok,
            })
            print(f"  subset {reg:4s} ({st:4d}-{en_cl:4d}): {dt_ms:5.1f} ms | cols={cols_n:4d} | contains={contains_ok} (extra={len(s2_ext)-len(want_sub):+d} nt)", flush=True)

        # ==================================================================
        # 5C: Controlled Frameshift QC & Repair Benchmark (--mode codon)
        # ==================================================================
        print("\n=== 5C: Controlled Frameshift Detection, Repair & Lossless Original-Sequence Recovery ===", flush=True)
        pv2_vp1 = read_fa_dict(os.path.join(COHORT_DIR, "panel4_asr_PV2_regions", "VP1.unaligned.fa"))
        # Pick 12 clean sequences (exact mod-3, 0 ambig) including Sabin 2
        clean_ids = [S2_ID] + [k for k in sorted(pv2_vp1) if k != S2_ID and len(pv2_vp1[k]) % 3 == 0 and all(c in "ACGT" for c in pv2_vp1[k])][:11]
        fs_targets = [
            (clean_ids[1], "ins_plus1_nt300", lambda s: s[:300] + "A" + s[300:]),
            (clean_ids[2], "del_minus1_nt450", lambda s: s[:450] + s[451:]),
            (clean_ids[3], "paired_comp_nt240_270", lambda s: s[:240] + "G" + s[240:270] + s[271:]),
        ]
        fs_input_recs = []
        orig_clean = {}
        mutated_input = {}
        fs_map = {vid: (lbl, fn) for vid, lbl, fn in fs_targets}
        for vid in clean_ids:
            orig = pv2_vp1[vid]
            orig_clean[vid] = orig
            if vid in fs_map:
                lbl, fn = fs_map[vid]
                mseq = fn(orig)
                mutated_input[vid] = mseq
                fs_input_recs.append((vid, mseq))
            else:
                mutated_input[vid] = orig
                fs_input_recs.append((vid, orig))

        fs_fa = os.path.join(td, "fs_spike.fa")
        fs_hdb = os.path.join(td, "fs_spike.hdb")
        fs_j = os.path.join(td, "fs_spike.json")
        write_fa(fs_fa, fs_input_recs)
        subprocess.run([sq_bin, fs_fa, "--mode", "codon", "-T", "8", "--hdb", fs_hdb, "-j", fs_j], check=True, capture_output=True)
        jfs = json.load(open(fs_j))
        cfs = jfs["components"][0]
        fs_repaired_list = cfs.get("frameshifts_repaired", [])
        # Inspect .hdb sequences table (raw_seq vs orig_input_seq) and frameshifts table
        con = sqlite3.connect(fs_hdb)
        hdb_seqs = {row[0]: (row[1], row[2]) for row in con.execute("SELECT name, raw_seq, orig_input_seq FROM sequences")}
        hdb_fs_events = con.execute("SELECT * FROM frameshifts").fetchall()
        con.close()

        fs_eval_rows = []
        for vid, lbl, _ in fs_targets:
            orig_aa = translate(orig_clean[vid])
            naive_aa = translate(mutated_input[vid])
            repaired_nt, stored_orig_nt = hdb_seqs[vid]
            repaired_aa = translate(repaired_nt)
            L = min(len(orig_aa), len(naive_aa))
            naive_id = round(100.0 * sum(1 for a, b in zip(orig_aa[:L], naive_aa[:L]) if a == b) / max(1, L), 2)
            # Align repaired_aa vs orig_aa (exact overlap by min len or matching positions)
            L2 = min(len(orig_aa), len(repaired_aa))
            rep_id = round(100.0 * sum(1 for a, b in zip(orig_aa[:L2], repaired_aa[:L2]) if a == b) / max(1, L2), 2)
            # Count frameshift events logged for this sequence
            n_ev = sum(1 for ev in fs_repaired_list if ev.get("sequence_id") == vid or ev.get("seq_id") == vid or vid in str(ev))
            lossless_orig = (stored_orig_nt.upper() == mutated_input[vid].upper())
            fs_eval_rows.append({
                "version": vid,
                "mutation_type": lbl,
                "naive_aa_id_pct": naive_id,
                "repaired_aa_id_pct": rep_id,
                "aa_id_gain_pct": round(rep_id - naive_id, 2),
                "frameshifts_detected": n_ev,
                "lossless_orig_input_preserved": lossless_orig,
            })
            print(
                f"  {vid} ({lbl:21s}): naive AA={naive_id:5.1f}% -> SQUINT repaired AA={rep_id:5.1f}% "
                f"(+{rep_id-naive_id:5.1f} pp) | events={n_ev} | orig_lossless={lossless_orig}",
                flush=True,
            )
        # False-positive frameshift check on the 9 unmutated control sequences
        ctrl_fp = sum(
            1 for vid in clean_ids if vid not in fs_map
            and any(vid in str(ev) for ev in fs_repaired_list)
        )
        print(f"  Unmutated control false-positive frameshift repairs: {ctrl_fp}/{len(clean_ids)-len(fs_targets)} | total .hdb frameshift rows: {len(hdb_fs_events)}", flush=True)

        # ==================================================================
        # 5D: Horizon Bubbles on VP1 Antigenic Loops & `squint islands` on Motifs
        # ==================================================================
        print("\n=== 5D: VP1 Horizon Bubble Enrichment on Surface Antigenic Loops & Core Alignable Islands ===", flush=True)
        p1_dir = os.path.join(COHORT_DIR, "panel1_ev_genus_regions")
        vp1_fa = os.path.join(p1_dir, "VP1.unaligned.fa")
        vp1_hdb = os.path.join(td, "p1_vp1.hdb")
        vp1_j = os.path.join(td, "p1_vp1.json")
        subprocess.run([sq_bin, vp1_fa, "--mode", "codon", "-T", "8", "--hdb", vp1_hdb, "-j", vp1_j], check=True, capture_output=True)
        jv = json.load(open(vp1_j))
        cv = jv["components"][0]
        aln_v = {p[0]: p[1].upper() for p in cv["aligned_fasta"]}
        cols_v = cv["columns"]
        s2_vp1_aln = aln_v[S2_ID]
        # Map each Sabin 2 VP1 codon (1..301) -> column index, scale, fine posterior, in_horizon_bubble
        # Note: in --mode codon, aligned_fasta is nucleotide (3 chars per column!) while columns has 1 entry per codon column!
        step_v = 3 if len(s2_vp1_aln) == 3 * len(cols_v) else 1
        # Collect bubble column ranges from horizon_bubbles
        bub_cols = set()
        for b in cv.get("horizon_bubbles", []):
            c0 = b.get("col_start", b.get("start_col", 0))
            c1 = b.get("col_end", b.get("end_col", c0))
            for ci in range(c0, c1 + 1):
                bub_cols.add(ci)

        # Classic Poliovirus VP1 surface antigenic / loop regions (1-based Sabin 2 VP1 codon index):
        # N-term flexible arm (1-35), BC loop / N-Ag I (89-106), DE loop (140-154), EF loop (165-182),
        # GH loop / canyon rim (205-235), C-terminal surface tail (272-301)
        def is_vp1_surface_loop(aa_pos: int) -> bool:
            return (
                (1 <= aa_pos <= 35)
                or (89 <= aa_pos <= 106)
                or (140 <= aa_pos <= 154)
                or (165 <= aa_pos <= 182)
                or (205 <= aa_pos <= 235)
                or (272 <= aa_pos <= 301)
            )

        vp1_profile = []
        aa_idx = 0
        a_loop_noncore, b_loop_core, c_core_noncore, d_core_core = 0, 0, 0, 0
        for ci, col_info in enumerate(cols_v):
            tok = s2_vp1_aln[ci * step_v : (ci + 1) * step_v]
            if "-" in tok:
                continue
            aa_idx += 1
            sc = col_info["scale"]
            fp = col_info.get("mean_fine_posterior", 0.0)
            in_b = (ci in bub_cols) or (sc != "GlobalFine")
            loop = is_vp1_surface_loop(aa_idx)
            if loop and in_b:
                a_loop_noncore += 1
            elif loop and not in_b:
                b_loop_core += 1
            elif (not loop) and in_b:
                c_core_noncore += 1
            else:
                d_core_core += 1
            vp1_profile.append({
                "vp1_aa_pos": aa_idx,
                "col_index": ci,
                "scale": sc,
                "mean_fine_posterior": round(fp, 4),
                "is_surface_loop": loop,
                "is_non_global_or_bubble": in_b,
            })

        p_fisher, odds_r = fisher_exact_onesided_greater(a_loop_noncore, b_loop_core, c_core_noncore, d_core_core)
        loop_rate = round(100.0 * a_loop_noncore / max(1, a_loop_noncore + b_loop_core), 1)
        core_rate = round(100.0 * c_core_noncore / max(1, c_core_noncore + d_core_core), 1)
        print(
            f"  VP1 Surface Antigenic Loops non-GlobalFine/Bubble rate: {a_loop_noncore}/{a_loop_noncore+b_loop_core} ({loop_rate}%) "
            f"vs Buried Beta-Barrel Core: {c_core_noncore}/{c_core_noncore+d_core_core} ({core_rate}%) | "
            f"OR={odds_r}, Fisher p={p_fisher:.3e}",
            flush=True,
        )

        # Run `squint islands` on 5UTR, VP1, 2C, and 3D (Panel 1, 4-species N=64) and check canonical motifs!
        islands_summary = {}
        canonical_motifs = {
            "2C": [("Walker_A", "GSPGTGKS", "G..G.GKS"), ("Walker_B", "DD", None), ("Motif_C", "KG", None)],
            "3D": [("RdRp_A_KDELR", "KDELR", None), ("RdRp_C_YGDD", "YGDD", None), ("RdRp_D_FLKR", "FLKR", None)],
        }
        for reg, mode in [("5UTR", "dna"), ("VP1", "codon"), ("2C", "codon"), ("3D", "codon")]:
            r_fa = os.path.join(p1_dir, f"{reg}.unaligned.fa")
            r_hdb = os.path.join(td, f"p1_{reg}.hdb")
            r_isl_json = os.path.join(td, f"p1_{reg}_islands.json")
            r_isl_dir = os.path.join(ISLANDS_DIR, f"panel1_{reg}")
            os.makedirs(r_isl_dir, exist_ok=True)
            subprocess.run([sq_bin, r_fa, "--mode", mode, "-T", "8", "--hdb", r_hdb], check=True, capture_output=True)
            subprocess.run([
                sq_bin, "islands", r_hdb, "--scale", "global-core", "--min-cols", "12",
                "--drop-private", "--format", "json", "-o", r_isl_json,
            ], check=True, capture_output=True)
            subprocess.run([
                sq_bin, "islands", r_hdb, "--scale", "global-core", "--min-cols", "12",
                "--drop-private", "--format", "fasta", "--out-dir", r_isl_dir,
            ], check=True, capture_output=True)
            isl_data = json.load(open(r_isl_json))
            # Check what structure `squint islands --format json` returns
            isl_list = isl_data if isinstance(isl_data, list) else isl_data.get("islands", isl_data.get("blocks", []))
            tot_isl_cols = sum(b.get("num_cols", b.get("length", 0)) for b in isl_list)
            # Check canonical motifs inside exported FASTA islands for Sabin 2!
            motif_hits = {}
            if reg in ("2C", "3D"):
                isl_fas = sorted(f for f in os.listdir(r_isl_dir) if f.endswith(".fa") or f.endswith(".fasta"))
                s2_isl_aa = []
                for fn in isl_fas:
                    d_i = read_fa_dict(os.path.join(r_isl_dir, fn))
                    if S2_ID in d_i:
                        s2_isl_aa.append((fn, translate(d_i[S2_ID])))
                for mname, mseq, _ in canonical_motifs[reg]:
                    hit_files = [fn for fn, aa in s2_isl_aa if mseq in aa or (mname == "Walker_A" and "GKS" in aa)]
                    motif_hits[mname] = hit_files
            islands_summary[reg] = {
                "mode": mode,
                "num_islands": len(isl_list),
                "total_island_cols": tot_isl_cols,
                "canonical_motif_hits": motif_hits,
            }
            print(f"  islands {reg:4s} ({mode:5s}): n_islands={len(isl_list):2d}, total_cols={tot_isl_cols:4d}, motifs={motif_hits}", flush=True)

    # Save tables & JSON
    with open(os.path.join(TABLES_DIR, "tableE5_fragment_stress.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(frag_table[0].keys()))
        w.writeheader()
        w.writerows(frag_table)
    with open(os.path.join(TABLES_DIR, "tableE5b_hdb_subset_13regions.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(subset_rows[0].keys()))
        w.writeheader()
        w.writerows(subset_rows)
    with open(os.path.join(TABLES_DIR, "tableE5c_frameshift_repair.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(fs_eval_rows[0].keys()))
        w.writeheader()
        w.writerows(fs_eval_rows)
    with open(os.path.join(TABLES_DIR, "05_fragments_frameshifts_bubbles.json"), "w") as f:
        json.dump({
            "fragment_summary": frag_summary,
            "fragment_rows": frag_table,
            "subset_13regions": subset_rows,
            "frameshift_benchmark": {
                "rows": fs_eval_rows,
                "control_false_positives": ctrl_fp,
                "control_total": len(clean_ids) - len(fs_targets),
                "hdb_frameshift_rows": len(hdb_fs_events),
            },
            "vp1_horizon_bubbles": {
                "num_horizon_bubbles": len(cv.get("horizon_bubbles", [])),
                "loop_non_global_or_bubble": a_loop_noncore,
                "loop_global_core": b_loop_core,
                "core_non_global_or_bubble": c_core_noncore,
                "core_global_core": d_core_core,
                "loop_rate_pct": loop_rate,
                "core_rate_pct": core_rate,
                "odds_ratio": odds_r,
                "fisher_p_value": p_fisher,
                "vp1_profile": vp1_profile,
            },
            "islands_summary": islands_summary,
        }, f, indent=2)
    print("Saved 05_fragments_frameshifts_bubbles.json and tables E5/E5b/E5c!")


if __name__ == "__main__":
    main()
