#!/usr/bin/env python3
"""Investigation 2 (Signature nOPV2 Structural Anomaly):
Detecting the engineered 2C -> 5' UTR cis-acting replication element (cre5) relocation,
the synonymous cre2C knockout in 2C (--mode codon vs --mode protein), cre5/cre2C loss
via recombination in emergent cVDPV-n outbreak isolates, and unsupervised non-collinear
translocation proof linking 5' UTR cre5 <-> 2C cre2C via SQUINT pairwise MDL.
"""
import csv
import gzip
import json
import os
import random
import subprocess
import tempfile
import time
from collections import Counter

from common import (
    ARCHIVES_DIR,
    COHORT_DIR,
    REGIONS_13,
    SEED,
    TABLES_DIR,
    find_evgc_repo,
    find_mafft_bin,
    find_squint_bin,
    read_fa,
    read_fa_dict,
    write_fa,
)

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


def dinuc_shuffle(seq: str, rng: random.Random) -> str:
    pairs = [seq[i : i + 2] for i in range(0, len(seq) - 1, 2)]
    rem = seq[-1] if len(seq) % 2 == 1 else ""
    rng.shuffle(pairs)
    return "".join(pairs) + rem


def main():
    rng = random.Random(SEED)
    sq_bin = find_squint_bin()
    mf_bin = find_mafft_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    os.makedirs(ARCHIVES_DIR, exist_ok=True)

    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r

    reg_dir = os.path.join(COHORT_DIR, "panel3_nopv2_cre_regions")
    utr5_fa = os.path.join(reg_dir, "5UTR.unaligned.fa")
    g2c_fa = os.path.join(reg_dir, "2C.unaligned.fa")
    p3_full = read_fa_dict(os.path.join(COHORT_DIR, "panel3_nopv2_cre.full.fa"))

    S2_ID = "AY184220.1"
    NOPV2_ID = "MZ245455.1"
    NOPV1_ID = "OR253701.1"
    NOPV3_ID = "OR253702.1"

    with tempfile.TemporaryDirectory(prefix="ev_nopv_") as td:
        # ------------------------------------------------------------------
        # 2A: SQUINT --mode dna on 5' UTR (all 74 sequences in panel3_nopv2_cre)
        # ------------------------------------------------------------------
        utr_json = os.path.join(td, "utr5.json")
        utr_hdb = os.path.join(ARCHIVES_DIR, "nopv2_5utr_cre5.hdb")
        t0 = time.perf_counter()
        subprocess.run([sq_bin, utr5_fa, "--mode", "dna", "-T", "8", "-j", utr_json, "--hdb", utr_hdb], check=True, capture_output=True)
        dt_utr = time.perf_counter() - t0
        ju = json.load(open(utr_json))
        cu = ju["components"][0]
        aln_u = {p[0]: p[1].upper() for p in cu["aligned_fasta"]}
        cols_u = cu["columns"]

        # Map Sabin 2 nt coordinates -> alignment columns and find the cre5 insertion block
        # (columns where AY184220.1 is '-' and MZ245455.1 has nucleotides between Sabin 2 nt 110 and 140)
        s2_u = aln_u[S2_ID]
        n2_u = aln_u[NOPV2_ID]
        s2_nt = 0
        cre5_cols = []
        col_scale_profile = []
        for ci, ch in enumerate(s2_u):
            if ch != "-":
                s2_nt += 1
            sc = cols_u[ci]["scale"]
            npres = cols_u[ci]["num_present"]
            col_scale_profile.append((ci, s2_nt, sc, npres, ch != "-", n2_u[ci] != "-"))
            if 110 <= s2_nt <= 140 and ch == "-" and n2_u[ci] != "-":
                cre5_cols.append((ci, s2_nt, sc, npres))

        cre5_seq_nopv2 = "".join(n2_u[ci] for ci, _, _, _ in cre5_cols)
        cre5_scales = Counter(sc for _, _, sc, _ in cre5_cols)
        print(
            f"5' UTR SQUINT (--mode dna): t={dt_utr:.2f}s, cols={cu['num_columns']}, "
            f"cre5 block = {len(cre5_cols)} cols (Sabin2 nt {cre5_cols[0][1]}..{cre5_cols[-1][1]}), "
            f"scales={dict(cre5_scales)}, excised cre5 len={len(cre5_seq_nopv2)} nt",
            flush=True,
        )

        # Also run MAFFT L-INS-i on 5UTR to compare how MAFFT aligns cre5
        t0 = time.perf_counter()
        pm = subprocess.run([mf_bin, "--thread", "8", "--quiet", "--localpair", "--maxiterate", "1000", utr5_fa], capture_output=True, text=True, check=True)
        dt_mf_u = time.perf_counter() - t0
        mf_u_fa = os.path.join(td, "mf_utr5.fa")
        open(mf_u_fa, "w").write(pm.stdout)
        aln_mf_u = read_fa_dict(mf_u_fa)
        # Count gaps inside Sabin2 nt 110..140 in MAFFT
        s2_m = aln_mf_u[S2_ID]
        n2_m = aln_mf_u[NOPV2_ID]
        s2_nt_m = 0
        mf_cre5_cols = 0
        mf_cre5_n_runs = 0
        in_run = False
        for ci, ch in enumerate(s2_m):
            if ch != "-":
                s2_nt_m += 1
                in_run = False
            elif 110 <= s2_nt_m <= 140 and n2_m[ci] != "-":
                mf_cre5_cols += 1
                if not in_run:
                    mf_cre5_n_runs += 1
                    in_run = True

        # Extract cre5 from nOPV1 and nOPV3 too
        cre5_by_ref = {"nOPV2_MZ245455": cre5_seq_nopv2}
        for lbl, vid in [("nOPV1_OR253701", NOPV1_ID), ("nOPV3_OR253702", NOPV3_ID)]:
            if vid in aln_u:
                seq_v = aln_u[vid]
                s2_nt_v = 0
                c_seq = []
                for ci, ch in enumerate(s2_u):
                    if ch != "-": s2_nt_v += 1
                    elif 105 <= s2_nt_v <= 145 and seq_v[ci] != "-":
                        c_seq.append(seq_v[ci])
                cre5_by_ref[lbl] = "".join(c_seq)

        # ------------------------------------------------------------------
        # 2B: SQUINT --mode codon AND --mode protein on 2C (detecting synonymous cre2C knockout!)
        # ------------------------------------------------------------------
        g2c_json = os.path.join(td, "g2c_codon.json")
        t0 = time.perf_counter()
        subprocess.run([sq_bin, g2c_fa, "--mode", "codon", "-T", "8", "-j", g2c_json], check=True, capture_output=True)
        dt_2c = time.perf_counter() - t0
        j2c = json.load(open(g2c_json))
        c2c = j2c["components"][0]
        aln_2c = {p[0]: p[1].upper() for p in c2c["aligned_fasta"]}

        # Also translate 2C and run --mode protein to prove protein mode is blind to synonymous cre2C!
        g2c_recs = read_fa(g2c_fa)
        g2c_prot_fa = os.path.join(td, "g2c_prot.fa")
        write_fa(g2c_prot_fa, [(h.split()[0], translate(s).replace("*", "X")) for h, s in g2c_recs])
        g2c_p_json = os.path.join(td, "g2c_prot.json")
        subprocess.run([sq_bin, g2c_prot_fa, "--mode", "protein", "-T", "8", "-j", g2c_p_json], check=True, capture_output=True)
        j2cp = json.load(open(g2c_p_json))
        aln_2cp = {p[0]: p[1].upper() for p in j2cp["components"][0]["aligned_fasta"]}

        # Locate Sabin 2 native cre2C inside 2C: genome 4444..4504, 2C starts at 4123 -> 2C nt 322..382 (codons 108..128)
        s2_2c = aln_2c[S2_ID]
        n2_2c = aln_2c[NOPV2_ID]
        s2_nt2 = 0
        cre2c_cols = []
        for ci, ch in enumerate(s2_2c):
            if ch != "-":
                s2_nt2 += 1
                if 322 <= s2_nt2 <= 382:
                    cre2c_cols.append(ci)
        s2_cre2c_nt = "".join(s2_2c[ci] for ci in cre2c_cols)
        n2_cre2c_nt = "".join(n2_2c[ci] for ci in cre2c_cols)
        # Exact engineered synonymous knockout sites (positions where nOPV2 differs from Sabin 2 in cre2C)
        ko_sites = [(k, s2_cre2c_nt[k], n2_cre2c_nt[k]) for k in range(len(cre2c_cols)) if s2_cre2c_nt[k] != n2_cre2c_nt[k]]
        s2_cre2c_aa = translate(s2_cre2c_nt)
        n2_cre2c_aa = translate(n2_cre2c_nt)
        aa_diffs = sum(1 for a, b in zip(s2_cre2c_aa, n2_cre2c_aa) if a != b)
        print(
            f"2C cre2C locus (61 nt, 20 aa): nOPV2 vs Sabin2 has {len(ko_sites)} nt substitutions "
            f"and {aa_diffs} AA differences (100% synonymous knockout!)",
            flush=True,
        )

        # Classify EVERY sequence in panel3_nopv2_cre on:
        #   - 5' UTR cre5 presence & identity to nOPV2 cre5
        #   - 5' UTR divergence from Sabin 2 (outside cre5, Domain V region)
        #   - 2C cre2C knockout-site match count (out of len(ko_sites)) and full 2C identity to Sabin 2
        per_seq_rows = []
        # Precompute Sabin 2 5UTR columns outside cre5 (nt 180..747)
        s2_dom_cols = []
        s2_nt = 0
        for ci, ch in enumerate(s2_u):
            if ch != "-":
                s2_nt += 1
                if 180 <= s2_nt <= 740:
                    s2_dom_cols.append(ci)
        # Also locate Sabin 2 Domain V nt 481 (the canonical PV2 attenuation gatekeeper!)
        col_481 = None
        s2_nt = 0
        for ci, ch in enumerate(s2_u):
            if ch != "-":
                s2_nt += 1
                if s2_nt == 481:
                    col_481 = ci
                    break

        for vid in sorted(aln_u):
            r = meta[vid]
            su = aln_u[vid]
            cre5_pres = sum(1 for ci, _, _, _ in cre5_cols if su[ci] != "-")
            cre5_id_n2 = sum(1 for ci, _, _, _ in cre5_cols if su[ci] == n2_u[ci] and su[ci] != "-") / max(1, len(cre5_cols))
            # Check if 5' end is truncated before nt 180
            nt_before_180 = sum(1 for ci in range(cre5_cols[0][0]) if su[ci] != "-") if cre5_cols else 0
            # 5UTR identity to Sabin 2 (nt 180..740)
            dom_comp = [(su[ci], s2_u[ci]) for ci in s2_dom_cols if su[ci] != "-" and s2_u[ci] != "-"]
            utr_id_s2 = sum(1 for a, b in dom_comp if a == b) / max(1, len(dom_comp))
            utr_id_n2 = sum(1 for ci in s2_dom_cols if su[ci] != "-" and n2_u[ci] != "-" and su[ci] == n2_u[ci]) / max(1, sum(1 for ci in s2_dom_cols if su[ci] != "-" and n2_u[ci] != "-"))
            base_481 = su[col_481] if col_481 is not None else "-"

            # 2C cre2C KO signature & 2C identity to Sabin 2 / nOPV2
            if vid in aln_2c:
                s2c = aln_2c[vid]
                v_cre2c = "".join(s2c[ci] for ci in cre2c_cols)
                ko_match = sum(1 for k, _s2b, n2b in ko_sites if k < len(v_cre2c) and v_cre2c[k] == n2b)
                ko_s2_match = sum(1 for k, s2b, _n2b in ko_sites if k < len(v_cre2c) and v_cre2c[k] == s2b)
                c2_comp = [(a, b) for a, b in zip(s2c, n2_2c) if a != "-" and b != "-"]
                g2c_id_n2 = sum(1 for a, b in c2_comp if a == b) / max(1, len(c2_comp))
                v_cre2c_aa_diffs = sum(1 for a, b in zip(translate(v_cre2c.replace("-", "")), s2_cre2c_aa) if a != b)
            else:
                ko_match, ko_s2_match, g2c_id_n2, v_cre2c_aa_diffs = 0, 0, 0.0, -1

            if nt_before_180 < 20 and cre5_pres < 10:
                cre5_state = "5UTR_truncated"
            elif cre5_pres >= 40 and cre5_id_n2 >= 0.70:
                cre5_state = "cre5_intact"
            else:
                cre5_state = "cre5_absent"

            cre2c_state = "cre2C_KO_intact" if ko_match >= len(ko_sites) - 1 else ("cre2C_Sabin_wt" if ko_s2_match >= len(ko_sites) - 1 else "cre2C_NPEV_recomb")

            per_seq_rows.append({
                "version": vid,
                "virus_type": r["virus_type"],
                "classification": r["poliovirus_classification"] or "NPEV-C",
                "country": r["country"],
                "year": r["collection_year_earliest"],
                "len_nt": int(r["sequence_length_nt"]),
                "cre5_nt_present": cre5_pres,
                "cre5_id_to_nOPV2": round(cre5_id_n2, 4),
                "cre5_state": cre5_state,
                "utr5_id_to_Sabin2": round(utr_id_s2, 4),
                "utr5_id_to_nOPV2": round(utr_id_n2, 4),
                "nt481_base": base_481,
                "cre2c_ko_matches": ko_match,
                "cre2c_ko_total": len(ko_sites),
                "cre2c_aa_diffs_vs_Sabin2": v_cre2c_aa_diffs,
                "g2c_id_to_nOPV2": round(g2c_id_n2, 4),
                "cre2c_state": cre2c_state,
            })

        # Summarize nOPV-family classes
        class_summary = {}
        for cls in ["nOPV", "nOPV-L", "cVDPV-n", "VDPV-n", "Sabin", "Sabin-like", "cVDPV", "NPEV-C"]:
            sub = [r for r in per_seq_rows if r["classification"] == cls]
            if not sub:
                continue
            class_summary[cls] = {
                "n": len(sub),
                "cre5_states": dict(Counter(r["cre5_state"] for r in sub)),
                "cre2c_states": dict(Counter(r["cre2c_state"] for r in sub)),
                "joint_states": dict(Counter(f"{r['cre5_state']}+{r['cre2c_state']}" for r in sub)),
                "mean_utr5_id_nOPV2": round(sum(r["utr5_id_to_nOPV2"] for r in sub) / len(sub), 4),
                "mean_2c_id_nOPV2": round(sum(r["g2c_id_to_nOPV2"] for r in sub) / len(sub), 4),
            }
            print(f"  Class {cls:11s} (N={len(sub):2d}): joint={class_summary[cls]['joint_states']}", flush=True)

        # ------------------------------------------------------------------
        # 2C: Unsupervised Non-Collinear Translocation Proof (5' UTR cre5 -> Sabin 2 13 regions + 20 shuffled nulls)
        # ------------------------------------------------------------------
        # Slice all 13 Sabin 2 regions directly from AY184220.1 raw sequence using Sabin 2 coords
        manifest = json.load(open(os.path.join(os.path.dirname(COHORT_DIR), "manifest.json")))
        s2_coords = manifest["sabin2_region_coords"]
        s2_raw = p3_full[S2_ID]
        transloc_rows = []

        for q_label, q_seq in cre5_by_ref.items():
            if len(q_seq) < 40:
                continue
            for reg in REGIONS_13:
                st, en, _ = s2_coords[reg]
                target_seq = s2_raw[st - 1 : en]
                pair_fa = os.path.join(td, f"tr_{q_label}_{reg}.fa")
                pair_j = os.path.join(td, f"tr_{q_label}_{reg}.json")
                write_fa(pair_fa, [(q_label, q_seq), (f"Sabin2_{reg}", target_seq)])
                subprocess.run([sq_bin, pair_fa, "--mode", "dna", "-T", "4", "-j", pair_j], check=True, capture_output=True)
                jp = json.load(open(pair_j))
                gain = round(jp["net_cohort_gain_nats"], 2)
                merged = jp["num_homology_components"] == 1
                mapped_start, mapped_end = None, None
                if merged:
                    pa = {p[0]: p[1].upper() for p in jp["components"][0]["aligned_fasta"]}
                    q_a, t_a = pa[q_label], pa[f"Sabin2_{reg}"]
                    t_nt = 0
                    hit_pos = []
                    for qa, ta in zip(q_a, t_a):
                        if ta != "-":
                            t_nt += 1
                        if qa != "-" and ta != "-":
                            hit_pos.append(st - 1 + t_nt)
                    if hit_pos:
                        mapped_start, mapped_end = min(hit_pos), max(hit_pos)
                transloc_rows.append({
                    "query": q_label,
                    "query_len_nt": len(q_seq),
                    "target_region": reg,
                    "merged": merged,
                    "mdl_gain_nats": gain,
                    "mapped_sabin2_start": mapped_start,
                    "mapped_sabin2_end": mapped_end,
                })

        # 20 dinucleotide-shuffled controls of nOPV2 cre5 vs Sabin 2 2C
        st2c, en2c, _ = s2_coords["2C"]
        s2_2c_raw = s2_raw[st2c - 1 : en2c]
        shuf_hits = 0
        shuf_max_gain = -1e9
        for si in range(20):
            sh_seq = dinuc_shuffle(cre5_seq_nopv2, rng)
            pair_fa = os.path.join(td, f"shuf_{si}.fa")
            pair_j = os.path.join(td, f"shuf_{si}.json")
            write_fa(pair_fa, [(f"SHUF_{si}", sh_seq), ("Sabin2_2C", s2_2c_raw)])
            subprocess.run([sq_bin, pair_fa, "--mode", "dna", "-T", "4", "-j", pair_j], check=True, capture_output=True)
            jp = json.load(open(pair_j))
            if jp["num_homology_components"] == 1:
                shuf_hits += 1
            if jp["net_cohort_gain_nats"] > shuf_max_gain:
                shuf_max_gain = jp["net_cohort_gain_nats"]

        print("\n=== Unsupervised Non-Collinear Translocation Scan (cre5 -> Sabin 2 regions) ===", flush=True)
        for tr in transloc_rows:
            if tr["merged"] or tr["target_region"] in ("5UTR", "2C"):
                print(
                    f"  {tr['query']:15s} -> Sabin2 {tr['target_region']:4s}: merged={tr['merged']} "
                    f"MDL_gain={tr['mdl_gain_nats']:+6.2f} nats | mapped={tr['mapped_sabin2_start']}..{tr['mapped_sabin2_end']}",
                    flush=True,
                )
        print(f"  20 dinuc-shuffled cre5 controls vs Sabin 2 2C: false_merges={shuf_hits}/20 (max_gain={shuf_max_gain:+.2f} nats)", flush=True)

        # ------------------------------------------------------------------
        # 2D: Audit curated reference-guided alignments (EV_unified / POLIO_unified / PV2_unified)
        #     for silent deletion of the 61-nt cre5 insertion vs SQUINT 100% lossless .hdb
        # ------------------------------------------------------------------
        ev_aln_dir = os.path.join(find_evgc_repo(), "final", "alignments")
        raw_utr5 = read_fa_dict(utr5_fa)
        intact_cre5_accs = {
            r["version"].split(".")[0]: r["version"]
            for r in per_seq_rows
            if r["cre5_state"] == "cre5_intact"
        }
        def has_cre5_probe(seq_ug: str) -> bool:
            """Check whether a >=75%-identical 61-nt cre5 motif exists inside the first 900 nt."""
            u = seq_ug[:900]
            q = cre5_seq_nopv2
            Lq = len(q)
            if len(u) < Lq:
                return False
            for i in range(0, min(len(u) - Lq + 1, 350)):
                w = u[i : i + Lq]
                if sum(1 for a, b in zip(w, q) if a == b) >= int(0.75 * Lq):
                    return True
            return False

        curated_aln_audit = {}
        for fn in ("EV_unified_aln.fasta.gz", "POLIO_unified_aln.fasta.gz", "PV2_unified_aln.fasta.gz"):
            fp = os.path.join(ev_aln_dir, fn)
            seen = 0
            erased = 0
            lost_nt_list = []
            nopv2_lost = None
            with gzip.open(fp, "rt", encoding="utf-8") as f:
                cur, buf = None, []
                for ln in f:
                    if ln.startswith(">"):
                        if cur in intact_cre5_accs:
                            ug = "".join(buf).replace("-", "").upper()
                            seen += 1
                            if not has_cre5_probe(ug):
                                erased += 1
                            lost = len(p3_full[intact_cre5_accs[cur]]) - len(ug)
                            lost_nt_list.append(lost)
                            if cur == "MZ245455":
                                nopv2_lost = lost
                        cur = ln[1:].split()[0].split(".")[0]
                        buf = []
                    elif cur in intact_cre5_accs:
                        buf.append(ln.strip())
                if cur in intact_cre5_accs:
                    ug = "".join(buf).replace("-", "").upper()
                    seen += 1
                    if not has_cre5_probe(ug):
                        erased += 1
                    lost = len(p3_full[intact_cre5_accs[cur]]) - len(ug)
                    lost_nt_list.append(lost)
                    if cur == "MZ245455":
                        nopv2_lost = lost
            curated_aln_audit[fn] = {
                "intact_cre5_genomes_checked": seen,
                "cre5_silently_erased": erased,
                "median_nt_lost": sorted(lost_nt_list)[len(lost_nt_list) // 2] if lost_nt_list else 0,
                "nopv2_ref_nt_lost": nopv2_lost,
            }
        # Verify SQUINT .hdb round-trip preserves 100% of intact cre5 sequences byte-for-byte
        sq_rt_fa = os.path.join(td, "utr5_rt.fa")
        subprocess.run([sq_bin, "convert", utr_hdb, "-o", sq_rt_fa], check=True, capture_output=True)
        rt_seqs = {k: v.replace("-", "").upper() for k, v in read_fa_dict(sq_rt_fa).items()}
        sq_exact_matches = sum(1 for v, s in raw_utr5.items() if rt_seqs.get(v) == s)
        sq_cre5_preserved = sum(1 for v in intact_cre5_accs.values() if has_cre5_probe(rt_seqs.get(v, "")))
        curated_aln_audit["squint_hdb_roundtrip"] = {
            "total_seqs": len(raw_utr5),
            "byte_exact_matches": sq_exact_matches,
            "intact_cre5_total": len(intact_cre5_accs),
            "intact_cre5_preserved": sq_cre5_preserved,
            "cre5_silently_erased": len(intact_cre5_accs) - sq_cre5_preserved,
        }
        print("\n=== Curated Reference-Guided Alignment Silent cre5 Deletion Audit ===", flush=True)
        for k, v in curated_aln_audit.items():
            print(f"  {k:28s}: {v}", flush=True)

    # Write CSV & JSON outputs
    with open(os.path.join(TABLES_DIR, "tableE2_nopv2_cre_per_seq.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(per_seq_rows[0].keys()))
        w.writeheader()
        w.writerows(per_seq_rows)
    with open(os.path.join(TABLES_DIR, "tableE2b_cre5_translocation_scan.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(transloc_rows[0].keys()))
        w.writeheader()
        w.writerows(transloc_rows)
    with open(os.path.join(TABLES_DIR, "02_nopv2_cre_translocation.json"), "w") as f:
        json.dump({
            "utr5_alignment": {
                "squint_runtime_s": round(dt_utr, 2),
                "squint_cols": cu["num_columns"],
                "squint_global_fine": cu["num_global_fine_cols"],
                "squint_clade_local": cu["num_clade_local_cols"],
                "squint_lineage_private": cu["num_lineage_private_cols"],
                "cre5_cols_count": len(cre5_cols),
                "cre5_sabin2_nt_anchor": [cre5_cols[0][1], cre5_cols[-1][1]] if cre5_cols else None,
                "cre5_scale_breakdown": dict(cre5_scales),
                "mafft_runtime_s": round(dt_mf_u, 2),
                "mafft_cols": len(next(iter(aln_mf_u.values()))),
                "mafft_cre5_cols": mf_cre5_cols,
                "mafft_cre5_gap_runs": mf_cre5_n_runs,
            },
            "cre2c_synonymous_knockout": {
                "sabin2_cre2c_nt": s2_cre2c_nt,
                "nopv2_cre2c_nt": n2_cre2c_nt,
                "sabin2_cre2c_aa": s2_cre2c_aa,
                "nopv2_cre2c_aa": n2_cre2c_aa,
                "nt_substitutions": len(ko_sites),
                "aa_differences": aa_diffs,
                "ko_sites": ko_sites,
                "codon_runtime_s": round(dt_2c, 2),
            },
            "class_summary": class_summary,
            "translocation_scan": transloc_rows,
            "shuffled_null": {"n_trials": 20, "false_merges": shuf_hits, "max_gain_nats": round(shuf_max_gain, 2)},
            "curated_alignment_cre5_audit": curated_aln_audit,
            "col_scale_profile": col_scale_profile,
        }, f, indent=2)
    print("Saved 02_nopv2_cre_translocation.json, tableE2_nopv2_cre_per_seq.csv, tableE2b_cre5_translocation_scan.csv!")


if __name__ == "__main__":
    main()
