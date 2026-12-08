#!/usr/bin/env python3
"""Investigation 4 (Blind Sabin-Ancestor ASR & Fixed-Tree Recombination Testing):
  4A: Blind known-ancestor reconstruction holding out the 1961 canonical Sabin vaccine
      strains (AY184219.1 PV1, AY184220.1 PV2, AY184221.1 PV3) across 5UTR, VP1, and 3D.
      Evaluates nucleotide/AA identity to the held-out Sabin parent and exact MAP recovery
      + posterior confidence at canonical neurovirulence gatekeeper attenuation sites
      (5UTR nt 480/481/472; VP1 codons PV1-106, PV2-143, PV3-6).
  4B: Fixed-tree recombination likelihood ratio test using `squint ancestors --tree fixed.nwk`,
      comparing native vs cross-region fixed trees (VP1 <-> 3D and 5UTR <-> VP1) across
      non-recombinant (Sabin-like + iVDPV) vs circulating recombinant (cVDPV + cVDPV-n + wild)
      cohorts and across PV1, PV2, PV3.
"""
import csv
import json
import os
import subprocess
import tempfile
import time
from collections import Counter

from common import (
    COHORT_DIR,
    TABLES_DIR,
    find_squint_bin,
    normalized_rf,
    parse_newick_splits_and_dists,
    read_fa_dict,
    write_fa,
)

SABIN_REFS = {
    "PV1": "AY184219.1",
    "PV2": "AY184220.1",
    "PV3": "AY184221.1",
}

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

# Canonical gatekeeper attenuation loci (1-based Sabin reference coordinates within 5UTR or VP1 codon)
GATEKEEPERS = {
    "PV1": [
        {"region": "5UTR", "name": "5UTR_nt480_DomV", "pos_1based": 480, "sabin_state": "G", "reverted_states": ("A",)},
        {"region": "VP1",  "name": "VP1_aa106",       "pos_1based": 106, "sabin_state": "T", "reverted_states": ("A",)},
    ],
    "PV2": [
        {"region": "5UTR", "name": "5UTR_nt481_DomV", "pos_1based": 481, "sabin_state": "A", "reverted_states": ("G",)},
        {"region": "VP1",  "name": "VP1_aa143",       "pos_1based": 143, "sabin_state": "I", "reverted_states": ("T", "V", "N", "S")},
    ],
    "PV3": [
        {"region": "5UTR", "name": "5UTR_nt472_DomV", "pos_1based": 472, "sabin_state": "T", "reverted_states": ("C",)},
        {"region": "VP1",  "name": "VP1_aa6",         "pos_1based": 6,   "sabin_state": "T", "reverted_states": ("I", "A", "S")},
    ],
}


def translate(nt_seq: str) -> str:
    s = nt_seq.upper().replace("-", "")
    return "".join(CODON_TABLE.get(s[i : i + 3], "X") for i in range(0, len(s) - 2, 3))


def pairwise_identity_via_squint(sq_bin: str, seq_a: str, seq_b: str, mode: str, td: str, tag: str):
    """Align two sequences with SQUINT and return exact aligned identity & overlap length."""
    fa = os.path.join(td, f"pw_{tag}.fa")
    js = os.path.join(td, f"pw_{tag}.json")
    write_fa(fa, [("A", seq_a), ("B", seq_b)])
    subprocess.run([sq_bin, fa, "--mode", mode, "-T", "4", "-j", js], check=True, capture_output=True)
    jd = json.load(open(js))
    if jd["num_homology_components"] != 1:
        return 0.0, 0, 0, "", ""
    aln = {p[0]: p[1].upper() for p in jd["components"][0]["aligned_fasta"]}
    sa, sb = aln["A"], aln["B"]
    matches, overlap, total = 0, 0, len(sa)
    for a, b in zip(sa, sb):
        if a != "-" and b != "-":
            overlap += 1
            if a == b:
                matches += 1
    return round(100.0 * matches / max(1, overlap), 2), matches, overlap, sa, sb


def map_ref_site_to_aln_col(sq_bin: str, ref_seq: str, root_seq: str, root_sites: list, pos_1based: int, is_codon: bool, td: str, tag: str):
    """Map a 1-based nt (5UTR) or codon (VP1) coordinate in the held-out Sabin ref onto
    the blind root ancestor's map_sequence and site posterior."""
    mode = "codon" if is_codon else "dna"
    _, _, _, sa, sb = pairwise_identity_via_squint(sq_bin, ref_seq, root_seq, mode, td, tag)
    if not sa:
        return None, None, None
    # Build present-site list matching root_seq residues (excluding gap-only sites)
    pres_sites = [s for s in root_sites if s["present"] and not s["is_gap"]]
    step = 3 if is_codon else 1
    ref_idx = 0
    root_idx = 0
    for i in range(0, len(sa), step):
        ca = sa[i : i + step]
        cb = sb[i : i + step]
        a_has = ("-" not in ca)
        b_has = ("-" not in cb)
        if a_has:
            ref_idx += 1
        if b_has:
            root_idx += 1
        if a_has and ref_idx == pos_1based:
            if not b_has:
                return "-", 0.0, 0.0
            state = CODON_TABLE.get(cb, "X") if is_codon else cb
            # Match root_idx (1-based) to pres_sites
            sp = pres_sites[root_idx - 1] if 0 < root_idx <= len(pres_sites) else None
            post = round(sp["map_posterior"], 4) if sp else None
            ent = round(sp["entropy_bits"], 4) if sp else None
            return state, post, ent
    return None, None, None


def run_blind_asr_cohort(sq_bin: str, sero: str, cohort_label: str, subset_ids: list, reg: str, ref_seq: str, td: str):
    """Run SQUINT + squint ancestors on subset_ids (with Sabin parent HELD OUT) and evaluate
    root ancestral sequence against held-out Sabin parent."""
    reg_fa = os.path.join(COHORT_DIR, f"panel4_asr_{sero}_regions", f"{reg}.unaligned.fa")
    all_seqs = read_fa_dict(reg_fa)
    sab_id = SABIN_REFS[sero]
    recs = [(v, all_seqs[v]) for v in subset_ids if v in all_seqs and v != sab_id]
    if len(recs) < 4:
        return None
    mode = "dna" if reg == "5UTR" else "codon"
    in_fa = os.path.join(td, f"{sero}_{cohort_label}_{reg}.fa")
    hdb = os.path.join(td, f"{sero}_{cohort_label}_{reg}.hdb")
    j_aln = os.path.join(td, f"{sero}_{cohort_label}_{reg}.aln.json")
    j_anc = os.path.join(td, f"{sero}_{cohort_label}_{reg}.anc.json")
    anc_fa = os.path.join(td, f"{sero}_{cohort_label}_{reg}.anc.fa")
    write_fa(in_fa, recs)
    t0 = time.perf_counter()
    subprocess.run([sq_bin, in_fa, "--mode", mode, "-T", "8", "--hdb", hdb, "-j", j_aln], check=True, capture_output=True)
    subprocess.run([sq_bin, "ancestors", hdb, "-o", anc_fa, "-j", j_anc, "-T", "8"], check=True, capture_output=True)
    dt = time.perf_counter() - t0
    anc_rep = json.load(open(j_anc))[0]
    # Root node is the internal node with the maximum number of descendant_leaves
    root_node = max(anc_rep["nodes"], key=lambda nd: len(nd["descendant_leaves"]))
    root_seq = root_node["map_sequence"].replace("-", "").upper()
    # Evaluate exact nt identity (and AA identity for coding) against HELD-OUT Sabin parent
    nt_id, nt_m, nt_ov, _, _ = pairwise_identity_via_squint(sq_bin, ref_seq, root_seq, mode, td, f"{sero}_{cohort_label}_{reg}_eval")
    aa_id = None
    if mode == "codon":
        ref_aa = translate(ref_seq)
        root_aa = translate(root_seq)
        L_aa = min(len(ref_aa), len(root_aa))
        if L_aa > 0:
            aa_id = round(100.0 * sum(1 for a, b in zip(ref_aa[:L_aa], root_aa[:L_aa]) if a == b) / L_aa, 2)
    # Also compute mean extant leaf identity to Sabin (so we prove ASR beats extant mean / closest / median!)
    leaf_ids = []
    for v, s in recs:
        lid, _, _, _, _ = pairwise_identity_via_squint(sq_bin, ref_seq, s, mode, td, f"lf_{sero}_{cohort_label}_{reg}_{v[:8]}")
        leaf_ids.append(lid)
    leaf_ids.sort()
    res = {
        "serotype": sero,
        "cohort": cohort_label,
        "region": reg,
        "mode": mode,
        "n_leaves_heldout_sabin": len(recs),
        "runtime_s": round(dt, 2),
        "log_likelihood": round(anc_rep["log_likelihood"], 2),
        "tree_length": round(anc_rep["tree_length"], 4),
        "root_mean_map_posterior": round(root_node["mean_map_posterior"], 4),
        "root_mean_entropy_bits": round(root_node["mean_entropy_bits"], 4),
        "root_nt_id_to_heldout_sabin_pct": nt_id,
        "root_aa_id_to_heldout_sabin_pct": aa_id,
        "extant_median_nt_id_to_sabin_pct": leaf_ids[len(leaf_ids) // 2],
        "extant_mean_nt_id_to_sabin_pct": round(sum(leaf_ids) / len(leaf_ids), 2),
        "extant_min_nt_id_to_sabin_pct": leaf_ids[0],
        "extant_max_nt_id_to_sabin_pct": leaf_ids[-1],
    }
    # Check gatekeeper sites if applicable
    gk_results = []
    for gk in GATEKEEPERS[sero]:
        if gk["region"] != reg:
            continue
        is_cod = (reg == "VP1")
        pred_st, post, ent = map_ref_site_to_aln_col(
            sq_bin, ref_seq, root_seq, root_node["sites"], gk["pos_1based"], is_cod, td,
            f"gk_{sero}_{cohort_label}_{gk['name']}",
        )
        # Count how many extant leaves have reverted away from Sabin at this locus!
        rev_count = 0
        sab_count = 0
        for v, s in recs:
            st_lf, _, _ = map_ref_site_to_aln_col(
                sq_bin, ref_seq, s, [], gk["pos_1based"], is_cod, td,
                f"gkl_{sero}_{cohort_label}_{gk['name']}_{v[:8]}",
            )
            if st_lf == gk["sabin_state"]:
                sab_count += 1
            elif st_lf and st_lf != "-":
                rev_count += 1
        gk_results.append({
            "serotype": sero,
            "cohort": cohort_label,
            "region": reg,
            "locus": gk["name"],
            "sabin_true_state": gk["sabin_state"],
            "blind_asr_map_state": pred_st,
            "recovered_sabin": (pred_st == gk["sabin_state"]),
            "asr_map_posterior": post,
            "asr_entropy_bits": ent,
            "extant_reverted_count": rev_count,
            "extant_sabin_count": sab_count,
            "extant_reverted_pct": round(100.0 * rev_count / max(1, rev_count + sab_count), 1),
        })
    return res, gk_results


def run_fixed_tree_pair(sq_bin: str, label: str, ids: list, reg_dir: str, reg_a: str, reg_b: str, td: str):
    """Align reg_a and reg_b on exact same taxa `ids`, extract ML trees from `squint ancestors`,
    and cross-evaluate `--tree fixed.nwk` in both directions to quantify topological recombination penalty."""
    fa_a_src = read_fa_dict(os.path.join(reg_dir, f"{reg_a}.unaligned.fa"))
    fa_b_src = read_fa_dict(os.path.join(reg_dir, f"{reg_b}.unaligned.fa"))
    shared = sorted(v for v in ids if v in fa_a_src and v in fa_b_src)
    if len(shared) < 5:
        return None
    mode_a = "dna" if reg_a in ("5UTR", "3UTR") else "codon"
    mode_b = "dna" if reg_b in ("5UTR", "3UTR") else "codon"

    fa_a = os.path.join(td, f"ft_{label}_{reg_a}.fa")
    fa_b = os.path.join(td, f"ft_{label}_{reg_b}.fa")
    write_fa(fa_a, [(v, fa_a_src[v]) for v in shared])
    write_fa(fa_b, [(v, fa_b_src[v]) for v in shared])

    hdb_a = os.path.join(td, f"ft_{label}_{reg_a}.hdb")
    hdb_b = os.path.join(td, f"ft_{label}_{reg_b}.hdb")
    subprocess.run([sq_bin, fa_a, "--mode", mode_a, "-T", "8", "--hdb", hdb_a], check=True, capture_output=True)
    subprocess.run([sq_bin, fa_b, "--mode", mode_b, "-T", "8", "--hdb", hdb_b], check=True, capture_output=True)

    # Native ancestors (ML branch length optimization on native topology)
    ja_nat = os.path.join(td, f"ft_{label}_{reg_a}_nat.json")
    jb_nat = os.path.join(td, f"ft_{label}_{reg_b}_nat.json")
    subprocess.run([sq_bin, "ancestors", hdb_a, "-j", ja_nat, "-T", "8"], check=True, capture_output=True)
    subprocess.run([sq_bin, "ancestors", hdb_b, "-j", jb_nat, "-T", "8"], check=True, capture_output=True)
    da_nat = json.load(open(ja_nat))[0]
    db_nat = json.load(open(jb_nat))[0]

    nwk_a = os.path.join(td, f"ft_{label}_{reg_a}.nwk")
    nwk_b = os.path.join(td, f"ft_{label}_{reg_b}.nwk")
    open(nwk_a, "w").write(da_nat["newick_tree"] + "\n")
    open(nwk_b, "w").write(db_nat["newick_tree"] + "\n")

    # Cross-tree fixed topology (re-optimizing branch lengths on the discordant topology!)
    ja_cross = os.path.join(td, f"ft_{label}_{reg_a}_on_{reg_b}.json")
    jb_cross = os.path.join(td, f"ft_{label}_{reg_b}_on_{reg_a}.json")
    subprocess.run([sq_bin, "ancestors", hdb_a, "--tree", nwk_b, "-j", ja_cross, "-T", "8"], check=True, capture_output=True)
    subprocess.run([sq_bin, "ancestors", hdb_b, "--tree", nwk_a, "-j", jb_cross, "-T", "8"], check=True, capture_output=True)
    da_cross = json.load(open(ja_cross))[0]
    db_cross = json.load(open(jb_cross))[0]

    # Exact nRF between the two trees
    la, sa, _ = parse_newick_splits_and_dists(da_nat["newick_tree"])
    lb, sb, _ = parse_newick_splits_and_dists(db_nat["newick_tree"])
    nrf = round(normalized_rf(sa, sb, len(set(la) & set(lb))), 4)

    ll_a_nat = da_nat["log_likelihood"]
    ll_a_cross = da_cross["log_likelihood"]
    ll_b_nat = db_nat["log_likelihood"]
    ll_b_cross = db_cross["log_likelihood"]
    pen_a = round(ll_a_nat - ll_a_cross, 2)
    pen_b = round(ll_b_nat - ll_b_cross, 2)
    n_sites_a = len(da_nat["nodes"][0]["sites"]) if da_nat["nodes"] else 1
    n_sites_b = len(db_nat["nodes"][0]["sites"]) if db_nat["nodes"] else 1
    return {
        "cohort": label,
        "reg_a": reg_a,
        "reg_b": reg_b,
        "n_taxa": len(shared),
        "nrf_a_vs_b": nrf,
        "ll_a_native": round(ll_a_nat, 2),
        "ll_a_on_tree_b": round(ll_a_cross, 2),
        "delta_ll_a_penalty": pen_a,
        "delta_ll_a_per_site": round(pen_a / max(1, n_sites_a), 4),
        "ll_b_native": round(ll_b_nat, 2),
        "ll_b_on_tree_a": round(ll_b_cross, 2),
        "delta_ll_b_penalty": pen_b,
        "delta_ll_b_per_site": round(pen_b / max(1, n_sites_b), 4),
        "combined_delta_ll": round(pen_a + pen_b, 2),
    }


def main():
    sq_bin = find_squint_bin()
    os.makedirs(TABLES_DIR, exist_ok=True)
    meta = {}
    with open(os.path.join(COHORT_DIR, "cohort_metadata.tsv")) as f:
        for r in csv.DictReader(f, delimiter="\t"):
            meta[r["version"]] = r

    asr_rows = []
    gk_rows = []
    ft_rows = []

    with tempfile.TemporaryDirectory(prefix="ev_asr_") as td:
        # ------------------------------------------------------------------
        # 4A: Blind Sabin-Parent ASR across PV1, PV2, PV3 (Sabin parent HELD OUT)
        # ------------------------------------------------------------------
        print("=== 4A: Blind Sabin-Parent ASR (Sabin Reference Held Out) ===", flush=True)
        for sero in ("PV1", "PV2", "PV3"):
            sab_id = SABIN_REFS[sero]
            reg_dir = os.path.join(COHORT_DIR, f"panel4_asr_{sero}_regions")
            vp1_all = read_fa_dict(os.path.join(reg_dir, "VP1.unaligned.fa"))
            ids_all = [v for v in sorted(vp1_all) if v != sab_id]
            # Split into non-recombinant vaccine descendants (Sabin-like + iVDPV) vs cVDPV/cVDPV-n vs all derived
            nonrec_ids = [v for v in ids_all if meta[v]["poliovirus_classification"] in ("Sabin-like", "iVDPV")]
            cvdpv_ids = [v for v in ids_all if meta[v]["poliovirus_classification"] in ("cVDPV", "cVDPV-n")]
            all_vdpv_ids = [v for v in ids_all if meta[v]["poliovirus_classification"] in ("Sabin-like", "iVDPV", "cVDPV", "cVDPV-n", "VDPV")]
            for clbl, cids in [("nonrecomb_SL_iVDPV", nonrec_ids), ("cVDPV_only", cvdpv_ids), ("all_vaccine_derived", all_vdpv_ids)]:
                for reg in ("5UTR", "VP1", "3D"):
                    ref_seq = read_fa_dict(os.path.join(reg_dir, f"{reg}.unaligned.fa"))[sab_id]
                    out = run_blind_asr_cohort(sq_bin, sero, clbl, cids, reg, ref_seq, td)
                    if out is None:
                        continue
                    r, gks = out
                    asr_rows.append(r)
                    gk_rows.extend(gks)
                    print(
                        f"  {sero} {clbl:20s} {reg:4s} (N={r['n_leaves_heldout_sabin']:2d}): "
                        f"root_nt_id={r['root_nt_id_to_heldout_sabin_pct']:6.2f}% "
                        f"(extant med={r['extant_median_nt_id_to_sabin_pct']:6.2f}%) "
                        f"AA={str(r['root_aa_id_to_heldout_sabin_pct']):>6s}% post={r['root_mean_map_posterior']:.4f}",
                        flush=True,
                    )

        print("\n=== Canonical Neurovirulence Gatekeeper Sites (Blind ASR vs Extant Reversion) ===", flush=True)
        for g in gk_rows:
            print(
                f"  {g['serotype']} {g['cohort']:20s} {g['locus']:16s}: true={g['sabin_true_state']} "
                f"pred={g['blind_asr_map_state']} hit={str(g['recovered_sabin']):5s} "
                f"post={g['asr_map_posterior']} | extant reverted={g['extant_reverted_count']}/{g['extant_reverted_count']+g['extant_sabin_count']} ({g['extant_reverted_pct']}%)",
                flush=True,
            )

        # ------------------------------------------------------------------
        # 4B: Fixed-Tree Recombination Test (`squint ancestors --tree fixed.nwk`)
        # ------------------------------------------------------------------
        print("\n=== 4B: Fixed-Tree Recombination Log-Likelihood Test (`--tree fixed.nwk`) ===", flush=True)
        p2_dir = os.path.join(COHORT_DIR, "panel2_evc_polio_recomb_regions")
        p2_ids = sorted(read_fa_dict(os.path.join(p2_dir, "VP1.unaligned.fa")).keys())

        p2_nonrec = [v for v in p2_ids if v in SABIN_REFS.values() or meta[v]["poliovirus_classification"] in ("Sabin-like", "iVDPV")]
        p2_recomb = [v for v in p2_ids if v in SABIN_REFS.values() or meta[v]["poliovirus_classification"] in ("cVDPV", "cVDPV-n", "wild")]
        p2_polio_all = [v for v in p2_ids if meta[v]["virus_type"] in ("PV1", "PV2", "PV3")]

        cohorts_ft = [
            ("P2_nonrecomb_Sabin_SL_iVDPV", p2_nonrec, p2_dir, "VP1", "3D"),
            ("P2_recomb_cVDPV_wild", p2_recomb, p2_dir, "VP1", "3D"),
            ("P2_all_Poliovirus", p2_polio_all, p2_dir, "VP1", "3D"),
            ("P2_all_EV_C_84", p2_ids, p2_dir, "VP1", "3D"),
            ("P2_nonrecomb_Sabin_SL_iVDPV", p2_nonrec, p2_dir, "5UTR", "VP1"),
            ("P2_recomb_cVDPV_wild", p2_recomb, p2_dir, "5UTR", "VP1"),
            ("P2_all_EV_C_84", p2_ids, p2_dir, "5UTR", "VP1"),
        ]
        # Also per-serotype VP1 <-> 3D on panel4
        for sero in ("PV1", "PV2", "PV3"):
            rdir = os.path.join(COHORT_DIR, f"panel4_asr_{sero}_regions")
            sids = sorted(read_fa_dict(os.path.join(rdir, "VP1.unaligned.fa")).keys())
            cohorts_ft.append((f"Panel4_{sero}_all", sids, rdir, "VP1", "3D"))

        for lbl, cids, rdir, ra, rb in cohorts_ft:
            res = run_fixed_tree_pair(sq_bin, lbl, cids, rdir, ra, rb, td)
            if res:
                ft_rows.append(res)
                print(
                    f"  {lbl:28s} {ra:4s}<->{rb:3s} (N={res['n_taxa']:2d}) nRF={res['nrf_a_vs_b']:.3f} | "
                    f"dLL({ra}|T_{rb})={res['delta_ll_a_penalty']:+8.2f} | "
                    f"dLL({rb}|T_{ra})={res['delta_ll_b_penalty']:+8.2f} | "
                    f"sum={res['combined_delta_ll']:+8.2f} nats",
                    flush=True,
                )

    with open(os.path.join(TABLES_DIR, "tableE4_blind_sabin_asr.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(asr_rows[0].keys()))
        w.writeheader()
        w.writerows(asr_rows)
    with open(os.path.join(TABLES_DIR, "tableE4b_gatekeeper_sites.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(gk_rows[0].keys()))
        w.writeheader()
        w.writerows(gk_rows)
    with open(os.path.join(TABLES_DIR, "tableE4c_fixed_tree_recomb.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(ft_rows[0].keys()))
        w.writeheader()
        w.writerows(ft_rows)
    with open(os.path.join(TABLES_DIR, "04_vdpv_ancestors.json"), "w") as f:
        json.dump({
            "blind_sabin_asr": asr_rows,
            "gatekeeper_sites": gk_rows,
            "fixed_tree_recombination": ft_rows,
        }, f, indent=2)
    print("Saved 04_vdpv_ancestors.json, tableE4_blind_sabin_asr.csv, tableE4b_gatekeeper_sites.csv, tableE4c_fixed_tree_recomb.csv!")


if __name__ == "__main__":
    main()
