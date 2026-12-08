#!/usr/bin/env python3
"""Automated end-to-end verification: cross-checks every key metric across results/tables/
JSON/CSV artifacts against manuscript/supplementary_enterovirus_study.tex,
manuscript/supplementary_enterovirus_study.md, and README.md."""
import csv
import json
import os
import sys

from common import ARCHIVES_DIR, DATA_DIR, FIGURES_DIR, REPO_ROOT, TABLES_DIR

MS_TEX = os.path.join(REPO_ROOT, "manuscript", "supplementary_enterovirus_study.tex")
MS_MD = os.path.join(REPO_ROOT, "manuscript", "supplementary_enterovirus_study.md")
README = os.path.join(REPO_ROOT, "README.md")


def main():
    checks = []

    def check(name: str, cond: bool, detail: str = ""):
        checks.append((name, bool(cond), detail))
        if not cond:
            print(f"  [FAIL] {name}: {detail}")

    tex = open(MS_TEX, encoding="utf-8").read()
    md = open(MS_MD, encoding="utf-8").read()
    rd = open(README, encoding="utf-8").read()

    # 1. File existence checks
    for fn in [
        "01_hybrid_and_modes.json", "02_nopv2_cre_translocation.json",
        "03_13region_recombination.json", "04_vdpv_ancestors.json",
        "05_fragments_frameshifts_bubbles.json", "06_prototypes.json",
        "tableE1_hybrid_and_modes.csv", "tableE1b_decoy_specificity.csv",
        "tableE2_nopv2_cre_per_seq.csv", "tableE2b_cre5_translocation_scan.csv",
        "tableE3_13region_stats.csv", "tableE3b_panel2_nrf_matrix.csv",
        "tableE3c_recomb_per_genome.csv", "tableE4_blind_sabin_asr.csv",
        "tableE4b_gatekeeper_sites.csv", "tableE4c_fixed_tree_recomb.csv",
        "tableE5_fragment_stress.csv", "tableE5b_hdb_subset_13regions.csv",
        "tableE5c_frameshift_repair.csv",
    ]:
        p = os.path.join(TABLES_DIR, fn)
        check(f"table_exists:{fn}", os.path.isfile(p) and os.path.getsize(p) > 0, p)

    for arch in [
        "ev_4species_12genomes_hybrid.hdb", "nopv2_5utr_cre5.hdb",
        "evc_polio_vp1.hdb", "evc_polio_3d.hdb", "ev_fragment_stress.hdb",
    ]:
        p = os.path.join(ARCHIVES_DIR, arch)
        check(f"archive_exists:{arch}", os.path.isfile(p) and os.path.getsize(p) > 0, p)

    for fig in [
        "figE1_hybrid_orf_and_modes", "figE2_nopv2_cre_translocation",
        "figE3_13region_recombination", "figE4_vdpv_asr_and_fixed_tree",
        "figE5_fragments_frameshifts_bubbles", "figE6_prototypes_recomb_mosaic",
    ]:
        for ext in ("pdf", "svg", "png"):
            p = os.path.join(FIGURES_DIR, f"{fig}.{ext}")
            check(f"figure_exists:{fig}.{ext}", os.path.isfile(p) and os.path.getsize(p) > 1000, p)

    # 2. Load all JSON tables and verify exact figures appear in .tex, .md, and README.md
    man = json.load(open(os.path.join(DATA_DIR, "manifest.json")))
    d1 = json.load(open(os.path.join(TABLES_DIR, "01_hybrid_and_modes.json")))
    d2 = json.load(open(os.path.join(TABLES_DIR, "02_nopv2_cre_translocation.json")))
    d3 = json.load(open(os.path.join(TABLES_DIR, "03_13region_recombination.json")))
    d4 = json.load(open(os.path.join(TABLES_DIR, "04_vdpv_ancestors.json")))
    d5 = json.load(open(os.path.join(TABLES_DIR, "05_fragments_frameshifts_bubbles.json")))
    d6 = json.load(open(os.path.join(TABLES_DIR, "06_prototypes.json")))

    def in_all(tag: str, tok: str, docs=("tex", "md", "rd")):
        mp = {"tex": tex, "md": md, "rd": rd}
        for dn in docs:
            check(f"{tag}:{dn}:{tok}", tok in mp[dn], f"missing '{tok}' in {dn}")

    # Provenance & Release 5.4.0 audit
    check("evgc_total_24305", man["release_5_4_0_audit"]["total_records"] == 24305)
    check("evgc_full_3639", man["release_5_4_0_audit"]["full_genomes_ge7000"] == 3639)
    in_all("audit_total", "24,305")
    in_all("audit_full", "3,639")
    in_all("squint_rev", man["provenance"]["squint_commit"])

    # Investigation 1
    orf = d1["unsupervised_orf_discovery"]
    hb = {r["method"]: r for r in d1["hybrid_benchmark"]}
    check("orf_prec", round(100 * orf["coding_precision"], 2) == 99.73)
    check("orf_rec", round(100 * orf["coding_recall"], 2) == 94.99)
    check("orf_spec", round(100 * orf["coding_specificity"], 2) == 97.86)
    check("orf_f1", orf["coding_f1"] == 0.973)
    in_all("inv1_orf_prec", "99.73")
    in_all("inv1_orf_rec", "94.99")
    in_all("inv1_orf_f1", "0.973")
    in_all("inv1_hyb_f1", f"{hb['squint_hybrid']['pair_f1']:.4f}")
    in_all("inv1_mafft_f1", f"{hb['mafft_auto']['pair_f1']:.4f}")
    for dec in d1["decoy_specificity"]:
        if dec["method"].startswith("squint"):
            check(f"inv1_decoy_sq_{dec['region']}", dec["real_decoy_fp"] == 0)
        else:
            check(f"inv1_decoy_mf_{dec['region']}", dec["real_decoy_fp"] == 12)

    # Investigation 2
    aud = d2["curated_alignment_cre5_audit"]
    check("inv2_ev_erased", aud["EV_unified_aln.fasta.gz"]["cre5_silently_erased"] == 36)
    check("inv2_polio_erased", aud["POLIO_unified_aln.fasta.gz"]["cre5_silently_erased"] == 36)
    check("inv2_pv2_erased", aud["PV2_unified_aln.fasta.gz"]["cre5_silently_erased"] == 34)
    check("inv2_sq_preserved", aud["squint_hdb_roundtrip"]["intact_cre5_preserved"] == 36)
    check("inv2_sq_erased_zero", aud["squint_hdb_roundtrip"]["cre5_silently_erased"] == 0)
    check("inv2_sq_byte_exact", aud["squint_hdb_roundtrip"]["byte_exact_matches"] == 73)
    check("inv2_cre2c_ko", d2["cre2c_synonymous_knockout"]["nt_substitutions"] == 8 and d2["cre2c_synonymous_knockout"]["aa_differences"] == 0)
    t2c = [r for r in d2["translocation_scan"] if r["target_region"] == "2C"]
    check("inv2_transloc_3hits", len(t2c) == 3 and all(r["mdl_gain_nats"] == 40.21 for r in t2c))
    in_all("inv2_gain", "40.21")
    in_all("inv2_map_start", "4442")
    in_all("inv2_map_end", "4504")
    in_all("inv2_pv576895", "PV576895.1")
    in_all("inv2_36_36", "36/36")
    in_all("inv2_34_34", "34/34")

    # Investigation 3
    for r in ("VP2", "VP3", "VP1", "2A", "2B", "2C", "3A", "3B", "3C", "3D", "3UTR"):
        check(f"inv3_p1_ari_{r}", d3["panel1_regions"][r]["tree4_species_ari"] == 1.0)
    for r in ("VP2", "VP3", "VP1", "P1"):
        check(f"inv3_p2_ari_{r}", d3["panel2_regions"][r]["polio3_sero_ari"] == 1.0)
    check("inv3_p2_2a_drop", round(d3["panel2_regions"]["2A"]["polio3_sero_ari"], 3) == 0.223)
    check("inv3_p2_3d_drop", round(d3["panel2_regions"]["3D"]["polio3_sero_ari"], 3) == 0.041)
    in_all("inv3_2a_ari", "0.223")
    in_all("inv3_3d_ari", "0.041")
    in_all("inv3_sl_d3d", "0.0007")
    in_all("inv3_cv_d3d", "0.1417")
    in_all("inv3_cvn_d3d", "0.1699")

    # Investigation 4
    amap = {(r["serotype"], r["cohort"], r["region"]): r for r in d4["blind_sabin_asr"]}
    check("inv4_pv1_cv_vp1", amap[("PV1", "cVDPV_only", "VP1")]["root_nt_id_to_heldout_sabin_pct"] == 99.23)
    check("inv4_pv2_cv_vp1", amap[("PV2", "cVDPV_only", "VP1")]["root_nt_id_to_heldout_sabin_pct"] == 99.56)
    check("inv4_pv3_cv_vp1", amap[("PV3", "cVDPV_only", "VP1")]["root_nt_id_to_heldout_sabin_pct"] == 99.33)
    gk_all = [r for r in d4["gatekeeper_sites"] if r["cohort"] == "all_vaccine_derived"]
    check("inv4_gk_6of6_reverted", len(gk_all) == 6 and all(not r["recovered_sabin"] for r in gk_all))
    ft = {(r["cohort"], r["reg_a"], r["reg_b"]): r for r in d4["fixed_tree_recombination"]}
    check("inv4_ft_nonrec", ft[("P2_nonrecomb_Sabin_SL_iVDPV", "5UTR", "VP1")]["combined_delta_ll"] == 39.67)
    check("inv4_ft_recomb", ft[("P2_recomb_cVDPV_wild", "5UTR", "VP1")]["combined_delta_ll"] == 2448.84)
    in_all("inv4_pv1_vp1", "99.23")
    in_all("inv4_pv2_vp1", "99.56")
    in_all("inv4_pv3_vp1", "99.33")
    in_all("inv4_ft_nr", "39.67")
    in_all("inv4_ft_rc", "2,448.84", docs=("md", "rd"))
    check("inv4_ft_rc_tex", "2{,}448.84" in tex)

    # Investigation 5
    fsum = d5["fragment_summary"]
    check("inv5_byte_exact", fsum["squint_hdb_byte_exact"] == "46/46" and fsum["squint_total_nt_lost"] == 0)
    check("inv5_vp1_mean_id", fsum["shifted_vp1_sq_mean_id"] == 81.59 and fsum["shifted_vp1_mf_kl_mean_id"] == 80.02)
    check("inv5_subset_13of13", all(r["lossless_contains_region"] for r in d5["subset_13regions"]))
    check("inv5_fs_fp_zero", d5["frameshift_benchmark"]["control_false_positives"] == 0)
    check("inv5_fs_lossless", all(r["lossless_orig_input_preserved"] for r in d5["frameshift_benchmark"]["rows"]))
    vb = d5["vp1_horizon_bubbles"]
    check("inv5_vp1_or", round(vb["odds_ratio"], 2) == 14.00 and vb["fisher_p_value"] < 1e-23)
    in_all("inv5_46_46", "46/46")
    in_all("inv5_81_59", "81.59")
    in_all("inv5_loop_pct", "72.1")
    in_all("inv5_core_pct", "15.6")
    in_all("inv5_or", "14.00")

    # Investigation 6
    check("inv6_pa_auc", d6["prototype_a_recomb"]["auc_max_2C_3D"] == 0.928)
    check("inv6_pb_100", d6["prototype_b_mosaic_classifier"]["four_species_vp1_loo_acc_pct"] == 100.0 and d6["prototype_b_mosaic_classifier"]["evc_p1_serotype_loo_acc_pct"] == 100.0)
    check("inv6_pc_auc", d6["prototype_c_fragment_qc_gate"]["roc_auc"] == 1.0 and d6["prototype_c_fragment_qc_gate"]["nucleotides_deleted"] == 0)
    check("inv6_pd_auc", d6["prototype_d_translocation_scanner"]["roc_auc"] == 1.0 and d6["prototype_d_translocation_scanner"]["fp_at_15nats"] == 0)
    in_all("inv6_pa_auc_txt", "0.928")
    in_all("inv6_pd_margin", "39.06")

    passed = sum(1 for _, ok, _ in checks if ok)
    total = len(checks)
    print(f"Verification complete: {passed}/{total} checks passed!")
    if passed != total:
        sys.exit(1)


if __name__ == "__main__":
    main()
