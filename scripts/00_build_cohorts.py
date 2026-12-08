#!/usr/bin/env python3
"""Build all curated Enterovirus panels, exact 13-region genomic splits (5UTR..3UTR),
and provenance manifest from pinned famulare/enterovirus-genbank-curated Release 5.4.0.
"""
import csv
import gzip
import json
import os
import random
from collections import Counter, defaultdict

from common import (
    COHORT_DIR,
    DATA_DIR,
    REGIONS_13,
    SEED,
    collect_provenance,
    find_evgc_repo,
    infer_ev_species,
    load_evgc_metadata,
    sha256_file,
    write_fa,
)

# Exact Release 5.3.0 named problem accessions from docs/reproducibility.md
FRAG_SHIFTED_VP1 = [
    "JN203545", "MN888086", "KF413019", "KF413042", "KF413004",
    "KF413049", "KF412911", "KF413005", "HQ662313", "HQ662314", "KF413052",
]
FRAG_CODON_DELETED = [
    "AY960848", "AY960849", "AB162760", "AB162761", "DQ370161",
    "AY942641", "JX417882", "JX417883", "JN393203",
]
FRAG_NONCAPSID = ["AY962577", "JN393197", "JN393203"]


def load_region_coords(evgc_root: str) -> dict:
    p = os.path.join(evgc_root, "final", "alignments", "reference_region_coordinates.tsv")
    coords = defaultdict(dict)
    with open(p, "r", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            coords[r["serotype"]][r["region"]] = (int(r["start"]), int(r["end"]), int(r["length"]))
    return coords


def load_raw_sequences(evgc_root: str, wanted_versions: set) -> dict:
    p = os.path.join(evgc_root, "final", "canonical", "sequences.fasta.gz")
    out = {}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        k, buf = None, []
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if k in wanted_versions:
                    out[k] = "".join(buf).upper()
                k = ln[1:].split()[0]
                buf = []
            elif k in wanted_versions:
                buf.append(ln)
        if k in wanted_versions:
            out[k] = "".join(buf).upper()
    return out


def load_aligned_sequences(evgc_root: str, aln_file: str, wanted_accs: set) -> dict:
    p = os.path.join(evgc_root, "final", "alignments", aln_file)
    out = {}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        k, buf = None, []
        for ln in f:
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith(">"):
                if k in wanted_accs:
                    out[k] = "".join(buf).upper()
                k = ln[1:].split()[0]
                buf = []
            elif k in wanted_accs:
                buf.append(ln)
        if k in wanted_accs:
            out[k] = "".join(buf).upper()
    return out


def sample_diverse(candidates: list, k: int, rng: random.Random, prefer_clean_seqs: dict = None) -> list:
    """Deterministically sample up to k records maximizing year/country diversity and zero-N quality."""
    if len(candidates) <= k:
        return sorted(candidates, key=lambda r: r["version"])

    def quality_key(r):
        seq = prefer_clean_seqs.get(r["version"], "") if prefer_clean_seqs else ""
        n_ambig = sum(1 for c in seq if c not in "ACGT")
        yr = r.get("collection_year_earliest") or "9999"
        ct = r.get("country") or "ZZZ"
        return (n_ambig > 0, n_ambig, yr, ct, r["version"])

    # Sort deterministically, prefer 0-ambig records, then spread evenly across sorted year/country list
    ranked = sorted(candidates, key=quality_key)
    clean = [r for r in ranked if not prefer_clean_seqs or sum(1 for c in prefer_clean_seqs.get(r["version"], "") if c not in "ACGT") <= 2]
    pool = clean if len(clean) >= k else ranked
    pool_yr = sorted(pool, key=lambda r: (r.get("collection_year_earliest") or "0000", r.get("country") or "", r["version"]))
    if len(pool_yr) <= k:
        return pool_yr
    if k == 1:
        return [pool_yr[len(pool_yr) // 2]]
    # Stratified stride across sorted timeline/geography
    idxs = [int(round(i * (len(pool_yr) - 1) / (k - 1))) for i in range(k)]
    seen = set()
    picked = []
    for idx in idxs:
        while idx in seen and idx + 1 < len(pool_yr):
            idx += 1
        seen.add(idx)
        picked.append(pool_yr[idx])
    return picked


def dinuc_shuffle(seq: str, rng: random.Random) -> str:
    """Euler-like / block-2 shuffle preserving approximate dinucleotide composition."""
    pairs = [seq[i : i + 2] for i in range(0, len(seq) - 1, 2)]
    rem = seq[-1] if len(seq) % 2 == 1 else ""
    rng.shuffle(pairs)
    return "".join(pairs) + rem


def map_sabin2_region_cols(s2_aln: str, s2_raw: str, s2_coords: dict) -> dict:
    """Map exact 1-based Sabin 2 (AY184220.1) raw coordinates onto 0-based inclusive
    EV_unified_aln columns by anchoring each region's true raw nucleotide start
    directly into s2_aln (immune to internal deletions introduced by EV_unified_aln)."""
    s2_ug = s2_aln.replace("-", "").replace(".", "").upper()
    ug_to_col = [ci for ci, ch in enumerate(s2_aln) if ch not in ("-", ".")]
    col_starts = {}
    for i, reg in enumerate(REGIONS_13):
        st, _en, _ln = s2_coords[reg]
        if i == 0:
            col_starts[reg] = 0
            continue
        found = -1
        for k in (21, 15, 12):
            anc = s2_raw[st - 1 : st - 1 + k]
            hit = s2_ug.find(anc)
            if hit != -1:
                found = ug_to_col[hit]
                break
        if found == -1:
            for off in (2, 3, 6):
                anc = s2_raw[st - 1 + off : st - 1 + off + 12]
                hit = s2_ug.find(anc)
                if hit != -1:
                    found = ug_to_col[max(0, hit - off)]
                    break
        assert found != -1, f"Could not anchor Sabin 2 region {reg} (raw nt {st})"
        col_starts[reg] = found

    reg_cols = {}
    for i, reg in enumerate(REGIONS_13):
        c0 = col_starts[reg]
        c1 = (col_starts[REGIONS_13[i + 1]] - 1) if i + 1 < len(REGIONS_13) else (len(s2_aln) - 1)
        reg_cols[reg] = (c0, c1)
    # Composite cassettes P1, P2, P3
    reg_cols["P1"] = (reg_cols["VP4"][0], reg_cols["VP1"][1])
    reg_cols["P2"] = (reg_cols["2A"][0], reg_cols["2C"][1])
    reg_cols["P3"] = (reg_cols["3A"][0], reg_cols["3D"][1])
    return reg_cols


def find_raw_region_boundaries(raw_seq: str, aln_seq: str, reg_cols: dict) -> dict:
    """Losslessly partition raw_seq into all 13 regions + P1/P2/P3 by anchoring each
    region's start from EV_unified_aln onto raw_seq, so non-reference insertions
    (such as nOPV2's 61-nt 5' UTR cre5 that EV_unified_aln drops) are 100% preserved."""
    n = len(raw_seq)
    starts = {}
    cursor = 0
    for i, reg in enumerate(REGIONS_13):
        c0, c1 = reg_cols[reg]
        ung = aln_seq[c0 : c1 + 1].replace("-", "").replace(".", "").upper()
        if len(ung) < 20:
            starts[reg] = None
            continue
        if i == 0:
            starts[reg] = 0
            continue
        pos = -1
        for off in (0, 3, 6, 9, 12, 18):
            for k in (24, 18, 15, 12):
                if off + k <= len(ung):
                    anc = ung[off : off + k]
                    hit = raw_seq.find(anc, max(0, cursor))
                    if hit != -1 and hit - off >= cursor:
                        pos = hit - off
                        break
            if pos != -1:
                break
        if pos != -1:
            starts[reg] = pos
            cursor = pos
        else:
            starts[reg] = None

    # Convert starts into (start, end) spans for REGIONS_13
    spans = {}
    for i, reg in enumerate(REGIONS_13):
        st = starts.get(reg)
        if st is None:
            continue
        en = n
        for j in range(i + 1, len(REGIONS_13)):
            nxt = starts.get(REGIONS_13[j])
            if nxt is not None:
                en = nxt
                break
        if en - st >= 30:
            spans[reg] = raw_seq[st:en]
    for grp, first_r, last_r in [("P1", "VP4", "VP1"), ("P2", "2A", "2C"), ("P3", "3A", "3D")]:
        st = starts.get(first_r)
        if st is not None:
            idx_last = REGIONS_13.index(last_r)
            en = n
            for j in range(idx_last + 1, len(REGIONS_13)):
                nxt = starts.get(REGIONS_13[j])
                if nxt is not None:
                    en = nxt
                    break
            if en - st >= 60:
                spans[grp] = raw_seq[st:en]
    return spans


def extract_region_fastas(panel_name: str, selected_rows: list, aln_by_acc: dict, reg_cols: dict, raw_seqs: dict):
    """Write lossless raw-anchored unaligned FASTAs AND EV_unified_aln reference-aligned
    FASTAs for all 13 regions + P1/P2/P3."""
    reg_dir = os.path.join(COHORT_DIR, f"{panel_name}_regions")
    os.makedirs(reg_dir, exist_ok=True)
    # Precompute lossless raw partitions for every genome in panel
    raw_parts = {}
    for r in selected_rows:
        v, acc = r["version"], r["accession"]
        if v in raw_seqs and acc in aln_by_acc:
            raw_parts[v] = find_raw_region_boundaries(raw_seqs[v], aln_by_acc[acc], reg_cols)

    summary = {}
    for reg in REGIONS_13 + ["P1", "P2", "P3"]:
        c0, c1 = reg_cols[reg]
        unaligned_recs = []
        ref_aligned_recs = []
        raw_slices = {}
        for r in selected_rows:
            v, acc = r["version"], r["accession"]
            if acc not in aln_by_acc:
                continue
            sl = aln_by_acc[acc][c0 : c1 + 1]
            ung_ref = sl.replace("-", "").replace(".", "")
            ung_raw = raw_parts.get(v, {}).get(reg, ung_ref)
            if len(ung_raw) >= 30:
                raw_slices[v] = (sl, ung_raw)
        if not raw_slices:
            continue
        L_sl = len(next(iter(raw_slices.values()))[0])
        keep_cols = [i for i in range(L_sl) if any(raw_slices[v][0][i] != "-" for v in raw_slices)]
        for v in sorted(raw_slices):
            sl, ung_raw = raw_slices[v]
            unaligned_recs.append((v, ung_raw))
            ref_aligned_recs.append((v, "".join(sl[i] for i in keep_cols)))
        write_fa(os.path.join(reg_dir, f"{reg}.unaligned.fa"), unaligned_recs)
        write_fa(os.path.join(reg_dir, f"{reg}.ref_aln.fa"), ref_aligned_recs)
        lens = [len(s) for _, s in unaligned_recs]
        summary[reg] = {
            "n_seqs": len(unaligned_recs),
            "ref_cols": len(keep_cols),
            "min_nt": min(lens),
            "med_nt": sorted(lens)[len(lens) // 2],
            "max_nt": max(lens),
        }
    return summary


def main():
    rng = random.Random(SEED)
    evgc_root = find_evgc_repo()
    os.makedirs(COHORT_DIR, exist_ok=True)

    meta = load_evgc_metadata(evgc_root)
    by_acc = {r["accession"]: r for r in meta.values()}
    coords = load_region_coords(evgc_root)

    # Filter full-length candidate genomes (>= 7200 nt) present in EV_unified_aln
    fg_rows = [r for r in meta.values() if r["sequence_length_nt"] and int(r["sequence_length_nt"]) >= 7200]
    fg_versions = {r["version"] for r in fg_rows}

    # Also include all nOPV-family records + Release 5.3.0 fragment stress records + DI particles
    nopv_all = [r for r in meta.values() if r["poliovirus_classification"] in ("nOPV", "nOPV-L", "cVDPV-n", "VDPV-n")]
    di_all = [r for r in meta.values() if r["poliovirus_classification"] == "defective-interfering particle"]
    frag_accs = set(FRAG_SHIFTED_VP1 + FRAG_CODON_DELETED + FRAG_NONCAPSID)
    frag_rows = [by_acc[a] for a in sorted(frag_accs) if a in by_acc]

    wanted_versions = fg_versions | {r["version"] for r in nopv_all + di_all + frag_rows}
    print(f"Loading {len(wanted_versions):,} raw sequences from Release 5.4.0...", flush=True)
    raw_seqs = load_raw_sequences(evgc_root, wanted_versions)

    # Helper to filter clean full genomes (>=7300 nt, <=2 ambiguous nt)
    def clean_fg(pred_fn, min_len=7300):
        out = []
        for r in fg_rows:
            if not pred_fn(r):
                continue
            s = raw_seqs.get(r["version"], "")
            if len(s) >= min_len:
                out.append(r)
        return out

    # Sabin canonical refs
    sabin1 = by_acc["AY184219"]
    sabin2 = by_acc["AY184220"]
    sabin3 = by_acc["AY184221"]
    nopv2_ref = by_acc["MZ245455"]
    nopv1_ref = by_acc["OR253701"]
    nopv3_ref = by_acc["OR253702"]

    # ------------------------------------------------------------------
    # PANEL 1: ev_genus_4species (64 full genomes, 16 per EV-A/B/C/D) + 12 decoys
    # ------------------------------------------------------------------
    p1_rows = []
    # EV-A (16)
    for vt, k in [("EV-A71", 4), ("CVA6", 4), ("CVA10", 4), ("CVA16", 4)]:
        p1_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt), k, rng, raw_seqs)
    # EV-B (16)
    for vt, k in [("CVB3", 3), ("CVB5", 3), ("E6", 3), ("E11", 3), ("CVA9", 2), ("E19", 2)]:
        p1_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt), k, rng, raw_seqs)
    # EV-C (16)
    p1_rows += [sabin1, sabin2, sabin3]
    for vt, k in [("PV1", 1), ("PV2", 1), ("PV3", 1)]:
        p1_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt and r["poliovirus_classification"] == "wild"), k, rng, raw_seqs)
    for vt, k in [("CVA24", 2), ("CVA21", 2), ("CVA13", 2), ("CVA20", 2), ("CVA11", 1), ("EV-C99", 1)]:
        p1_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt), k, rng, raw_seqs)
    # EV-D (16)
    p1_rows += sample_diverse(clean_fg(lambda r: r["virus_type"] == "EV-D68"), 16, rng, raw_seqs)
    # Deduplicate preserving order
    seen_v = set()
    p1_rows = [r for r in p1_rows if not (r["version"] in seen_v or seen_v.add(r["version"]))]
    print(f"Panel 1 (ev_genus_4species): N={len(p1_rows)} | species={Counter(infer_ev_species(r) for r in p1_rows)}")

    # ------------------------------------------------------------------
    # PANEL 2: evc_polio_recomb (84 full genomes: Polio serotypes/classes + EV-C NPEVs)
    # ------------------------------------------------------------------
    p2_rows = [sabin1, sabin2, sabin3, nopv2_ref, nopv1_ref, nopv3_ref]
    for vt, cls, k in [
        ("PV1", "wild", 6), ("PV2", "wild", 4), ("PV3", "wild", 5),
        ("PV1", "Sabin-like", 4), ("PV2", "Sabin-like", 4), ("PV3", "Sabin-like", 4),
        ("PV1", "cVDPV", 6), ("PV2", "cVDPV", 6), ("PV3", "cVDPV", 6),
        ("PV1", "iVDPV", 4), ("PV2", "iVDPV", 4), ("PV3", "iVDPV", 4),
    ]:
        p2_rows += sample_diverse(
            clean_fg(lambda r, vt=vt, cls=cls: r["virus_type"] == vt and r["poliovirus_classification"] == cls),
            k, rng, raw_seqs,
        )
    # nOPV-L (3), cVDPV-n intact cre5 (len >= 7480, 2) + recombined cre5-lost (len < 7460, 2)
    p2_rows += sample_diverse(clean_fg(lambda r: r["poliovirus_classification"] == "nOPV-L", min_len=7440), 3, rng, raw_seqs)
    p2_rows += sample_diverse(clean_fg(lambda r: r["poliovirus_classification"] == "cVDPV-n", min_len=7480), 2, rng, raw_seqs)
    p2_rows += sample_diverse(
        [r for r in clean_fg(lambda r: r["poliovirus_classification"] == "cVDPV-n", min_len=7400) if int(r["sequence_length_nt"]) <= 7460],
        2, rng, raw_seqs,
    )
    # Co-circulating EV-C NPEVs (14)
    for vt, k in [
        ("CVA24", 2), ("CVA21", 2), ("CVA20", 2), ("CVA13", 2), ("CVA11", 2),
        ("CVA1", 1), ("CVA19", 1), ("CVA22", 1), ("EV-C99", 1),
    ]:
        p2_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt), k, rng, raw_seqs)
    seen_v = set()
    p2_rows = [r for r in p2_rows if not (r["version"] in seen_v or seen_v.add(r["version"]))]
    print(f"Panel 2 (evc_polio_recomb): N={len(p2_rows)} | classes={Counter((r['virus_type'], r['poliovirus_classification']) for r in p2_rows).most_common(12)}")

    # ------------------------------------------------------------------
    # PANEL 3: nopv2_cre (ALL 59 nOPV-family genomes + 3 Sabin refs + 6 PV2 Sabin-like/cVDPV2 + 6 EV-C NPEVs)
    # ------------------------------------------------------------------
    p3_rows = [sabin1, sabin2, sabin3] + sorted(nopv_all, key=lambda r: r["version"])
    p3_rows += sample_diverse(clean_fg(lambda r: r["virus_type"] == "PV2" and r["poliovirus_classification"] == "Sabin-like"), 3, rng, raw_seqs)
    p3_rows += sample_diverse(clean_fg(lambda r: r["virus_type"] == "PV2" and r["poliovirus_classification"] == "cVDPV"), 3, rng, raw_seqs)
    for vt in ["CVA24", "CVA20", "CVA13", "CVA11", "CVA21", "EV-C99"]:
        p3_rows += sample_diverse(clean_fg(lambda r, vt=vt: r["virus_type"] == vt), 1, rng, raw_seqs)
    seen_v = set()
    p3_rows = [r for r in p3_rows if not (r["version"] in seen_v or seen_v.add(r["version"]))]
    print(f"Panel 3 (nopv2_cre): N={len(p3_rows)}")

    # ------------------------------------------------------------------
    # PANEL 4: sabin_vdpv_asr (PV1, PV2, PV3 trajectories for ancestral reversion & --tree test)
    # ------------------------------------------------------------------
    p4_by_sero = {}
    for sero, sref in [("PV1", sabin1), ("PV2", sabin2), ("PV3", sabin3)]:
        srows = [sref]
        for cls, k in [("Sabin-like", 8), ("iVDPV", 6), ("cVDPV", 8), ("wild", 6)]:
            cands = clean_fg(lambda r, s=sero, c=cls: r["virus_type"] == s and r["poliovirus_classification"] == c)
            srows += sample_diverse(cands, k, rng, raw_seqs)
        if sero == "PV2":
            srows += [nopv2_ref]
            srows += sample_diverse(clean_fg(lambda r: r["poliovirus_classification"] == "nOPV-L", min_len=7440), 3, rng, raw_seqs)
            srows += sample_diverse(clean_fg(lambda r: r["poliovirus_classification"] == "cVDPV-n", min_len=7400), 4, rng, raw_seqs)
        seen_v = set()
        srows = [r for r in srows if not (r["version"] in seen_v or seen_v.add(r["version"]))]
        p4_by_sero[sero] = srows
        print(f"Panel 4 ({sero} ASR): N={len(srows)}")

    # ------------------------------------------------------------------
    # PANEL 5: fragment_placement_stress (20 full-genome backbones + ALL exact Release 5.3.0 named fragments + 4 DI particles)
    # ------------------------------------------------------------------
    p5_backbones = [sabin1, sabin2, sabin3]
    for vt, k in [
        ("PV1", 2), ("PV2", 2), ("PV3", 2),
        ("CVA24", 2), ("CVA19", 2), ("CVA22", 2), ("CVA1", 1), ("EV-C99", 2),
        ("CVB3", 1), ("E11", 1),
    ]:
        if vt.startswith("PV"):
            cands = clean_fg(lambda r, vt=vt: r["virus_type"] == vt and r["poliovirus_classification"] in ("wild", "cVDPV"))
        else:
            cands = clean_fg(lambda r, vt=vt: r["virus_type"] == vt)
        p5_backbones += sample_diverse(cands, k, rng, raw_seqs)
    seen_v = set()
    p5_backbones = [r for r in p5_backbones if not (r["version"] in seen_v or seen_v.add(r["version"]))]
    p5_di = sorted(di_all, key=lambda r: (-int(r["sequence_length_nt"]), r["version"]))[:4]
    p5_rows = p5_backbones + [r for r in frag_rows if r["version"] not in seen_v] + [r for r in p5_di if r["version"] not in seen_v]
    seen_v = set()
    p5_rows = [r for r in p5_rows if not (r["version"] in seen_v or seen_v.add(r["version"]))]
    print(f"Panel 5 (fragment_stress): N={len(p5_rows)} (backbones={len(p5_backbones)}, named_frags={len(frag_rows)}, DI={len(p5_di)})")

    # ------------------------------------------------------------------
    # PANEL 6: hybrid_genomes (16 full genomes: 4 per EV-A/B/C/D for full 7.4kb --mode hybrid benchmark)
    # ------------------------------------------------------------------
    p6_rows = []
    for sp in ("EV-A", "EV-B", "EV-C", "EV-D"):
        sp_pool = [r for r in p1_rows if infer_ev_species(r) == sp]
        if sp == "EV-C":
            p6_rows += [sabin1, sabin2, sabin3, [r for r in sp_pool if r["virus_type"] == "CVA24"][0]]
        else:
            p6_rows += sp_pool[:4]
    print(f"Panel 6 (hybrid_genomes): N={len(p6_rows)}")

    # Gather all unique accessions needed from EV_unified_aln.fasta.gz
    all_panel_rows = p1_rows + p2_rows + p3_rows + p4_by_sero["PV1"] + p4_by_sero["PV2"] + p4_by_sero["PV3"] + p5_rows + p6_rows
    all_accs = {r["accession"] for r in all_panel_rows} | {"AY184219", "AY184220", "AY184221"}
    print(f"Loading {len(all_accs)} aligned reference sequences from EV_unified_aln.fasta.gz...", flush=True)
    ev_aln = load_aligned_sequences(evgc_root, "EV_unified_aln.fasta.gz", all_accs)
    reg_cols = map_sabin2_region_cols(ev_aln["AY184220"], raw_seqs["AY184220.1"], coords["PV2"])
    print("Mapped 13 regions + P1/P2/P3 via AY184220 in EV_unified_aln:", reg_cols)

    # Write full-genome FASTAs and region splits
    def write_panel_full(name: str, rows_list: list, include_ref: bool = True):
        recs = [(r["version"], raw_seqs[r["version"]]) for r in rows_list if r["version"] in raw_seqs]
        write_fa(os.path.join(COHORT_DIR, f"{name}.full.fa"), recs)
        if include_ref:
            ref_recs = []
            alns = {r["version"]: ev_aln[r["accession"]] for r in rows_list if r["accession"] in ev_aln}
            if alns:
                L = len(next(iter(alns.values())))
                keep = [i for i in range(L) if any(alns[v][i] != "-" for v in alns)]
                for v in sorted(alns):
                    ref_recs.append((v, "".join(alns[v][i] for i in keep)))
                write_fa(os.path.join(COHORT_DIR, f"{name}.ref_full_aln.fa"), ref_recs)

    write_panel_full("panel1_ev_genus", p1_rows)
    write_panel_full("panel2_evc_polio_recomb", p2_rows)
    write_panel_full("panel3_nopv2_cre", p3_rows)
    for sero, srows in p4_by_sero.items():
        write_panel_full(f"panel4_asr_{sero}", srows)
    write_panel_full("panel5_fragment_stress", p5_rows)
    write_panel_full("panel5_backbones", p5_backbones)
    write_panel_full("panel5_fragments_only", [r for r in p5_rows if r["version"] not in {b["version"] for b in p5_backbones}], include_ref=False)
    write_panel_full("panel6_hybrid_genomes", p6_rows)

    # Build Panel 1 + 12 negative-control decoys (6 reversed + 6 dinucleotide-shuffled) on VP1 and 3D and 5UTR
    p1_reg_sum = extract_region_fastas("panel1_ev_genus", p1_rows, ev_aln, reg_cols, raw_seqs)
    p2_reg_sum = extract_region_fastas("panel2_evc_polio_recomb", p2_rows, ev_aln, reg_cols, raw_seqs)
    p3_reg_sum = extract_region_fastas("panel3_nopv2_cre", p3_rows, ev_aln, reg_cols, raw_seqs)
    p4_reg_sum = {}
    for sero, srows in p4_by_sero.items():
        p4_reg_sum[sero] = extract_region_fastas(f"panel4_asr_{sero}", srows, ev_aln, reg_cols, raw_seqs)
    p6_reg_sum = extract_region_fastas("panel6_hybrid_genomes", p6_rows, ev_aln, reg_cols, raw_seqs)

    # Generate 12 matched decoys (6 reversed + 6 dinuc-shuffled) for panel1 VP1 and 3D specificity test
    for reg in ("5UTR", "VP1", "3D"):
        real_fa = os.path.join(COHORT_DIR, "panel1_ev_genus_regions", f"{reg}.unaligned.fa")
        real_recs = []
        with open(real_fa) as f:
            k, buf = None, []
            for ln in f:
                ln = ln.strip()
                if ln.startswith(">"):
                    if k: real_recs.append((k, "".join(buf)))
                    k = ln[1:].split()[0]; buf = []
                elif ln: buf.append(ln)
            if k: real_recs.append((k, "".join(buf)))
        decoys = []
        # Pick 6 spread across the 4 species
        dec_src = [real_recs[i] for i in (0, 10, 20, 32, 44, 56)]
        for i, (k, s) in enumerate(dec_src):
            decoys.append((f"DECOY_REV|{k}", s[::-1]))
            decoys.append((f"DECOY_SHUF|{k}", dinuc_shuffle(s, rng)))
        write_fa(os.path.join(COHORT_DIR, f"panel1_decoy_{reg}.fa"), real_recs + decoys)

    # Write unified metadata table for all selected sequences across panels
    panel_membership = defaultdict(list)
    for pname, plist in [
        ("panel1_ev_genus", p1_rows),
        ("panel2_evc_polio_recomb", p2_rows),
        ("panel3_nopv2_cre", p3_rows),
        ("panel4_asr_PV1", p4_by_sero["PV1"]),
        ("panel4_asr_PV2", p4_by_sero["PV2"]),
        ("panel4_asr_PV3", p4_by_sero["PV3"]),
        ("panel5_fragment_stress", p5_rows),
        ("panel6_hybrid_genomes", p6_rows),
    ]:
        for r in plist:
            panel_membership[r["version"]].append(pname)

    meta_out = os.path.join(COHORT_DIR, "cohort_metadata.tsv")
    fields = [
        "version", "accession", "species", "virus_group", "virus_type",
        "poliovirus_classification", "sequence_scope", "sequence_length_nt",
        "collection_year_earliest", "country", "isolate_name", "panels",
    ]
    with open(meta_out, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        for v in sorted(panel_membership):
            r = meta[v]
            w.writerow({
                "version": v,
                "accession": r["accession"],
                "species": infer_ev_species(r),
                "virus_group": r["virus_group"],
                "virus_type": r["virus_type"],
                "poliovirus_classification": r["poliovirus_classification"],
                "sequence_scope": r["sequence_scope"],
                "sequence_length_nt": r["sequence_length_nt"],
                "collection_year_earliest": r["collection_year_earliest"],
                "country": r["country"],
                "isolate_name": r["isolate_name"],
                "panels": ",".join(panel_membership[v]),
            })

    # Write manifest.json with full release 5.4.0 audit + provenance
    raw_manifest = json.load(open(os.path.join(evgc_root, "raw", "raw_manifest.json")))
    manifest = {
        "provenance": collect_provenance(),
        "raw_manifest": raw_manifest,
        "release_5_4_0_audit": {
            "total_records": len(meta),
            "poliovirus_vouched": sum(1 for r in meta.values() if r["virus_group"] == "poliovirus"),
            "non_polio_provisional": sum(1 for r in meta.values() if r["virus_group"] != "poliovirus"),
            "full_genomes_ge7000": sum(1 for r in meta.values() if r["sequence_length_nt"] and int(r["sequence_length_nt"]) >= 7000),
            "poliovirus_full_ge7000": sum(1 for r in meta.values() if r["virus_group"] == "poliovirus" and r["sequence_length_nt"] and int(r["sequence_length_nt"]) >= 7000),
            "npev_full_ge7000": sum(1 for r in meta.values() if r["virus_group"] != "poliovirus" and r["sequence_length_nt"] and int(r["sequence_length_nt"]) >= 7000),
            "nopv_family_records": len(nopv_all),
            "di_particles": len(di_all),
        },
        "sabin2_region_coords": coords["PV2"],
        "sabin2_ev_aln_cols": reg_cols,
        "panels": {
            "panel1_ev_genus": {"n_seqs": len(p1_rows), "regions": p1_reg_sum},
            "panel2_evc_polio_recomb": {"n_seqs": len(p2_rows), "regions": p2_reg_sum},
            "panel3_nopv2_cre": {"n_seqs": len(p3_rows), "regions": p3_reg_sum},
            "panel4_asr": {k: {"n_seqs": len(v), "regions": p4_reg_sum[k]} for k, v in p4_by_sero.items()},
            "panel5_fragment_stress": {"n_seqs": len(p5_rows), "n_backbones": len(p5_backbones), "n_named_frags": len(frag_rows), "n_di": len(p5_di)},
            "panel6_hybrid_genomes": {"n_seqs": len(p6_rows), "regions": p6_reg_sum},
        },
    }
    man_path = os.path.join(DATA_DIR, "manifest.json")
    with open(man_path, "w", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2)
    print(f"Wrote {man_path} and {meta_out} cleanly!")


if __name__ == "__main__":
    main()
