#!/usr/bin/env python3
"""Shared utilities for squint-enterovirus-study: FASTA/GZIP I/O, binary discovery,
ARI/NMI clustering metrics, tree Robinson-Foulds & patristic distance metrics,
controlled MSA evaluation, and Miller-Madow entropy."""
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import re
import shutil
import subprocess
from collections import Counter, defaultdict

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_ROOT, "data")
COHORT_DIR = os.path.join(DATA_DIR, "cohorts")
RESULTS_DIR = os.path.join(REPO_ROOT, "results")
TABLES_DIR = os.path.join(RESULTS_DIR, "tables")
ARCHIVES_DIR = os.path.join(RESULTS_DIR, "archives")
ISLANDS_DIR = os.path.join(RESULTS_DIR, "islands")
FIGURES_DIR = os.path.join(REPO_ROOT, "manuscript", "figures")
WORK_DIR = os.path.join(REPO_ROOT, ".work")

EV_REPO_CANDIDATES = [
    os.environ.get("EVGC_REPO"),
    "/Users/lshsf3/.gemini/antigravity/brain/9b1bcc3a-cc65-4325-9a81-9a007438440e/scratch/ev_repo",
    os.path.join(WORK_DIR, "enterovirus-genbank-curated"),
]

SEED = 20261208

REGIONS_13 = [
    "5UTR", "VP4", "VP2", "VP3", "VP1",
    "2A", "2B", "2C", "3A", "3B", "3C", "3D", "3UTR",
]
CODING_REGIONS_11 = [
    "VP4", "VP2", "VP3", "VP1", "2A", "2B", "2C", "3A", "3B", "3C", "3D",
]


def find_evgc_repo() -> str:
    for c in EV_REPO_CANDIDATES:
        if c and os.path.isdir(os.path.join(c, "final", "canonical")):
            return os.path.abspath(c)
    raise FileNotFoundError(
        "Could not locate enterovirus-genbank-curated checkout. Set EVGC_REPO."
    )


def find_squint_bin() -> str:
    env_bin = os.environ.get("SQUINT_BIN")
    cands = [
        env_bin,
        os.path.join(REPO_ROOT, "..", "lab", "code", "squint", "target", "release", "squint"),
        shutil.which("squint"),
    ]
    for c in cands:
        if c and os.path.isfile(c):
            return os.path.abspath(c)
    raise FileNotFoundError("Could not locate SQUINT PR #8 binary. Set SQUINT_BIN.")


def find_mafft_bin() -> str:
    env_bin = os.environ.get("MAFFT_BIN")
    cands = [
        env_bin,
        os.path.join(REPO_ROOT, "..", "squint-rdrp-study", ".work", "mafft_install", "bin", "mafft"),
        os.path.join(WORK_DIR, "mafft_install", "bin", "mafft"),
        shutil.which("mafft"),
    ]
    for c in cands:
        if c and os.path.isfile(c):
            return os.path.abspath(c)
    raise FileNotFoundError("Could not locate MAFFT binary. Set MAFFT_BIN.")


def sha256_file(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def open_text_maybe_gz(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt", encoding="utf-8")
    return open(path, "r", encoding="utf-8")


def read_fa(path: str) -> list:
    recs = []
    hdr, buf = None, []
    with open_text_maybe_gz(path) as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if hdr is not None:
                    recs.append((hdr, "".join(buf)))
                hdr = line[1:].strip()
                buf = []
            else:
                buf.append(line)
        if hdr is not None:
            recs.append((hdr, "".join(buf)))
    return recs


def read_fa_dict(path: str) -> dict:
    return {h.split()[0]: s.upper() for h, s in read_fa(path)}


def write_fa(path: str, recs: list, wrap: int = 80):
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    with open(path, "w", encoding="utf-8") as f:
        for hdr, seq in recs:
            f.write(f">{hdr}\n")
            if wrap and wrap > 0:
                for i in range(0, len(seq), wrap):
                    f.write(seq[i : i + wrap] + "\n")
            else:
                f.write(seq + "\n")


def load_evgc_metadata(evgc_root: str = None) -> dict:
    root = evgc_root or find_evgc_repo()
    p = os.path.join(root, "final", "canonical", "sequence_metadata.tsv.gz")
    out = {}
    with gzip.open(p, "rt", encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            out[r["version"]] = r
    return out


def infer_ev_species(row: dict) -> str:
    """Assign ICTV human Enterovirus species (EV-A, EV-B, EV-C, EV-D) from organism_name / virus_type."""
    vg = row.get("virus_group", "")
    vt = (row.get("virus_type") or "").upper()
    org = (row.get("organism_name") or "").lower()
    if vg == "poliovirus" or vt in ("PV1", "PV2", "PV3"):
        return "EV-C"
    if vt.startswith("EV-D") or "enterovirus d" in org:
        return "EV-D"
    if vt.startswith("EV-C") or vt in (
        "CVA1", "CVA11", "CVA13", "CVA17", "CVA19", "CVA20", "CVA21", "CVA22", "CVA24"
    ) or "enterovirus c" in org:
        return "EV-C"
    if vt.startswith("EV-A") or vt in (
        "CVA2", "CVA3", "CVA4", "CVA5", "CVA6", "CVA7", "CVA8", "CVA10", "CVA12", "CVA14", "CVA16"
    ) or "enterovirus a" in org:
        return "EV-A"
    if vt.startswith("EV-B") or vt.startswith("CVB") or vt.startswith("E") and vt[1:].isdigit() or vt == "CVA9" or "enterovirus b" in org or "echovirus" in org or "coxsackievirus b" in org:
        return "EV-B"
    return "Other"


def clustering_metrics(true_labels: list, pred_labels: list) -> dict:
    """Exact Purity, Adjusted Rand Index (ARI), Normalized Mutual Information (NMI), V-measure."""
    n = len(true_labels)
    if n == 0:
        return {"purity_pct": 0.0, "ari": 0.0, "nmi": 0.0, "v_measure": 0.0}
    cont = defaultdict(Counter)
    tc = Counter(true_labels)
    pc = Counter(pred_labels)
    for t, p in zip(true_labels, pred_labels):
        cont[p][t] += 1

    # Purity
    pur = sum(max(c.values()) for c in cont.values()) / n

    # ARI
    def comb2(k):
        return k * (k - 1) / 2.0

    sum_ij = sum(comb2(v) for c in cont.values() for v in c.values())
    sum_i = sum(comb2(v) for v in pc.values())
    sum_j = sum(comb2(v) for v in tc.values())
    tot = comb2(n)
    if tot == 0:
        ari = 1.0
    else:
        exp_i = sum_i * sum_j / tot
        max_i = 0.5 * (sum_i + sum_j)
        denom = max_i - exp_i
        ari = (sum_ij - exp_i) / denom if abs(denom) > 1e-12 else (1.0 if sum_ij == max_i else 0.0)

    # NMI & V-measure
    def ent(counts):
        h = 0.0
        for v in counts.values():
            if v > 0:
                p = v / n
                h -= p * math.log(p)
        return h

    ht = ent(tc)
    hp = ent(pc)
    mi = 0.0
    for p, row in cont.items():
        for t, v in row.items():
            if v > 0:
                mi += (v / n) * math.log((v * n) / (pc[p] * tc[t]))
    nmi = (2.0 * mi / (ht + hp)) if (ht + hp) > 1e-12 else 1.0
    hom = (mi / ht) if ht > 1e-12 else 1.0
    comp = (mi / hp) if hp > 1e-12 else 1.0
    vm = (2.0 * hom * comp / (hom + comp)) if (hom + comp) > 1e-12 else 0.0
    return {
        "purity_pct": round(100.0 * pur, 2),
        "ari": round(ari, 4),
        "nmi": round(nmi, 4),
        "v_measure": round(vm, 4),
    }


def parse_newick_splits_and_dists(nwk: str):
    """Parse a Newick string (with optional branch lengths) and return:
    - leaves: sorted list of leaf names
    - splits: set of canonical bipartitions (frozenset of smaller/lex-first side) for non-trivial edges
    - patristic: dict[(a, b)] -> patristic distance between leaves a < b
    """
    s = nwk.strip()
    if s.endswith(";"):
        s = s[:-1]

    idx = [0]
    nodes = []  # list of dict: children=[(child_id, bl)], name=str

    def skip_ws():
        while idx[0] < len(s) and s[idx[0]].isspace():
            idx[0] += 1

    def parse_node():
        skip_ws()
        nid = len(nodes)
        nodes.append({"name": "", "children": []})
        if idx[0] < len(s) and s[idx[0]] == "(":
            idx[0] += 1
            while True:
                cid, cbl = parse_node()
                nodes[nid]["children"].append((cid, cbl))
                skip_ws()
                if idx[0] < len(s) and s[idx[0]] == ",":
                    idx[0] += 1
                    continue
                if idx[0] < len(s) and s[idx[0]] == ")":
                    idx[0] += 1
                    break
                break
        # parse optional name
        skip_ws()
        start = idx[0]
        while idx[0] < len(s) and s[idx[0]] not in "(),:;":
            idx[0] += 1
        nodes[nid]["name"] = s[start:idx[0]].strip().strip("'\"")
        # parse optional branch length
        bl = 0.0
        skip_ws()
        if idx[0] < len(s) and s[idx[0]] == ":":
            idx[0] += 1
            bstart = idx[0]
            while idx[0] < len(s) and s[idx[0]] not in "(),;":
                idx[0] += 1
            try:
                bl = float(s[bstart:idx[0]].strip())
            except ValueError:
                bl = 0.0
        return nid, max(0.0, bl)

    root_id, _ = parse_node()

    # Collect leaves & subtree leaf sets + depths
    sub_leaves = {}
    def dfs_leaves(u):
        if not nodes[u]["children"]:
            sub_leaves[u] = frozenset([nodes[u]["name"]]) if nodes[u]["name"] else frozenset()
        else:
            acc = set()
            for c, _ in nodes[u]["children"]:
                acc |= dfs_leaves(c)
            sub_leaves[u] = frozenset(acc)
        return sub_leaves[u]

    all_leaves = sorted(dfs_leaves(root_id))
    all_set = frozenset(all_leaves)
    splits = set()
    for u, ls in sub_leaves.items():
        if 1 < len(ls) < len(all_set) - 1:
            comp = all_set - ls
            canon = ls if (len(ls) < len(comp) or (len(ls) == len(comp) and min(ls) < min(comp))) else comp
            splits.add(canon)

    # Patristic distances via DFS
    patristic = {}
    def dfs_dist(u):
        # returns dict leaf -> dist from u
        if not nodes[u]["children"]:
            nm = nodes[u]["name"]
            return {nm: 0.0} if nm else {}
        child_maps = []
        for c, bl in nodes[u]["children"]:
            cm = {lf: d + bl for lf, d in dfs_dist(c).items()}
            child_maps.append(cm)
        for i in range(len(child_maps)):
            for j in range(i + 1, len(child_maps)):
                for la, da in child_maps[i].items():
                    for lb, db in child_maps[j].items():
                        key = (la, lb) if la < lb else (lb, la)
                        patristic[key] = da + db
        merged = {}
        for cm in child_maps:
            merged.update(cm)
        return merged

    dfs_dist(root_id)
    return all_leaves, splits, patristic


def normalized_rf(splits_a: set, splits_b: set, n_taxa: int) -> float:
    """Normalized Robinson-Foulds distance in [0, 1] on shared leaf set."""
    if n_taxa < 4:
        return 0.0
    denom = len(splits_a) + len(splits_b)
    if denom == 0:
        return 0.0
    sym_diff = len(splits_a ^ splits_b)
    return sym_diff / denom


def restrict_splits(splits: set, shared: frozenset) -> set:
    out = set()
    for sp in splits:
        a = sp & shared
        b = shared - a
        if len(a) >= 2 and len(b) >= 2:
            canon = a if (len(a) < len(b) or (len(a) == len(b) and min(a) < min(b))) else b
            out.add(canon)
    return out


def eval_msa_against_ref(ref_msa: dict, pred_msa: dict) -> dict:
    """Pair Precision, Pair Recall, Pair F1, and Exact Column TC against a reference MSA."""
    common_ids = sorted(set(ref_msa) & set(pred_msa))
    if len(common_ids) < 2:
        return {"pair_precision": 0.0, "pair_recall": 0.0, "pair_f1": 0.0, "exact_col_tc": 0.0}

    def extract_map(aln):
        L = len(aln[common_ids[0]])
        p2c = {}
        cols = [{} for _ in range(L)]
        for sid in common_ids:
            seq = aln[sid].upper()
            pm = {}
            r = 0
            for ci, ch in enumerate(seq):
                if ch not in ("-", ".", "?", "*"):
                    pm[r] = ci
                    cols[ci][sid] = r
                    r += 1
            p2c[sid] = pm
        return p2c, cols

    ref_p, ref_c = extract_map(ref_msa)
    pred_p, pred_c = extract_map(pred_msa)
    for sid in common_ids:
        if len(ref_p[sid]) != len(pred_p[sid]):
            raise ValueError(f"Length mismatch for {sid}: ref={len(ref_p[sid])} pred={len(pred_p[sid])}")

    ref_pairs = 0
    pred_pairs = 0
    matched = 0
    for col in ref_c:
        if len(col) < 2:
            continue
        k = len(col)
        ref_pairs += k * (k - 1) // 2
        buckets = Counter(pred_p[sid][r] for sid, r in col.items())
        for c in buckets.values():
            if c >= 2:
                matched += c * (c - 1) // 2
    for col in pred_c:
        k = len(col)
        if k >= 2:
            pred_pairs += k * (k - 1) // 2

    prec = matched / max(1, pred_pairs)
    rec = matched / max(1, ref_pairs)
    f1 = (2.0 * prec * rec / (prec + rec)) if (prec + rec) > 0 else 0.0

    pred_sets = {frozenset(col.items()) for col in pred_c if len(col) >= 2}
    nt_ref = 0
    tc_hits = 0
    for col in ref_c:
        if len(col) >= 2:
            nt_ref += 1
            if frozenset(col.items()) in pred_sets:
                tc_hits += 1
    tc = tc_hits / max(1, nt_ref)
    return {
        "pair_precision": round(prec, 4),
        "pair_recall": round(rec, 4),
        "pair_f1": round(f1, 4),
        "exact_col_tc": round(tc, 4),
    }


def collect_provenance() -> dict:
    sq_bin = find_squint_bin()
    mf_bin = find_mafft_bin()
    ev_repo = find_evgc_repo()
    ev_rev = subprocess.check_output(["git", "-C", ev_repo, "rev-parse", "HEAD"], text=True).strip()
    sq_dir = os.path.dirname(os.path.dirname(os.path.dirname(sq_bin)))
    try:
        sq_rev = subprocess.check_output(["git", "-C", sq_dir, "rev-parse", "--short", "HEAD"], text=True).strip()
    except Exception:
        sq_rev = "unknown"
    mf_ver = subprocess.run([mf_bin, "--version"], capture_output=True, text=True)
    return {
        "seed": SEED,
        "platform": platform.platform(),
        "machine": platform.machine(),
        "cpu_count": os.cpu_count(),
        "evgc_release": "5.4.0",
        "evgc_commit": ev_rev,
        "squint_commit": sq_rev,
        "mafft_version": (mf_ver.stderr or mf_ver.stdout).strip().splitlines()[0],
    }
