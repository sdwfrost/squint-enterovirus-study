# Scale-Quotiented Alignment, Modular Recombination, and Regulatory Translocation Analysis Across Curated Human Enterovirus and Poliovirus Genomes

**Simon D. W. Frost *et al.*** — December 2026

> Companion study to [`squint-rdrp-study`](https://github.com/sdwfrost/squint-rdrp-study), evaluating [SQUINT](https://github.com/veg/squint) (Kosakovsky Pond *et al.* 2026; using fork optimization PR #8 commit `f5192ed` at [`sdwfrost/squint`](https://github.com/sdwfrost/squint)) across curated Release 5.4.0 of [`famulare/enterovirus-genbank-curated`](https://github.com/famulare/enterovirus-genbank-curated) (`84e7e9c3b6c13ae8b0576d32cb59d89d694ead87`; 24,305 curated records; 3,639 full genomes >= 7,000 nt).

---

## Abstract

Human enteroviruses (*Picornaviridae*; species *Enterovirus A–D*, including poliovirus serotypes PV1, PV2, and PV3) combine untranslated regulatory RNA structures (5' and 3' UTRs), a single ~6.6 kb polyprotein coding sequence, rapid intra-species modular recombination across genomic cassettes, frequent partial-genome deposits, and—in the novel oral poliovirus vaccines (nOPV1, nOPV2, nOPV3)—an engineered non-collinear translocation of the 61-nt *cis*-acting replication element (*cre*) from protein 2C into the 5' UTR (*cre5*). Across six reproducible investigations and four validated prototypes:

1. **Whole-Genome Hybrid ORF Discovery & Decoy Specificity (Investigation 1):** Without any gene annotation, `squint --mode hybrid` discovers ORF/UTR boundaries across 12 four-species full genomes with **99.73% coding precision**, **94.99% recall**, **97.86% specificity**, and **F1 = 0.973** (mean `coding_posterior`: 5' UTR `0.0554`, CDS `0.8242`, 3' UTR `0.0231`), achieves **Pair F1 = 0.9687** (beating MAFFT `--auto` at `0.9610` with `0.9956` precision), cuts non-mod-3 CDS gap runs from `73.70%` (`--mode dna strict`) to `52.94%`, and achieves **0/12 (0% FP)** decoy merges across `5UTR`, `VP1`, and `3D` versus MAFFT's **12/12 (100% FP)**.
2. **Engineered nOPV2 *cre5* Relocation, Silent Erasure Audit & Translocation Mapping (Investigation 2):** Auditing Release 5.4.0 reference-guided alignments reveals **100% silent erasure of *cre5*** in `EV_unified_aln.fasta.gz` (**36/36** erased, median 80 nt lost), `POLIO_unified_aln.fasta.gz` (**36/36** erased, median 66 nt lost), and `PV2_unified_aln.fasta.gz` (**34/34** erased, median 61 nt lost), whereas SQUINT's lossless `.hdb` retains **36/36 intact *cre5*** (73/73 byte-exact, **0 nt lost**) and isolates *cre5* as a single contiguous **63-column block** at Sabin 2 nt 119 (**62/63 `CladeLocalFine`**). In `2C` (`--mode codon`), SQUINT resolves the **8-nt / 0-AA 100% synonymous *cre2C* knockout**, detects double recombination removing both safeguards in **20/25 (80%)** emergent `cVDPV-n` outbreak isolates, captures a transitional double-*cre* intermediate (`PX000287.1`), distinguishes nOPV2-c1 (`MZ245455.1`) from codon-deoptimized nOPV2-c2 (`MN654096.1`), and flags an unannotated Uganda nOPV2-like isolate (`PV576895.1`, labeled `Sabin-like`). Unsupervised pairwise MDL scanning links excised *cre5* (from nOPV1/2/3) back to native Sabin 2 **2C (nt 4442–4504)** at **+40.21 nats** (**25.0×** above the max dinucleotide-shuffled null, `+1.61 nats`).
3. **All-13-Region Modular Recombination Mapping (Investigation 3):** On Panel 1 (4 human species EV-A–D, $N=64$), every region from `VP2` through `3UTR` recovers **ARI = 1.000 / 100.0% species accuracy**, reflecting the inter-species recombination barrier. Within Species C (Panel 2, $N=84$), poliovirus serotype clustering drops sharply at the exact `VP1/2A` junction from **ARI = 1.000 (Purity 100.0%, 0/70 Polio→NPEV NN)** across `VP2, VP3, VP1, P1` down to **0.223 (`2A`)**, **0.072 (`2C`)**, **0.041 (`3D`, 7/70 Polio→NPEV NN)**, and **−0.004 (`P3`)** (within-P1 Spearman $\rho = 0.8625$ vs P1–P2/P3 $\rho = 0.4601$, cross-module $\text{nRF} = 0.9383$). Nucleotide divergence cleanly separates clonal `Sabin-like` (`med d_3D = 0.0007`, 0% closer NPEV) and `iVDPV` (`0.0636`, 25.0%) from recombinant `cVDPV` (`0.1417`, 88.9%) and `cVDPV-n` (`0.1699`, 100.0%), and automatically detects chimeric `nOPV1`/`nOPV3` (`P1[Sabin1/3] / P2-P3[nOPV2]`).
4. **Blind Known-Ancestor Sabin ASR & Fixed-Tree Recombination Tests (Investigation 4):** Holding out the 1961 canonical Sabin parents (`AY184219.1`, `AY184220.1`, `AY184221.1`), blind `squint ancestors` on `cVDPV`-only clades recovers **99.23% (PV1)**, **99.56% (PV2)**, and **99.33% (PV3)** of held-out Sabin `VP1` nucleotides (beating extant leaf medians and maxima), while `3D` drops to **90.53% / 87.13% / 86.41%** (AA still 98.05–99.13%) due to synonymous-rich NPEV-C recombination. At **6/6 neurovirulence gatekeeper loci** (`PV1 nt480/VP1-106`, `PV2 nt481/VP1-143`, `PV3 nt472/VP1-6`), rapid parallel reversion in 63.6–90.9% of extant isolates causes neutral ASR to reconstruct the reverted allele (posterior 91.1–100.0%), providing a selection diagnostic. Cross-region fixed-tree testing (`--tree fixed.nwk`) shows a **61.7× jump** in topological $\Delta \ln L$ penalty on `5UTR↔VP1` from **+39.67 nats** (non-recombinant) to **+2,448.84 nats** (circulating recombinants) and **+10,837.37 nats** on `VP1↔3D` across all 84 EV-C genomes.
5. **Fragment Stress Tests, Spatial Subsetting, Frameshift Repair & Antigenic Horizon Bubbles (Investigation 5):** On Release 5.3.0 problem fragments + DI particles ($N=46$), SQUINT preserves **46/46 sequences byte-exact (0 nt lost)** vs 22 nt lost in MAFFT `--keeplength`, outperforms MAFFT on the 11 shifted VP1s (`81.59%` vs `80.02%`), and resolves DI deletion junctions `M30211`/`M30212` at **100.0% vs 65.0%**. Spatial `.hdb` subsetting extracts all 13 regions in **8.71–31.45 ms** (`13/13` lossless containment). Controlled frameshift spikes (`+1`, `−1`, paired `+1/−1`) are repaired from `37.87% / 52.67% / 96.35%` to **100.00% / 99.67% / 99.67%** AA identity (**0/9 control FP**, 3/3 lossless raw `orig_input_seq`). VP1 Horizon Bubbles are **14.00× enriched** on surface neutralizing antigenic loops (**106/147 = 72.1%** vs **24/154 = 15.6%** buried $\beta$-barrel core; exact Fisher $p = 3.25 \times 10^{-24}$), while `squint islands` recovers 100% of canonical 2C (Walker A/B/C) and 3D (`KDELR`, `YGDD`, `FLKR`) catalytic motifs.
6. **Four Validated Prototypes (Investigation 6):** Prototype A (`squint recomb`: **ROC-AUC = 0.9280**, sliding-window breakpoints at nt 4100 in `PQ059262.1` and nt 3401 in `PQ824229.1`), Prototype B (`squint classify`: **100.0%** 4-species and EV-C P1 LOO accuracy, **12/12** decoys declined), Prototype C (`squint qc-fragments`: **ROC-AUC = 1.000**, **11/11** 104-codon shifts caught, **0 nt deleted**), and Prototype D (`squint translocate`: **ROC-AUC = 1.000**, TP **3/3**, FP **0/62**, margin **+39.06 nats**).

---

## Figures

- **Figure E1** (`manuscript/figures/figE1_hybrid_orf_and_modes.png`): Unsupervised `--mode hybrid` ORF/UTR discovery, full-genome mode comparison, and 12-decoy specificity.
- **Figure E2** (`manuscript/figures/figE2_nopv2_cre_translocation.png`): nOPV2 `cre5` `CladeLocalFine` isolation, 100% silent erasure in reference-guided MSAs vs SQUINT `.hdb`, joint `cre5 × cre2C` states, and unsupervised `+40.21`-nat translocation scan to Sabin 2 `2C`.
- **Figure E3** (`manuscript/figures/figE3_13region_recombination.png`): All-13-region species barrier vs intra-EV-C VP1/2A serotype collapse, 13×13 modular patristic correlation heatmap, per-class `d_VP1` vs `d_3D` scatter, and genome stratigraphy.
- **Figure E4** (`manuscript/figures/figE4_vdpv_asr_and_fixed_tree.png`): Blind held-out Sabin ASR across PV1–PV3, convergent reversion at all 6 neurovirulence gatekeepers, and `--tree fixed.nwk` topological $\Delta \ln L$ recombination penalties.
- **Figure E5** (`manuscript/figures/figE5_fragments_frameshifts_bubbles.png`): Release 5.3.0 problem fragments and DI particles, 8.7–31.4 ms `.hdb` spatial subsetting, automated frameshift repair, and $14.0\times$ VP1 antigenic-loop Horizon Bubble enrichment.
- **Figure E6** (`manuscript/figures/figE6_prototypes_recomb_mosaic.png`): Validation of Prototypes A (`squint recomb`), B (`squint classify`), C (`squint qc-fragments`), and D (`squint translocate`).

---

## Key Summary Tables

### Table E1 — Whole-Genome Hybrid/DNA Modes ($N=12$) & 12-Decoy Specificity ($N=64+12$)

| Method | Time (s) | Cols | Pair Prec | Pair Rec | Pair F1 | Exact TC | Non-mod-3 CDS Gaps |
|---|---:|---:|---:|---:|---:|---:|---:|
| SQUINT `--mode hybrid` | 24.49 | 8,939 | 0.9956 | 0.9433 | **0.9687** | 0.8755 | 261 / 493 (52.94%) |
| SQUINT `--mode dna` (`strict`) | 5.03 | 9,923 | **0.9967** | 0.9063 | 0.9494 | 0.8184 | 611 / 829 (73.70%) |
| SQUINT `--mode dna` (`max-f1`) | 5.08 | 7,956 | 0.9786 | 0.9593 | **0.9689** | 0.8842 | 277 / 476 (58.19%) |
| MAFFT `--auto` | 4.26 | 7,639 | 0.9627 | 0.9593 | 0.9610 | 0.8965 | 60 / 232 (25.86%) |
| MAFFT L-INS-i | 8.24 | 7,563 | 0.9700 | 0.9703 | 0.9702 | 0.9061 | 24 / 209 (11.48%) |

Decoys: SQUINT **0/12 FP** across `5UTR` (`2.78 s`), `VP1` (`3.53 s`), and `3D` (`8.79 s`); MAFFT **12/12 FP** across all three regions.

### Table E2 — Silent `cre5` Erasure Audit & Non-Collinear Translocation Scan

| Source | Intact `cre5` Checked | `cre5` Erased | Median nt Lost | `MZ245455` Lost |
|---|---:|---:|---:|---:|
| `EV_unified_aln.fasta.gz` (Rel 5.4.0) | 36 | 36 (100%) | 80 | 80 |
| `POLIO_unified_aln.fasta.gz` (Rel 5.4.0) | 36 | 36 (100%) | 66 | 66 |
| `PV2_unified_aln.fasta.gz` (Rel 5.4.0) | 34 | 34 (100%) | 61 | 61 |
| **SQUINT `nopv2_5utr_cre5.hdb` (lossless)** | **36** | **0 (0%)** | **0** | **0** |

Translocation scan: excised `cre5` (nOPV1/2/3) → Sabin 2 **2C**: **+40.21 nats**, mapped to **nt 4442–4504** (true `cre2C`: 4444–4504); max non-2C region `+1.15 nats`; max of 20 dinucleotide-shuffled controls `+1.61 nats` (**25.0×** signal-to-null).

### Table E3 — All-13-Region Modular Recombination (Panel 1 EV-A–D vs Panel 2 EV-C/Polio)

| Region | Mode | P1 Species ARI | P1 GF (%) | P1 Bubbles | P2 Polio ARI | P2 Polio→NPEV NN |
|---|---|---:|---:|---:|---:|---:|
| `5UTR` | `dna` | 0.910 | 30.9 | 20 | 0.285 | 1 / 68 |
| `VP4` | `codon` | 0.617 | 93.0 | 3 | 0.547 | 0 / 70 |
| `VP2` | `codon` | **1.000** | 46.8 | 15 | **1.000** | 0 / 70 |
| `VP3` | `codon` | **1.000** | 53.9 | 8 | **1.000** | 0 / 70 |
| `VP1` | `codon` | **1.000** | 29.5 | 29 | **1.000** | 0 / 70 |
| `2A` | `codon` | **1.000** | 95.5 | 0 | **0.223** | 1 / 70 |
| `2B` | `codon` | **1.000** | 91.7 | 1 | 0.156 | 0 / 70 |
| `2C` | `codon` | **1.000** | 95.0 | 1 | 0.072 | 0 / 70 |
| `3A` | `codon` | **1.000** | 92.7 | 0 | −0.001 | 0 / 70 |
| `3B` | `codon` | **1.000** | 100.0 | 0 | −0.001 | 5 / 70 |
| `3C` | `codon` | **1.000** | 95.8 | 1 | 0.019 | 0 / 70 |
| `3D` | `codon` | **1.000** | 69.3 | 6 | 0.041 | 7 / 70 |
| `3UTR` | `dna` | **1.000** | 14.4 | 2 | −0.004 | 3 / 64 |
| `P1` / `P2` / `P3` | `codon` | 1.000 / 1.000 / 1.000 | 34.4 / 94.0 / 77.1 | 68 / 5 / 9 | **1.000** / 0.016 / −0.004 | 0 / 4 / 4 (of 70) |

### Table E4 — Prototypes Scorecard

| Prototype | Proposed CLI | Headline Validated Result |
|---|---|---|
| A: Recombination scanner | `squint recomb` | AUC **0.9280** ($\max d_{2C}, d_{3D}$); breakpoints nt 4100 (`PQ059262.1`), nt 3401 (`PQ824229.1`) |
| B: Mosaic genotyper | `squint classify` | **100.0%** 4-species (64/64) & EV-C P1 (84/84) LOO; **12/12** decoys declined |
| C: Fragment CI gate | `squint qc-fragments` | AUC **1.000**; **11/11** 104-codon shifts caught; 21/22 valid PASS; **0 nt deleted** |
| D: Translocation scanner | `squint translocate` | AUC **1.000**; TP **3/3**, FP **0/62** at 15-nat gate; margin **+39.06 nats** |

---

## Reproducibility

```bash
make all   # Runs scripts/00..09 end-to-end (seed 20261208)
```
