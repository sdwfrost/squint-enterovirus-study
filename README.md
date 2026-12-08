# `squint-enterovirus-study`

**Scale-Quotiented Alignment, Modular Recombination, and Regulatory Translocation Analysis Across Curated Human Enterovirus and Poliovirus Genomes**

*Simon D. W. Frost et al. — December 2026*

Companion nucleotide, codon, hybrid, and recombination study to [`squint-rdrp-study`](https://github.com/sdwfrost/squint-rdrp-study), evaluating [SQUINT (`veg/squint`)](https://github.com/veg/squint) (Kosakovsky Pond *et al.* 2026; benchmarked with fork improvements in [`sdwfrost/squint`](https://github.com/sdwfrost/squint) PR #8, commit `f5192ed`) against MAFFT v7.526 on pinned Release 5.4.0 of [`famulare/enterovirus-genbank-curated`](https://github.com/famulare/enterovirus-genbank-curated) (`84e7e9c3b6c13ae8b0576d32cb59d89d694ead87`; 24,305 records; 3,639 full genomes >= 7,000 nt).

## Headline Findings

| Investigation | Key Validated Result |
|---|---|
| **1. Hybrid Mode & Decoys** | Unsupervised `--mode hybrid` ORF discovery across 4-species full genomes: **99.73% precision, 94.99% recall, 97.86% specificity, F1 = 0.973**; Pair F1 = **0.9687** (vs MAFFT `--auto` `0.9610`); **0/12 FP** decoys across `5UTR`, `VP1`, `3D` (vs MAFFT **12/12 FP**). |
| **2. nOPV2 `cre5` Relocation** | Release 5.4.0 reference-guided MSAs **silently erase `cre5` in 100%** of intact genomes (`EV_unified` 36/36, `POLIO_unified` 36/36, `PV2_unified` 34/34); SQUINT `.hdb` preserves **36/36** (73/73 byte-exact), isolates `cre5` as a **63-col `CladeLocalFine` block (62/63)** at Sabin 2 nt 119, resolves the **8-nt / 0-AA synonymous `cre2C` knockout**, flags unannotated Uganda nOPV-L **`PV576895.1`**, tracks double loss in **20/25 `cVDPV-n`**, and maps excised `cre5` back to Sabin 2 **`2C` (nt 4442–4504) at +40.21 nats** (25.0× above max shuffled null, `+1.61 nats`). |
| **3. 13-Region Recombination** | Across EV-A–D ($N=64$), species **ARI = 1.000** from `VP2` through `3UTR`. Within Species C ($N=84$), poliovirus serotype ARI drops sharply at the **`VP1/2A` boundary** from **1.000** (`VP2, VP3, VP1, P1`) to **0.223 (`2A`)**, **0.072 (`2C`)**, and **0.041 (`3D`)**; separates `Sabin-like` (`med d_3D = 0.0007`) from `cVDPV` (`0.1417`) and `cVDPV-n` (`0.1699`). |
| **4. Blind Sabin ASR & Fixed-Tree** | Holding out the 1961 Sabin parents, blind `squint ancestors` on `cVDPV`-only cohorts recovers **99.23% (PV1)**, **99.56% (PV2)**, and **99.33% (PV3)** of `VP1` nt (vs `86.41–90.53%` in recombined `3D`), flags convergent reversion at **6/6 gatekeeper loci**, and shows a **61.7× jump** in `--tree fixed.nwk` $\Delta \ln L$ on `5UTR↔VP1` (`+39.67` → `+2,448.84 nats`; `+10,837.37 nats` on EV-C `VP1↔3D`). |
| **5. Fragments, Subsetting, Frameshifts & Bubbles** | Release 5.3.0 stress test ($N=46$): **46/46 byte-exact (0 nt lost)**, `81.59%` vs MAFFT `80.02%` on 11 shifted VP1s, **100.0% vs 65.0%** on DI deletion junctions `M30211`/`M30212`. `.hdb` 13-region spatial subsetting runs in **8.71–31.45 ms** (`13/13` lossless). Frameshift spikes repaired to **99.67–100.00% AA** (`0/9` FP, 100% lossless raw input). VP1 Horizon Bubbles are **14.00× enriched** on surface antigenic loops (`72.1%` vs `15.6%` core; Fisher $p = 3.25 \times 10^{-24}$); `squint islands` recovers 100% of 2C Walker A/B/C and 3D `KDELR`/`YGDD`/`FLKR` motifs. |
| **6. Four Validated Prototypes** | `squint recomb` (**AUC 0.9280**), `squint classify` (**100.0%** LOO, **12/12** decoys declined), `squint qc-fragments` (**AUC 1.000**, **11/11** 104-codon shifts caught, **0 nt deleted**), `squint translocate` (**AUC 1.000**, TP **3/3**, FP **0/62**, margin **+39.06 nats**). |

## Repository Layout

- `manuscript/` — LaTeX source (`supplementary_enterovirus_study.tex`), Markdown twin (`supplementary_enterovirus_study.md`), standalone HTML5, publication PDF, BibTeX (`references.bib`), and figures `figE1`–`figE6` (PDF, SVG, 300-DPI PNG).
- `scripts/` — End-to-end deterministic pipeline (`00_build_cohorts.py` through `09_verify_numbers.py`, seed `20261208`).
- `data/` — Provenance `manifest.json` and curated cohort panels + lossless 13-region FASTAs (`data/cohorts/`).
- `results/tables/` — Machine-readable JSON & CSV tables backing every claim and figure.
- `results/archives/` — Five showcase lossless SQUINT `.hdb` archives (`ev_4species_12genomes_hybrid.hdb`, `nopv2_5utr_cre5.hdb`, `evc_polio_vp1.hdb`, `evc_polio_3d.hdb`, `ev_fragment_stress.hdb`).
- `results/islands/` — Exported core alignable FASTA islands (`5UTR`, `VP1`, `2C`, `3D`).

## Reproducing Everything

```bash
# Optional overrides if binaries/repo live elsewhere:
# export SQUINT_BIN=/path/to/squint MAFFT_BIN=/path/to/mafft EVGC_REPO=/path/to/enterovirus-genbank-curated
make all
```

## Citation

- **SQUINT:** Kosakovsky Pond, S. L. *et al.* (2026). *SQUINT: Lossless compression resolves a multi-scale hierarchy of sequence homology.* https://github.com/veg/squint (fork optimization PR #8 commit `f5192ed`: https://github.com/sdwfrost/squint)
- **Curated Enterovirus dataset:** Famulare, M. (2026). *enterovirus-genbank-curated (Release 5.4.0).* https://github.com/famulare/enterovirus-genbank-curated
- **MAFFT:** Katoh, K., & Standley, D. M. (2013). *MAFFT multiple sequence alignment software version 7: improvements in performance and usability.* Molecular Biology and Evolution, 30(4), 772–780. https://doi.org/10.1093/molbev/mst010
