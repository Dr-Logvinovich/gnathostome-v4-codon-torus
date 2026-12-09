# Orthogonal Chemical-Character Decomposition of 450 Million Years of Jawed Vertebrate Evolution

[![Engine](https://img.shields.io/badge/Engine-v2.3.6-1F618D.svg)](#reproducing-the-audit)
[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-Verified%20(AST%200%20hits)-1E8449.svg)](#cryptographic-provenance--zero-rng-audit)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-0-1E8449.svg)](#master-anti-overclaim-firewall-ledger)
[![Yale Dataverse](https://img.shields.io/badge/Yale%20Dataverse-doi%3A10.60600%2FYU%2FYL2LSZ-7D3C98.svg)](https://doi.org/10.60600/YU/YL2LSZ)
[![License: MIT](https://img.shields.io/badge/License-MIT-D68910.svg)](LICENSE)

**Authors:** Victor Logvinovich ([ORCID 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) & Jean-Claude Perez ([ORCID 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042))  
**Target Dataset:** Brownstein, Yang, Dornburg & Near (2026), *Genomic Distortion of Jawed Vertebrate Phylogeny*, *Mol. Biol. Evol.* **43**(11): msag259 ([Yale Dataverse `doi:10.60600/YU/YL2LSZ`](https://doi.org/10.60600/YU/YL2LSZ))  
**Preprint:** [`yale_gnathostome_v4_preprint_v2_2.tex.pdf`](yale_gnathostome_v4_preprint_v2_2.tex.pdf) (22 pages, LaTeX source [`yale_gnathostome_v4_preprint_v2_2.tex`](yale_gnathostome_v4_preprint_v2_2.tex))

---

## Overview

This repository contains the complete, autonomous, **zero-RNG, zero-free-parameter** verification engine (`v2.3.6`), cached Yale Dataverse exon alignments and official IQ-TREE2 concordance files, machine-readable JSON results, 300-DPI publication figures, and full LaTeX preprint for our orthogonal Klein four-group ($V_4 = \mathbb{Z}_2 \times \mathbb{Z}_2$) and $64 \times 64$ adjacent dicodon torus decomposition of **541 unique jawed vertebrate species** across **835 wobble-entropy frame-locked nuclear exons** (**55,706,590 codons**; **32,836,812 adjacent in-frame dicodon pairs**) and both official IQ-TREE2 concordance trees (**539 internal nodes each**).

Every empirical and methodological claim is audited through an explicit **Benjamini–Hochberg FDR (BH-FDR)**, **leave-one-out (LOO)**, **shared-exon**, and **anti-overclaim firewall** (Tracks **Y0–Y14**), explicitly sealing both passing discoveries and falsified artifacts.

---

## Master Anti-Overclaim Firewall Ledger

All verdicts below are deterministically reproduced from `yale_gnathostome_v4_audit_v2_3_6.py` (SHA-256 `89a2609d99a2a92a`) and archived in [`results_yale_gnathostomes_v236/yale_gnathostome_v4_v236_results.json`](results_yale_gnathostomes_v236/yale_gnathostome_v4_v236_results.json).

| Audit Claim | Sealed Verdict | Exact Quantitative Basis & Boundary Condition |
| :--- | :--- | :--- |
| **C1. 9-Ch. Distortion & Pos-2 Shield** | **PASS** | Thermodynamic $SW$ axis carries **97.35%** of Klein $V_4$ variance ($\mathrm{Var}(SW_{p3})/\mathrm{Var}(KM_{p2}) = 210.6\times$; $n=539$ duplicate-excluded: **97.34%**, $210.3\times$). Pos-2 spillover $SW_{p3} \to SW_{p2}$ ($R^2 = 79.1\%$, slope $+0.2598$, clade-demeaned $R^2 = 67.6\%$) is shielded **32.8×** in $KM_{p2}$ (slope $-0.0079$, $10.7\times$ tighter than nearly neutral $KM_{p3}$ at $-0.0851$) and **99.5×** in $RY_{p2}$ ($p = 0.228$). |
| **C2. 450-Myr Keto–Amino Diode** | **PASS** | Across all 12 directed substitutions polarized against Chondrichthyes, vertebrate purifying-selection survival $\omega = R_{\mathrm{mis}}/R_{\mathrm{syn}}$ anti-correlates with pure missense pathogenicity across 5,234 human hereditary diseases in NCBI ClinVar: **$r = -0.8403$** ($p = 6.21 \times 10^{-4}$), forward-only **$r = -0.8802$** ($p = 1.58 \times 10^{-4}$); paired exon `A>G > T>C` **581/785** (Wilcoxon $p = 1.94 \times 10^{-35}$); **8/8** vertebrate clades replicate. |
| **C3. IQ-TREE2 Double Dissociation (Y4)** | **PASS** | Across 539 internal nodes (`dec30_2024`), $\mathrm{SD}(SW_{p3})$ predicts $sCF$ collapse ($\rho = -0.4850$, $p = 3.76 \times 10^{-33}$) and is the sole compositional axis breaking ILS symmetry $|sDF_1 - sDF_2|$ ($\beta = +0.203$, $p = 0.029$) vs. null $\mathrm{SD}(KM_{p2})$ ($\beta = +0.019$, $p = 0.693$). Anomaly-zone ($sCF < 38\%$) symmetric-ILS violations: **134/167 (80.2%)** (`dec30_2024`) and **146/177 (82.5%)** (`Feb2_2024`). |
| **C4. Quartet Unscrambling (Y5/Y8)** | **PASS** | At the Actinopterygii root, removing fast teleosts in favor of slow Holostei eliminates LBA and restores **8/8-channel** Actinopteri concordance ($RY+KM_{p12}$ $p = 1.86 \times 10^{-27}$; 20-AA $p = 1.04 \times 10^{-13}$). At the Sarcopterygii root, apparent (*Latimeria* + Dipnoi) support collapses to **52.2%** ($p = 1.00$) in slowest-AA quartile $Q_1$ and vanishes upon dropping the top 50 pro-$T_1$ exons ($p = 0.369$). |
| **C5. Y9 Atlas-100 Longevity Bridge** | **PASS (SCOPED)** | Matched 53 species (49 derived). Under exact partial $\mathrm{df} = 37$ Full-10 control: Mantel–Haenszel `rel_d_RYKM12` Pearson **$r = -0.4833$** ($p = 1.83 \times 10^{-3}$, BH-$q = 0.015$, LOO worst $p = 0.018$), Spearman $\rho = -0.3774$ ($p = 0.018$, BH-$q = 0.086$, LOO $p = 0.056$); coding APOBEC3 `TCW O/E` $r = -0.3609$ (BH-$q = 0.045$; Non-Teleost $\mathrm{df} = 32$, $\rho = -0.3547$, $p = 0.040$). *Explicit scope:* clock signal is between-clade + teleost-driven (within-clade tetrapods null, $\mathrm{df} = 29$, $p = 0.819$); `3600D` fails ($p = 0.051$). |
| **C6. Y10 Endothermy `3600D`** | **PARTIAL** | Adversarial OLS controlling for $SW_{p3} + \mathrm{CpG} + \log_{10} n_{\mathrm{nt}}$: **Aves vs. Reptilia PASS** ($\beta = +0.667$, $p = 1.63 \times 10^{-10}$); **Mammalia vs. Reptilia FALSIFIED** ($\beta = +0.059$, $p = 0.427$, fully absorbed by mammalian $\mathrm{GC}_3$). |
| **C7. Y11 Beyond-M2 Mammalia Crystal** | **PASS (2-LAYER)** | Layer 1: $|\Delta SW_{p3}|$ explains **83.9%** of Beyond-M2 cosine across 120 well-sampled subclade pairs ($\rho = -0.8023$, $p = 8.12 \times 10^{-32}$). Layer 2: all 6/6 within-Theria pairs lie above the $\mathrm{GC}_3$ line ($\mathrm{AUC} = 0.9635$, $p = 1.38 \times 10^{-4}$); controlling for $\mathrm{GC}_3 + 1/N$ ($R^2 = 86.7\%$) lifts all 4 Monotremes–Theria pairs as well, yielding a complete **10/10 Mammalia Crystal** ($\mathrm{AUC} = 0.9555$, $p = 2.01 \times 10^{-6}$; Theria $\mathrm{AUC} = 0.9678$, $p = 1.19 \times 10^{-4}$; Sauropsida null control $p = 0.125$). |
| **C8. Y12B Synapsid Island vs. Artifact** | **PASS / ARTIFACT** | Two-stage mammalian shift: all mammals (incl. Monotremes, $RY_{p2}^{\mathrm{adj}} = -0.0083$) occupy an isolated **Synapsid Island** ($RY_{p2}^{\mathrm{adj}}$ Mam vs. Rep **$\mathrm{AUC} = 0.0000$**, $p = 1.84 \times 10^{-23}$; vs. 472 non-mammals $\mathrm{AUC} = 0.0146$, $p = 7.81 \times 10^{-39}$), whereas upward $KM_{p2}^{\mathrm{adj}}$ is Theria-specific (Monotremes ancestral $-0.0018$). Raw avian $KM_{p2}$ divergence from reptiles is **FALSIFIED** as locus-sampling bias ($KM_{p2}^{\mathrm{adj}}$ $p = 0.093$; triadic 557-exon paired $p = 0.638$). |
| **C9. Y13 Completeness Cure** | **PASS** | Raw matrix rates inflate divergence in more-complete sisters across **23/24** clean congeneric pairs ($p = 2.98 \times 10^{-6}$; **21/22** distinct species, $p = 1.10 \times 10^{-5}$) and Teleostei ($\rho = +0.635$, $p = 1.11 \times 10^{-34}$). Exact Mantel–Haenszel standardization (`rel_d`) neutralizes sister bias (**13/24**, $p = 0.839$; **12/22**, $p = 0.832$), collapses Teleostei bias to **$\rho = -0.009$** ($p = 0.880$), restores living fossils to 9/10 of the slowest clean vertebrates (*Latimeria* #1, *Neoceratodus* #2, 7 turtles), and diagnoses avian microchromosome dropout & squamate snake-divergence missingness. |

---

## Publication Figures (300 DPI)

### Figure 1 — 9-Channel Genomic Distortion & 450-Myr Keto–Amino Diode
![Figure 1: 9-Channel Distortion and 450-Myr Keto-Amino Diode](results_yale_gnathostomes_v236/fig1_yale_v236_distortion_diode.png)

### Figure 2 — Official IQ-TREE2 Partial Audit & Surgical Quartet Dissection
![Figure 2: IQ-TREE2 Partial Audit and Quartet Autopsy](results_yale_gnathostomes_v236/fig2_yale_v236_iqtree_partial_autopsy.png)

### Figure 3 — Atlas-100 Longevity Bridge, Within-Crown Clocks, 541-Species Motifs & Dicodon Crystal
![Figure 3: Longevity Bridge, Within-Crown Clocks, Endothermy and 64x64 Torus](results_yale_gnathostomes_v236/fig3_yale_v236_longevity_endothermy_torus.png)

### Figure 4 — Pos-2 Orthogonal Shield Law, $64 \times 64$ Torus Breakdown & Synapsid Island
![Figure 4: Pos-2 Shield Law, Torus Breakdown and Synapsid Island](results_yale_gnathostomes_v236/fig4_yale_v236_spillover_bifurcation.png)

### Figure 5 — Assembly-Completeness Cure, Two-Layer Mammalia Crystal & Track Y9 Firewall
![Figure 5: Completeness Cure, Mammalia Crystal and Longevity Firewall](results_yale_gnathostomes_v236/fig5_yale_v236_completeness_cure_theria.png)

---

## Repository Structure

```text
gnathostome-v4-codon-torus/
├── yale_gnathostome_v4_audit_v2_3_6.py          # Autonomous zero-RNG, p=0 audit engine (Tracks Y0–Y14)
├── yale_gnathostome_v4_preprint_v2_2.tex        # Publication LaTeX manuscript (pdflatex-ready)
├── yale_gnathostome_v4_preprint_v2_2.tex.pdf    # Compiled 22-page preprint PDF with all 5 300-DPI figures
├── data_yale_gnathostomes/                      # Cached Yale Dataverse FASTA exons & IQ-TREE2 .cf files
├── results_yale_gnathostomes_v236/
│   ├── yale_gnathostome_v4_v236_results.json    # Complete machine-readable results & SHA-256 provenance
│   ├── YALE_V4_AUDIT_V236_FULL_LOG.txt          # Full deterministic execution log
│   ├── YALE_V4_AUDIT_V236_REPORT.md             # Auto-generated Markdown audit report
│   ├── fig1_yale_v236_distortion_diode.png      # Figure 1 (300 DPI)
│   ├── fig2_yale_v236_iqtree_partial_autopsy.png# Figure 2 (300 DPI)
│   ├── fig3_yale_v236_longevity_endothermy_torus.png # Figure 3 (300 DPI)
│   ├── fig4_yale_v236_spillover_bifurcation.png # Figure 4 (300 DPI)
│   └── fig5_yale_v236_completeness_cure_theria.png   # Figure 5 (300 DPI)
├── README.md
├── LICENSE                                      # MIT License
└── .gitignore
```

---

## Reproducing the Audit

**Requirements:** Python 3.9+ with `numpy` (and `matplotlib` for figure rendering; zero SciPy dependency — all Student-$t$ tails, incomplete beta continued fractions, Mann–Whitney $U$, Wilcoxon signed-rank, FWL partial correlations, and BH-FDR $q$-values are exact deterministic implementations).

```bash
pip install numpy matplotlib
```

### 1. Instant Track Y0 Algebraic Self-Test (< 1 second, zero data required)
Verifies $M_{12}^\top M_{12} = 8I_3$, Walsh–Hadamard odd power (`93.53%`), zero-fit hydropathy $R^2$ (`83.04%`), unique safe harbor `A>G`, exact $\Pi_{\mathrm{env}}$ trace split (`130 + 894 = 1024`), Lentz Student-$t$ extreme tail (`8.1160e-32`), and exact BH-FDR:

```bash
python3 yale_gnathostome_v4_audit_v2_3_6.py --self-test
```

### 2. Full Offline Reproduction Using Cached Yale Dataverse Mirror (~100 seconds)
```bash
python3 yale_gnathostome_v4_audit_v2_3_6.py --local-dir ./data_yale_gnathostomes/yale_files
```

### 3. Direct Live Sync From Yale Dataverse (`doi:10.60600/YU/YL2LSZ`)
```bash
python3 yale_gnathostome_v4_audit_v2_3_6.py
```

### 4. Recompile Preprint PDF Directly From Repository Root
```bash
pdflatex -interaction=nonstopmode yale_gnathostome_v4_preprint_v2_2.tex
pdflatex -interaction=nonstopmode yale_gnathostome_v4_preprint_v2_2.tex
```

---

## Cryptographic Provenance & Zero-RNG Audit

* **Engine Script:** `yale_gnathostome_v4_audit_v2_3_6.py`
* **SHA-256:** `89a2609d99a2a92aa7ed17d87fcb934acb09a0de8ed01c0da705dcfc43988c57`
* **Zero-RNG Policy:** Strictly deterministic (`zero_rng: true`, `zero_nmf: true`, `free_parameters: 0`); AST audit confirms zero imports or calls to `random`, `secrets`, `np.random`, `default_rng`, or stochastic resampling.
* **Verify local script hash:**
  ```bash
  shasum -a 256 yale_gnathostome_v4_audit_v2_3_6.py
  ```

---

## Companion Repositories in This Research Program

* **Keto–Amino Codon-Torus Diode & ClinVar 5,234-Disease Benchmark (Tracks Y0, Y2):**  
  https://github.com/Dr-Logvinovich/keto-amino-codon-diode
* **Atlas-100 Longevity Table, Convergent Endothermy & $64 \times 64$ Klein $V_4$ Dicodon Torus Suite (Tracks Y0, Y9, Y10, Y11):**  
  https://github.com/Dr-Logvinovich/longevity-codon-torus

---

## Citation

```bibtex
@misc{LogvinovichPerez2026Gnathostome,
  author       = {Logvinovich, Victor and Perez, Jean-Claude},
  title        = {Orthogonal Chemical-Character Decomposition of 450 Million Years of Jawed Vertebrate Evolution: Genomic Distortion, the Pos-2 Hydropathy Shield, Assembly-Completeness Confounding, and 64x64 Dicodon Syntax},
  year         = {2026},
  month        = dec,
  note         = {Preprint v2.2; Audit Engine v2.3.6 (SHA-256: 89a2609d99a2a92a)},
  howpublished = {\url{https://github.com/Dr-Logvinovich/gnathostome-v4-codon-torus}}
}
```

If you reuse the primary exon alignments or IQ-TREE2 concordance trees, please also cite Brownstein, Yang, Dornburg & Near (2026), *Mol. Biol. Evol.* **43**(11): msag259 (`doi:10.60600/YU/YL2LSZ`).

## License

Released under the [MIT License](LICENSE).
