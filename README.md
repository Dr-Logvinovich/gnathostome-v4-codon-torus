<div align="center">

# Orthogonal Chemical-Character Decomposition of 450 Million Years of Jawed Vertebrate Evolution

### Genomic Distortion, the Pos-2 Hydropathy Shield, Assembly-Completeness Confounding, and $64\times 64$ Dicodon Syntax

[![CI Verification](https://github.com/Dr-Logvinovich/gnathostome-v4-codon-torus/actions/workflows/verify.yml/badge.svg)](https://github.com/Dr-Logvinovich/gnathostome-v4-codon-torus/actions/workflows/verify.yml)
[![Engine](https://img.shields.io/badge/Engine-v2.3.6-1F618D.svg)](#reproducing-the-audit)
[![Zero-RNG](https://img.shields.io/badge/Zero--RNG-AST%20Verified%20(0%20hits)-1E8449.svg)](#cryptographic-provenance--zero-rng-audit)
[![Free Parameters](https://img.shields.io/badge/Free%20Parameters-0-1E8449.svg)](#mathematical-core-theorem-y0--exact-operators)
[![Scale](https://img.shields.io/badge/Scale-541%20Species%20%7C%2055.7M%20Codon%20Slots-2E86C1.svg)](#at-a-glance-scale--headline-findings)
[![Yale Dataverse](https://img.shields.io/badge/Yale%20Dataverse-doi%3A10.60600%2FYU%2FYL2LSZ-7D3C98.svg)](https://doi.org/10.60600/YU/YL2LSZ)
[![Preprint](https://img.shields.io/badge/Preprint-v2.2%20(22%20pp.%20PDF)-C0392B.svg)](yale_gnathostome_v4_preprint_v2_2.pdf)
[![License: MIT](https://img.shields.io/badge/License-MIT-D68910.svg)](LICENSE)

**Victor Logvinovich** ([ORCID 0009-0007-2040-6955](https://orcid.org/0009-0007-2040-6955)) & **Jean-Claude Perez** ([ORCID 0000-0001-6446-2042](https://orcid.org/0000-0001-6446-2042))

*Target Benchmark:* Brownstein, Yang, Dornburg & Near (2026), *Genomic Distortion of Jawed Vertebrate Phylogeny*, *Mol. Biol. Evol.* **43**(11): msag259 (`doi:10.60600/YU/YL2LSZ`)

[Preprint PDF](yale_gnathostome_v4_preprint_v2_2.pdf) •
[Firewall Ledger](#master-anti-overclaim-firewall-ledger) •
[Falsified Artifacts](#what-the-anti-overclaim-firewall-explicitly-falsified) •
[Figures](#publication-figures-300-dpi) •
[Data Tables](#complete-quantitative-tables-from-preprint-v22) •
[Reproduce](#reproducing-the-audit) •
[Citation](#citation)

</div>

---

## At-a-Glance: Scale & Headline Findings

| Dimension | Exact Value |
| :--- | :--- |
| **Taxonomic & Genomic Scale** | **541 unique jawed vertebrates** (9 clades, 17 subclades) • **835 / 1,105** wobble-entropy frame-locked nuclear exons • **55,706,590 aligned codon slots** ($111.7\text{M}$ valid aligned nucleotides; $\approx 37.23\text{M}$ non-gap codon equivalents) • **32,836,812 adjacent in-frame dicodon pairs** |
| **Phylogenomic Trees Audited** | Both official Yale IQ-TREE2 concordance trees (`dec30_2024` & `Feb2_2024`), **539 internal nodes each** |
| **9-Channel Distortion & Pos-2 Shield** | **97.35%** of Klein $V_4$ variance is on the thermodynamic $SW$ ($\mathrm{G{+}C}$) axis ($\mathrm{Var}(SW_{p3})/\mathrm{Var}(KM_{p2}) = 210.6\times$); Pos-2 hydropathy axes are shielded **$32.8\times$ ($KM_{p2}$)** and **$99.5\times$ ($RY_{p2}$)** against $\mathrm{GC}_3$ spillover |
| **450-Myr ClinVar Diode Bridge** | Vertebrate purifying-selection survival $\omega$ across 12 substitutions vs. 5,234 human hereditary diseases: **$r = -0.8403$** (forward-only **$r = -0.8802$**); safe-harbor `A>G > T>C` in **581/785 exons** ($p = 1.94 \times 10^{-35}$) & **8/8 clades** |
| **Completeness Trap & MH Cure** | Raw matrix inflates more-complete sisters in **23/24 congeneric pairs** ($p = 2.98 \times 10^{-6}$; **21/22** distinct species, $p = 1.10 \times 10^{-5}$) & Teleostei ($\rho = +0.635$); exact Mantel–Haenszel `rel_d` neutralizes both (**13/24**, $p = 0.839$; Teleostei **$\rho = -0.009$**, $p = 0.880$) |
| **Two-Stage Mammalian Architecture** | All mammals (incl. Monotremes) occupy an isolated **Synapsid Island** ($RY_{p2}^{\mathrm{adj}}$ vs. Reptilia **$\mathrm{AUC} = 0.0000$**, $p = 1.84 \times 10^{-23}$) and form a complete **10/10 Beyond-M2 Mammalia Crystal** ($\mathrm{AUC} = 0.9555$, $p = 2.01 \times 10^{-6}$ after $\mathrm{GC}_3 + 1/N$ control) |
| **Computational Purity** | **Zero-RNG** (AST verified: 0 stochastic imports/calls) • **Zero free parameters** • **Zero SciPy dependency** • Full SHA-256 provenance |

---

## Significance & Scientific Context

Genome-scale phylogenomics of jawed vertebrates (Gnathostomata) faces pervasive nucleotide-composition heterogeneity, rate asymmetry, and non-random locus dropout. Standard four-letter nucleotide models ($\mathrm{A,C,G,T}$) conflate thermodynamic hydrogen-bond drift ($\mathrm{G{+}C}$, character $\chi_{SW}$) with the orthogonal purine/pyrimidine ($\chi_{RY}$) and keto/amino ($\chi_{KM}$) axes that govern amino-acid hydropathy and protein folding.

This repository deploys a fully deterministic, **zero-RNG, zero-free-parameter** audit engine (`yale_gnathostome_v4_audit_v2_3_6.py`, 14 integrated tracks **Y0–Y2, Y4–Y14**) across the complete Yale Dataverse supermatrix and official IQ-TREE2 concordance files from Brownstein et al. (2026). Rather than merely cataloguing correlations, Tracks **Y12–Y14** operate as an **adversarial anti-overclaim and zero-numerology firewall**—applying exact Benjamini–Hochberg FDR, leave-one-out (LOO) jackknifing, shared-exon intersections, exact partial-correlation degrees of freedom, and Mantel–Haenszel exon-difficulty standardization to separate robust macroevolutionary laws from sampling and compositional artifacts.

---

## Mathematical Core (Theorem Y0 & Exact Operators)

### 1. Klein Four-Group ($V_4 = \mathbb{Z}_2 \times \mathbb{Z}_2$) Orthogonal Basis
Every nucleotide $`b \in \{\mathrm{A,C,G,T}\}`$ maps orthogonally onto three binary physical-chemical characters:

$$
\chi_{SW}(b) = \begin{cases}+1 & b \in \{\mathrm{G,C}\}\\ -1 & b \in \{\mathrm{A,T}\}\end{cases}, \qquad
\chi_{RY}(b) = \begin{cases}+1 & b \in \{\mathrm{A,G}\}\\ -1 & b \in \{\mathrm{C,T}\}\end{cases}, \qquad
\chi_{KM}(b) = \chi_{SW}(b)\chi_{RY}(b) = \begin{cases}+1 & b \in \{\mathrm{G,T}\}\\ -1 & b \in \{\mathrm{A,C}\}\end{cases}
$$

Across codon positions $`p \in \{1,2,3\}`$, this defines a 9-channel chemical coordinate vector and the **Pos-2 Orthogonal Shield Ratio**:

$$
\mathcal{S}_{\alpha} = \frac{\bigl|\beta(SW_{p2} \mid SW_{p3})\bigr|}{\bigl|\beta(\alpha_{p2} \mid SW_{p3})\bigr|}, \qquad \alpha \in \{KM, RY\}
$$

### 2. Track Y0 Exact Algebraic Gate (Verified Before Reading Any Sequence)
1. **Substitution Orthogonality:** The $12 \times 3$ normalized substitution-step matrix $M_{12}$ satisfies $M_{12}^\top M_{12} = 8 I_3$.
2. **Walsh–Hadamard Hydropathy Dipole:** Codon position 2 carries **93.53%** (`0.935268`) of its Kyte–Doolittle hydropathy spectral power in the odd channels $(\chi_{RY}, \chi_{KM})$, explaining **$R^2 = 83.04$%** (`0.830411`) of $\Delta KD$ across all 176 sense-to-sense Pos-2 single-base substitutions with **zero fitted parameters**.
3. **Unique Safe Harbor:** Among all 12 directed substitutions, `A>G` $(\Delta SW=+1, \Delta RY=0, \Delta KM=+1)$ is the **unique safe harbor (1/12)** with zero stop-gains, zero hydrophobic-core breaks, zero proline gains, and zero $\mathrm{Gly\to Asp/Glu}$ replacements.
4. **Exact $64 \times 64$ Dicodon Boundary Projector:** On $\mathbb{R}^{64\times 64}$ ($\dim = 4{,}096$), $\Pi_{\mathrm{env}}$ splits orthogonally into $496 + 3{,}600 = 4{,}096$; restricted to the directional Chargaff PR2-compliant subspace $W_{-+}$ ($\dim = 1{,}024$), $`\mathrm{Tr}(\Pi_{\mathrm{env}}|_{W_{-+}}) = 130`$ and $`\mathrm{Tr}((I-\Pi_{\mathrm{env}})|_{W_{-+}}) = 894`$.

### 3. Exact Mantel–Haenszel Exon-Difficulty Standardization & Exon Centering
To eliminate non-random exon-dropout bias in draft vs. chromosome-level assemblies without fitting free parameters:

$$
\mathrm{rel\_d}_i = \frac{\sum_{e \in \mathcal{E}_i} D_{i,e}}{\sum_{e \in \mathcal{E}_i} L_{i,e}\,\mu_e}, \qquad
\mu_e = \frac{\sum_{j \in \mathcal{T}_e^{\mathrm{der}}} D_{j,e}}{\sum_{j \in \mathcal{T}_e^{\mathrm{der}}} L_{j,e}}, \qquad
c_i^{\mathrm{adj}} = \frac{\sum_{e \in \mathcal{E}_i} w_{i,e}\,(c_{i,e} - \bar{c}_e)}{\sum_{e \in \mathcal{E}_i} w_{i,e}}
$$

---

## Master Anti-Overclaim Firewall Ledger

All verdicts below are deterministically sealed by `yale_gnathostome_v4_audit_v2_3_6.py` (SHA-256 `89a2609d99a2a92a`) and archived in [`results_yale_gnathostomes_v236/yale_gnathostome_v4_v236_results.json`](results_yale_gnathostomes_v236/yale_gnathostome_v4_v236_results.json).

| Audit Claim | Sealed Verdict | Exact Quantitative Basis & Boundary Condition |
| :--- | :--- | :--- |
| **C1. 9-Ch. Distortion & Pos-2 Shield** | **PASS** | $SW$ carries **97.35%** of Klein $V_4$ variance ($\mathrm{Var}(SW_{p3})/\mathrm{Var}(KM_{p2}) = 210.6\times$; $n=539$ duplicate-excluded: 97.34%, $210.3\times$). Pos-2 spillover $SW_{p3} \to SW_{p2}$ ($R^2 = 79.1$%, slope $+0.2598$, clade-demeaned $R^2 = 67.6$%) is shielded **$32.8\times$** in $KM_{p2}$ (slope $-0.0079$, $10.7\times$ tighter than nearly neutral $KM_{p3}$ at $-0.0851$) and **$99.5\times$** in $RY_{p2}$ ($p = 0.228$). |
| **C2. 450-Myr Keto–Amino Diode** | **PASS** | Across 12 directed substitutions polarized against Chondrichthyes, vertebrate survival $\omega = R_{\mathrm{mis}}/R_{\mathrm{syn}}$ anti-correlates with pure missense pathogenicity across 5,234 human diseases in ClinVar: **$r = -0.8403$** ($p = 6.21 \times 10^{-4}$), forward-only **$r = -0.8802$** ($p = 1.58 \times 10^{-4}$); paired exon `A>G > T>C` **581/785** (Wilcoxon $p = 1.94 \times 10^{-35}$); **8/8** clades replicate. |
| **C3. IQ-TREE2 Double Dissociation (Y4)** | **PASS** | Across 539 internal nodes (`dec30_2024`), $\mathrm{SD}(SW_{p3})$ predicts $sCF$ collapse ($\rho = -0.4850$, $p = 3.76 \times 10^{-33}$) and is the **sole compositional axis breaking ILS symmetry** $\lvert sDF_1 - sDF_2 \rvert$ ($\beta = +0.203$, $p = 0.029$) vs. null $\mathrm{SD}(KM_{p2})$ ($\beta = +0.019$, $p = 0.693$). Anomaly-zone ($sCF < 38$%) ILS violations: **134/167 (80.2%)** (`dec30_2024`) and **146/177 (82.5%)** (`Feb2_2024`). |
| **C4. Quartet Unscrambling (Y5/Y8)** | **PASS** | At the Actinopterygii root, replacing fast teleosts with slow Holostei eliminates LBA and restores **8/8-channel** Actinopteri concordance ($RY{+}KM_{p12}$ $p = 1.86 \times 10^{-27}$; 20-AA $p = 1.04 \times 10^{-13}$). At the Sarcopterygii root, apparent (*Latimeria* + Dipnoi) support collapses to **52.2%** ($p = 1.00$) in slowest-AA quartile $Q_1$ and vanishes dropping top 50 $\text{pro-}T_1$ exons ($p = 0.369$). |
| **C5. Y9 Atlas-100 Longevity Bridge** | **PASS (SCOPED)** | Matched 53 species (49 derived). Under exact partial $\mathrm{df} = 37$ Full-10 control: MH `rel_d_RYKM12` Pearson **$r = -0.4833$** ($p = 1.83 \times 10^{-3}$, BH $q = 0.015$, LOO worst $p = 0.018$), Spearman $\rho = -0.3774$ ($p = 0.018$, BH $q = 0.086$, LOO $p = 0.056$); coding APOBEC3 `TCW O/E` $r = -0.3609$ (BH $q = 0.045$; Non-Teleost $\mathrm{df} = 32$, $\rho = -0.3547$, $p = 0.040$). *Scope:* clock signal is between-clade + teleost-driven (within-clade tetrapods null, $\mathrm{df} = 29$, $p = 0.819$); `3600D` fails ($p = 0.051$). |
| **C6. Y10 Endothermy `3600D`** | **PARTIAL** | Adversarial OLS controlling for $SW_{p3} + \mathrm{CpG} + \log_{10} n_{\mathrm{nt}}$: **Aves vs. Reptilia PASS** ($\beta = +0.667$, $p = 1.63 \times 10^{-10}$); **Mammalia vs. Reptilia FALSIFIED** ($\beta = +0.059$, $p = 0.427$, fully absorbed by mammalian $\mathrm{GC}_3$). |
| **C7. Y11 Beyond-M2 Mammalia Crystal** | **PASS (2-LAYER)** | Layer 1: $\lvert \Delta SW_{p3} \rvert$ explains **83.9%** of Beyond-M2 cosine across 120 well-sampled subclade pairs ($\rho = -0.8023$, $p = 8.12 \times 10^{-32}$). Layer 2: all **6/6** within-Theria pairs lie above the $\mathrm{GC}_3$ line ($\mathrm{AUC} = 0.9635$, $p = 1.38 \times 10^{-4}$); controlling for $\mathrm{GC}_3 + 1/N$ ($R^2 = 86.7$%) lifts all 4 Monotremes–Theria pairs sharply further above the baseline (from $+0.011\text{–}+0.033$ to $+0.034\text{–}+0.072$), revealing a complete **10/10 Mammalia Crystal** ($\mathrm{AUC} = 0.9555$, $p = 2.01 \times 10^{-6}$; Theria $\mathrm{AUC} = 0.9678$; Sauropsida null control $p = 0.125$). |
| **C8. Y12B Synapsid Island vs. Artifact** | **PASS / ARTIFACT** | Two-stage mammalian shift: all mammals (incl. Monotremes, $RY_{p2}^{\mathrm{adj}} = -0.0083$) occupy an isolated **Synapsid Island** ($RY_{p2}^{\mathrm{adj}}$ Mam vs. Rep **$\mathrm{AUC} = 0.0000$**, $p = 1.84 \times 10^{-23}$; vs. 472 non-mammals $\mathrm{AUC} = 0.0146$, $p = 7.81 \times 10^{-39}$), whereas upward $KM_{p2}^{\mathrm{adj}}$ is Theria-specific (Monotremes ancestral $-0.0018$). Raw avian $KM_{p2}$ divergence from reptiles is **FALSIFIED** as locus-sampling bias ($KM_{p2}^{\mathrm{adj}}$ $p = 0.093$; triadic 557-exon paired $p = 0.638$). |
| **C9. Y13 Completeness Cure** | **PASS** | Raw matrix inflates divergence in more-complete sisters across **23/24** clean congeneric pairs ($p = 2.98 \times 10^{-6}$; **21/22** distinct species, $p = 1.10 \times 10^{-5}$) and Teleostei ($\rho = +0.635$, $p = 1.11 \times 10^{-34}$). Exact Mantel–Haenszel `rel_d` neutralizes sister bias (**13/24**, $p = 0.839$; **12/22**, $p = 0.832$), collapses Teleostei bias to **$\rho = -0.009$** ($p = 0.880$), restores living fossils to 9/10 of the slowest clean vertebrates (*Latimeria* #1, *Neoceratodus* #2, 7 turtles), and diagnoses avian microchromosome dropout & squamate snake-divergence missingness. |

---

## What the Anti-Overclaim Firewall Explicitly Falsified

To prevent confirmation bias and post-hoc storytelling, our deterministic firewall explicitly tested and **rejected** five plausible but spurious signals:

1. **Raw Avian $KM_{p2}$ Shift vs. Reptiles → FALSIFIED (Locus-Sampling Artifact):** Raw clade comparison gives $p = 6.87 \times 10^{-9}$, but exon-mean centering ($KM_{p2}^{\mathrm{adj}}$ $\mathrm{AUC} = 0.5872$, $p = 0.0934$) and triadic 557-shared-exon pairing ($279/557 = 50.1$%, $p = 0.638$) collapse it completely to null.
2. **Mammalian $\mathrm{GC}_3$-Independent `dicodon_3600D` Elevation → FALSIFIED:** Raw Mammalia vs. Reptilia $\mathrm{AUC} = 0.9360$ ($p = 3.2 \times 10^{-18}$) collapses to zero ($\beta = +0.059$, $p = 0.427$) once $SW_{p3}$, CpG O/E, and $\log_{10} n_{\mathrm{nt}}$ are controlled—whereas **Aves survives strongly** ($\beta = +0.667$, $p = 1.63 \times 10^{-10}$).
3. **Raw Top-10 Slowest Vertebrates Infiltrated by Draft Birds → CURED:** Raw $d_{AA}$ placed **6 under-captured avian drafts** into the top-10 slowest jawed vertebrates, pushing *Neoceratodus forsteri* down to #5; Mantel–Haenszel `rel_d_AA` removes 5/6 birds and restores *Latimeria* (#1), *Neoceratodus* (#2), and 7 testudines.
4. **Raw Alignment-Free Dicodon Cosine as Pure Phylogeny → FALSIFIED (Layer-1 Firewall):** High-GC Monotremes cluster closer to convergent high-GC Holostei ($\cos = +0.8133$) than to sister Marsupials ($\cos = +0.6714$) until $\lvert \Delta SW_{p3} \rvert$ convergence ($R^2 = 83.9$%) and $1/N$ shrinkage are regressed out.
5. **Within-Clade Tetrapod Longevity Clock & `3600D` Longevity Link → SCOPED / NULL:** Under exact partial $\mathrm{df}$, `dicodon_3600D` fails significance ($p = 0.0511$, LOO $p = 0.263$), coding CpG O/E is null ($p = 0.426$), and the evolutionary-clock longevity correlation is driven by between-clade + teleost variation (within-clade tetrapods null, $\mathrm{df} = 29$, $p = 0.819$).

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

## Complete Quantitative Tables (From Preprint v2.2)

<details>
<summary><b>Table 1 — 9-Channel Inter-Species Klein V4 Variance Decomposition & Pos-2 Shield Law (n = 541)</b></summary>

| Channel | Mean | SD | Var Share (%) | Clade $\eta^2$ (%) | Slope on $SW_{p3}$ | Pearson $r$ | $R^2$ (%) | Spearman $\rho$ | BH-FDR $q$ |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **$SW_{p3}$ ($\mathrm{GC}_3$)** | $+0.2409$ | $0.1319$ | **79.37** | $58.0$ | $1.0000$ (ref) | $1.0000$ | $100.0$ | $1.0000$ | — |
| $SW_{p1}$ (Pos-1 H-bond) | $+0.1194$ | $0.0496$ | $11.20$ | $60.5$ | $+0.3606$ | $+0.9599$ | $92.1$ | $+0.9616$ | $9.6\times 10^{-304}$ |
| **$SW_{p2}$ (Pos-2, 100% NS)** | $-0.0684$ | $0.0386$ | $6.78$ | $59.8$ | $+0.2598$ | $+0.8891$ | **79.1** | $+0.8959$ | $1.2\times 10^{-191}$ |
| $KM_{p3}$ (Pos-3 Keto/Amino) | $+0.0002$ | $0.0136$ | $0.85$ | $43.0$ | $-0.0851$ | $-0.8237$ | $67.9$ | $-0.8295$ | $3.5\times 10^{-138}$ |
| $RY_{p1}$ (Pos-1 Purine) | $+0.0904$ | $0.0106$ | $0.52$ | $43.3$ | — | — | — | — | — |
| $KM_{p1}$ (Pos-1 Keto/Amino) | $-0.0377$ | $0.0091$ | $0.38$ | $61.2$ | — | — | — | — | — |
| **$KM_{p2}$ (Pos-2 Hydropathy)** | $-0.0610$ | $0.0091$ | **0.38** | $23.4$ | **$-0.0079$** | $-0.1150$ | **1.3** | $-0.1315$ | $2.4\times 10^{-3}$ |
| $RY_{p3}$ (Pos-3 Purine) | $-0.0282$ | $0.0085$ | $0.33$ | $44.3$ | — | — | — | — | — |
| **$RY_{p2}$ (Pos-2 Polarity)** | $-0.0055$ | $0.0066$ | **0.20** | $49.5$ | **$+0.0026$** | $+0.0519$ | **0.3** | $-0.0383$ | $0.374$ (n.s.) |

</details>

<details>
<summary><b>Table 2 — 450-Myr Vertebrate Survival (ω) vs. Human ClinVar Pathogenicity Across All 12 Substitutions</b></summary>

| Sub. | $(\Delta SW,\Delta RY,\Delta KM)$ | Vertebrate Mis. | Vertebrate Syn. | All-Pos $\omega$ | Pos-2 $\omega_{p2}$ | ClinVar Mis. (%) | Biochemical Role |
| :--- | :---: | ---: | ---: | ---: | ---: | ---: | :--- |
| **`A>G`** | $(+1, 0, +1)$ | $42{,}745$ | $47{,}532$ | **`0.3158`** | $0.2884$ | **`20.93`** | **Unique Safe Harbor** (0 stops/core breaks) |
| `C>T` | $(-1, 0, +1)$ | $27{,}561$ | $75{,}764$ | $0.3146$ | $0.3012$ | $25.41$ | Amino→Keto transition ($\Delta KM=+1$) |
| `G>A` | $(-1, 0, -1)$ | $38{,}290$ | $53{,}943$ | $0.3448$ | $0.3630$ | $25.83$ | CpG deamination (high-flux transition) |
| `C>G` | $(0, +1, +1)$ | $31{,}188$ | $22{,}818$ | $0.2811$ | $0.2430$ | $33.20$ | Strong-preserving transversion |
| `C>A` | $(-1, +1, 0)$ | $24{,}640$ | $26{,}280$ | $0.2759$ | $0.2408$ | $36.83$ | Amino-preserving transversion |
| `A>C` | $(+1, -1, 0)$ | $29{,}763$ | $27{,}968$ | $0.2464$ | $0.2014$ | $37.75$ | Amino-preserving transversion |
| `A>T` | $(0, -1, +1)$ | $23{,}426$ | $21{,}679$ | $0.2148$ | $0.1815$ | $40.11$ | Weak-preserving transversion |
| **`T>C`** | $(+1, 0, -1)$ | $26{,}911$ | $65{,}058$ | **`0.2470`** | $0.2287$ | **`47.52`** | **Chiral Destruction Diode** (14:0 core breaks) |
| `G>C` | $(0, -1, -1)$ | $33{,}361$ | $20{,}754$ | $0.2592$ | $0.2550$ | $48.23$ | Keto→Amino transversion ($\Delta KM=-1$) |
| `G>T` | $(-1, -1, 0)$ | $24{,}395$ | $18{,}074$ | $0.2486$ | $0.2213$ | $53.60$ | Oxidative 8-oxoG keto transversion |
| `T>A` | $(0, +1, -1)$ | $20{,}105$ | $21{,}695$ | $0.2242$ | $0.1765$ | $55.59$ | Keto→Amino transversion ($\Delta KM=-1$) |
| `T>G` | $(+1, +1, 0)$ | $22{,}781$ | $19{,}734$ | $0.2196$ | $0.1585$ | $57.12$ | Hydrophobic-core transversion |

</details>

<details>
<summary><b>Table 3 — Within-Crown Per-100-Myr Evolutionary Rates (Track Y7B, Testing Brownstein et al. Fig. 5)</b></summary>

| Calibrated Crown Clade | Age (Ma) | Raw DNA | $SW_{p3}$ ($\mathrm{GC}_3$) | $RY{+}KM_{p12}$ | $KM_{p2}$ | 20-AA Protein | Tel./Clade ($RY{+}KM_{p12}$) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| **Lepisosteidae (Gars)** | $104.5$ | $0.0056$ | $0.0079$ | **`0.0022`** | $0.0031$ | $0.0070$ | **$8.70\times$** |
| Holostei (All) | $272.1$ | $0.0060$ | $0.0076$ | $0.0025$ | $0.0031$ | $0.0070$ | $7.76\times$ |
| Testudines (Crown) | $168.4$ | $0.0145$ | $0.0194$ | $0.0060$ | $0.0078$ | $0.0184$ | $3.22\times$ |
| Acipenseriformes | $131.5$ | $0.0148$ | $0.0201$ | $0.0061$ | $0.0079$ | $0.0188$ | $3.16\times$ |
| Chondrichthyes | $383.3$ | $0.0208$ | $0.0257$ | $0.0091$ | $0.0110$ | $0.0251$ | $2.11\times$ |
| Aves (Crown) | $97.4$ | $0.0388$ | $0.0541$ | $0.0152$ | $0.0198$ | $0.0451$ | $1.27\times$ |
| Placentalia (Crown) | $111.7$ | $0.0435$ | $0.0594$ | $0.0172$ | $0.0221$ | $0.0508$ | $1.12\times$ |
| **Teleostei (Crown)** | $284.1$ | $0.0400$ | $0.0437$ | **`0.0192`** | $0.0218$ | $0.0488$ | $1.00\times$ (ref) |

</details>

<details>
<summary><b>Table 4 — Complete 17-Subclade Alignment-Free 64×64 Dicodon Klein V4 Torus Atlas (32.8M Pairs)</b></summary>

| Vertebrate Subclade | $n_{\mathrm{sp}}$ | Mean $SW_{p3}$ | Dicodon Pairs $N$ | PR2-ok (%) | 3600D (%) | Pal. (%) | Beyond-M1 | Beyond-M2 | $\Delta E$ (pp) |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Chondrichthyes | $12$ | $+0.064$ | $784{,}088$ | $82.95$ | $22.5$ | $1.39$ | $0.437$ | $0.978$ | $+54.11$ |
| Polypteridae | $3$ | $-0.009$ | $163{,}492$ | $82.33$ | $26.7$ | $1.44$ | $0.481$ | $1.033$ | $+55.27$ |
| Acipenseriformes | $3$ | $+0.266$ | $212{,}115$ | $82.17$ | $31.8$ | $3.26$ | $0.481$ | $1.111$ | $+63.03$ |
| Holostei | $8$ | $+0.369$ | $608{,}271$ | $77.90$ | $37.4$ | $4.21$ | $0.521$ | $1.509$ | $+98.81$ |
| Teleostei | $307$ | $+0.323$ | $19{,}106{,}071$ | $79.72$ | $31.8$ | $4.44$ | $0.476$ | $1.505$ | $+102.86$ |
| Sarcopterygii | $3$ | $-0.017$ | $193{,}822$ | $88.14$ | $15.5$ | $2.17$ | $0.403$ | $0.913$ | $+51.03$ |
| Amphibia | $7$ | $+0.045$ | $435{,}615$ | $87.37$ | $19.4$ | $1.57$ | $0.418$ | $0.904$ | $+48.60$ |
| Caudata ($<100\text{k}$) | $4$ | $+0.052$ | $53{,}098$ | $81.08$ | $28.4$ | $1.94$ | $0.591$ | $0.964$ | $+37.27$ |
| Lepidosauria | $39$ | $+0.105$ | $2{,}365{,}456$ | $82.34$ | $24.8$ | $2.27$ | $0.428$ | $0.893$ | $+46.53$ |
| Testudines | $22$ | $+0.099$ | $1{,}424{,}988$ | $80.12$ | $27.5$ | $2.61$ | $0.423$ | $0.889$ | $+46.62$ |
| Crocodylia | $4$ | $+0.099$ | $236{,}150$ | $80.01$ | $29.2$ | $2.23$ | $0.478$ | $0.924$ | $+44.61$ |
| Aves | $60$ | $+0.098$ | $3{,}261{,}104$ | $80.24$ | $30.1$ | $3.13$ | $0.448$ | $0.843$ | $+39.50$ |
| Monotremes | $2$ | $+0.372$ | $112{,}407$ | $78.12$ | $47.4$ | $2.34$ | $0.731$ | $1.725$ | $+99.40$ |
| Marsupials | $7$ | $+0.113$ | $405{,}875$ | $81.13$ | $26.7$ | $1.79$ | $0.441$ | $0.882$ | $+44.12$ |
| Afrotheria | $2$ | $+0.234$ | $117{,}895$ | $85.51$ | $28.6$ | $1.68$ | $0.498$ | $0.960$ | $+46.21$ |
| Xenarthra | $6$ | $+0.196$ | $327{,}653$ | $79.34$ | $31.6$ | $2.02$ | $0.468$ | $0.985$ | $+51.71$ |
| Placentals | $52$ | $+0.203$ | $3{,}028{,}712$ | $80.26$ | $31.3$ | $1.91$ | $0.450$ | $0.938$ | $+48.80$ |

</details>

---

## 14-Track Autonomous Audit Architecture (Y0–Y2, Y4–Y14)

| Track | Scope & Deterministic Function |
| :--- | :--- |
| **Y0** | Exact algebraic self-test ($M_{12}^\top M_{12}=8I_3$, Walsh–Hadamard `0.935268`, zero-fit $R^2=0.830411$, unique safe harbor `A>G`, $\Pi_{\mathrm{env}}$ `[130, 894]`, Lentz Student $t$ tail, BH-FDR) |
| **Y1** | Strict 6-frame wobble-entropy lock ($835/1{,}105$ exons, $55.7\text{M}$ aligned codon slots; $111.7\text{M}$ valid nucleotides), deduplication ($541$ unique species), 9-channel $V_4$ variance decomposition |
| **Y2** | Chondrichthyes-polarized 12-substitution $\omega$ survival, ClinVar 5,234-disease bridge, paired-exon & 8/8-clade `A>G > T>C` diode |
| **Y4** | Direct parsing & multivariate partial OLS audit of both official Yale IQ-TREE2 concordance trees (`dec30_2024`, `Feb2_2024`, $n=539$ internal nodes each) |
| **Y5, Y8** | Surgical 8-channel quartet unscrambling (Actinopterygii Holostei-only vs. teleost LBA; Sarcopterygii AA-rate quartiles $Q_1\text{–}Q_4$ & lungfish asymmetry; Amphibia; Placentalia) |
| **Y6** | Five 300-DPI publication 4-panel figures, machine-readable JSON results, and automated Markdown audit report generation |
| **Y7** | Stem divergence & exact within-crown Gini–Simpson per-100-Myr clock rates across 8 calibrated vertebrate crowns (testing Brownstein et al. Fig. 5) |
| **Y9** | Pre-registered Yale $\times$ Atlas-100 longevity bridge ($n=49$ derived), exact partial $\mathrm{df}$ ($\mathrm{df}=37, 32, 29$) Full-10 FWL residualization, LOO jackknife & Non-Teleost controls |
| **Y10** | 541-species coding CpG O/E, APOBEC3 `TCW` O/E, and adversarial OLS audit of avian vs. mammalian endothermy in `dicodon_3600D` |
| **Y11** | Exact $64\times 64$ adjacent dicodon Klein $V_4$ U-statistic algebra ($32.8\text{M}$ pairs, 17 subclades), PR2/M2 breakdown law, and two-layer $\mathrm{GC}_3 + 1/N$ Mammalia Crystal |
| **Y12A–C** | Pos-2 Orthogonal Shield Law (global + clade-demeaned), strict 563- & 557-exon shared intersections, Synapsid Island vs. Theria $KM_{p2}$ chronology, and duplicate/coverage hygiene audit |
| **Y13** | Congeneric sister-pair completeness trap ($n=24$ & $n=22$), exact Mantel–Haenszel `rel_d` & exon-centered $c^{\mathrm{adj}}$ cure, de-biased top-10 living fossils, avian microchromosome & snake residuals |
| **Y14** | Machine-verified BH-FDR multi-test correction across all families & automated 7-verdict Anti-Overclaim Firewall sealing into JSON & Markdown |

---

## Repository Structure

```text
gnathostome-v4-codon-torus/
├── .github/workflows/verify.yml                      # Automated CI check (Track Y0 self-test + SHA-256 + AST Zero-RNG)
├── yale_gnathostome_v4_audit_v2_3_6.py              # Autonomous zero-RNG, p=0 audit engine (14 tracks: Y0–Y2, Y4–Y14)
├── yale_gnathostome_v4_preprint_v2_2.tex            # Publication LaTeX manuscript (pdflatex-ready)
├── yale_gnathostome_v4_preprint_v2_2.pdf            # Compiled 22-page preprint PDF with all 5 300-DPI figures
├── data_yale_gnathostomes/                          # Cached Yale Dataverse FASTA exons & IQ-TREE2 .cf files
├── results_yale_gnathostomes_v236/
│   ├── yale_gnathostome_v4_v236_results.json        # Complete machine-readable results & SHA-256 provenance
│   ├── YALE_V4_AUDIT_V236_FULL_LOG.txt              # Full deterministic execution log
│   ├── YALE_V4_AUDIT_V236_REPORT.md                 # Auto-generated Markdown audit report
│   ├── fig1_yale_v236_distortion_diode.png          # Figure 1 (300 DPI)
│   ├── fig2_yale_v236_iqtree_partial_autopsy.png    # Figure 2 (300 DPI)
│   ├── fig3_yale_v236_longevity_endothermy_torus.png# Figure 3 (300 DPI)
│   ├── fig4_yale_v236_spillover_bifurcation.png     # Figure 4 (300 DPI)
│   └── fig5_yale_v236_completeness_cure_theria.png  # Figure 5 (300 DPI)
├── README.md
├── LICENSE                                          # MIT License
└── .gitignore
```

---

## Reproducing the Audit

**Requirements:** Python 3.9+ with `numpy` (and `matplotlib` for figure rendering; **zero SciPy dependency** — all Student $t$ tails, Lentz continued-fraction regularized incomplete beta functions, tie-corrected Mann–Whitney $U$, Wilcoxon signed-rank, FWL partial correlations, and BH-FDR $q$-values are exact deterministic implementations).

```bash
pip install numpy matplotlib
```

### 1. Instant Track Y0 Algebraic Self-Test (< 1 second, zero data required)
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
* **Zero-RNG Policy:** Strictly deterministic (`zero_rng: true`, `zero_nmf: true`, `free_parameters: 0`); static AST audit confirms **0** imports or calls to `random`, `secrets`, `np.random`, `default_rng`, or stochastic resampling.
* **Verify local script hash:**
  ```bash
  shasum -a 256 yale_gnathostome_v4_audit_v2_3_6.py
  ```

---

## Limitations & Falsifiability Boundaries

1. **Exon-Capture Scope:** Measurements derive from 835 conserved frame-locked nuclear exons ($55.7\text{M}$ aligned codon slots; $\approx 37.23\text{M}$ non-gap codon equivalents); whole-exome replication across chromosome-level assemblies (especially avian microchromosomes) remains an essential next step.
2. **Within-Clade Power in Track Y9:** Within-clade Atlas-100 sample sizes ($n = 5\text{–}14$) are small; the evolutionary-clock longevity link is driven by between-clade + teleost variation (within-clade tetrapods null, $\mathrm{df}=29$, $p = 0.819$).
3. **Clade-Dummy FWL vs. PGLS:** Tracks Y9 and Y10 control for phylogeny via clade-dummy FWL residualization and congeneric/within-clade replication rather than Brownian-motion PGLS covariance matrices.
4. **Upstream Duplicate Taxa:** Exact duplicate `Pristis_pectinata` is excluded from species-level analyses (entering pre-deduplication pooled `Chondrichthyes` counts in Table 4 / Preprint Table 9); non-identical numeric-suffix pairs (`Aulostomus_maculatus/2`, `Cyttopsis_rosea/2`) are archived and sensitivity-tested ($n=539$ global, $n=22$ congeneric pairs).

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
  howpublished = {\url{[https://github.com/Dr-Logvinovich/gnathostome-v4-codon-torus](https://github.com/Dr-Logvinovich/gnathostome-v4-codon-torus)}}
}
```

If you reuse the primary exon alignments or IQ-TREE2 concordance trees, please also cite Brownstein, Yang, Dornburg & Near (2026), *Mol. Biol. Evol.* **43**(11): msag259 (`doi:10.60600/YU/YL2LSZ`).

## License

Released under the [MIT License](LICENSE).
```` 
