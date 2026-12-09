# Yale Jawed Vertebrate Phylogeny — Unified Klein $V_4$, Longevity & 64×64 Codon-Torus Audit (v2.3.6)

> Target: Brownstein, Yang, Dornburg & Near (2026), *Mol. Biol. Evol.* 43(11): msag259 (`doi:10.60600/YU/YL2LSZ`)
> Imported Longevity, Endothermy (THM-L9a) & 64×64 Klein $V_4$ Torus Block: `https://github.com/Dr-Logvinovich/longevity-codon-torus`
> Imported Keto–Amino Diode & ClinVar 5,234-Disease Benchmark: `https://github.com/Dr-Logvinovich/keto-amino-codon-diode`
> UTC: `2026-12-09T12:31:50Z` · Zero-RNG: `true` · Free parameters: `0` · Script SHA-256: `89a2609d99a2a92a`

## 1. 9-Channel Genomic Distortion & 450-Myr Keto–Amino Diode
- **Wobble-Locked Exons:** `835/1105`, `541` unique species, `55,706,590` codons; **SW Axis = `97.35%`**, `Var(SW_p3)/Var(KM_p2) = 210.6×`.
- **ClinVar 5,234-Disease Bridge:** All locked $r = -0.8403$ ($p = 6.21e-04$) | Forward-only **$r = -0.8802$ ($p = 1.58e-04$)** | Within-exon paired `A>G > T>C`: `581/785` (Wilcoxon $p = 1.94e-35$) | **8/8 clades replicate**.

## 2. Direct Audit of Yale's IQ-TREE2 Trees (Double Dissociation & ILS Violations)
- **`concordance_factors_Feb2_2024` (`n=539`):** Raw `SD(SW_p3)` vs `sCF` $\rho = -0.4481$ ($p = 5.59e-28$); Partial OLS on `sCF`: $\beta_{SW3} = -0.169$ ($p = 2.12e-02$); Partial OLS on `|sDF1-sDF2|`: $\beta_{SW3} = +0.127$ ($p = 1.69e-01$) vs $\beta_{KM2} = +0.037$ ($p = 4.33e-01$); Anomaly-zone (`sCF < 38%`) symmetric-ILS violations: `146/177` (`82.5%`).
- **`concordance_factors_dec30_2024` (`n=539`):** Raw `SD(SW_p3)` vs `sCF` $\rho = -0.4850$ ($p = 3.76e-33$); Partial OLS on `sCF`: $\beta_{SW3} = -0.225$ ($p = 2.34e-03$); Partial OLS on `|sDF1-sDF2|`: $\beta_{SW3} = +0.203$ ($p = 2.92e-02$) vs $\beta_{KM2} = +0.019$ ($p = 6.93e-01$); Anomaly-zone (`sCF < 38%`) symmetric-ILS violations: `134/167` (`80.2%`).

## 3. Pre-Registered 53-Species Yale × Atlas-100 Longevity Bridge (Track Y9)
- **Mass-Controlled `log10(LQ)` vs `rel_d_RYKM12` (`n=49`, `df=46`):** $\rho = -0.4496$ ($p = 1.35e-03$) | Full-10 (`df=37`): $r = -0.4833$ ($p = 1.83e-03$), $\rho = -0.3774$ ($p = 1.78e-02$) | LOO (`df=36`): $p_r = 0.018$, $p_\rho = 0.056$
- **Mass-Controlled `log10(LQ)` vs `rel_d_AA` (`n=49`, `df=46`):** $\rho = -0.4208$ ($p = 2.90e-03$) | Full-10 (`df=37`): $r = -0.4537$ ($p = 3.72e-03$), $\rho = -0.3366$ ($p = 3.61e-02$) | LOO (`df=36`): $p_r = 0.039$, $p_\rho = 0.114$
- **Mass-Controlled `log10(LQ)` vs `d_AA` (`n=49`, `df=46`):** $\rho = -0.4484$ ($p = 1.39e-03$) | Full-10 (`df=37`): $r = -0.4237$ ($p = 7.18e-03$), $\rho = -0.3304$ ($p = 3.99e-02$) | LOO (`df=36`): $p_r = 0.072$, $p_\rho = 0.120$
- **Mass-Controlled `log10(LQ)` vs `d_RYKM12` (`n=49`, `df=46`):** $\rho = -0.4483$ ($p = 1.39e-03$) | Full-10 (`df=37`): $r = -0.4576$ ($p = 3.40e-03$), $\rho = -0.3635$ ($p = 2.29e-02$) | LOO (`df=36`): $p_r = 0.035$, $p_\rho = 0.068$
- **Mass-Controlled `log10(LQ)` vs `d_KM2` (`n=49`, `df=46`):** $\rho = -0.4255$ ($p = 2.57e-03$) | Full-10 (`df=37`): $r = -0.3886$ ($p = 1.45e-02$), $\rho = -0.2993$ ($p = 6.42e-02$)
- **Mass-Controlled `log10(LQ)` vs `d_SW3` (`n=49`, `df=46`):** $\rho = -0.3627$ ($p = 1.13e-02$) | Full-10 (`df=37`): $r = -0.2130$ ($p = 1.93e-01$), $\rho = -0.2383$ ($p = 1.44e-01$)
- **Mass-Controlled `log10(LQ)` vs `cpg_oe_coding` (`n=49`, `df=46`):** $\rho = -0.1175$ ($p = 4.26e-01$) | Full-10 (`df=37`): $r = +0.1800$ ($p = 2.73e-01$), $\rho = +0.2284$ ($p = 1.62e-01$)
- **Mass-Controlled `log10(LQ)` vs `tcw_oe_coding` (`n=49`, `df=46`):** $\rho = -0.3097$ ($p = 3.22e-02$) | Full-10 (`df=37`): $r = -0.3609$ ($p = 2.40e-02$), $\rho = -0.3400$ ($p = 3.42e-02$) | LOO (`df=36`): $p_r = 0.150$, $p_\rho = 0.101$

## 4. 541-Species Convergent Endothermy Audit (Track Y10)
- **`cpg_oe_coding` (129 Endotherms vs 65 Reptiles):** med `0.5274` vs `0.5237` ($r_{rb} = +0.090$, $p = 3.06e-01$)
- **`cpg_oe_c3g1_junc` (129 Endotherms vs 65 Reptiles):** med `0.4886` vs `0.4748` ($r_{rb} = +0.175$, $p = 4.65e-02$)
- **`tcw_oe_coding` (129 Endotherms vs 65 Reptiles):** med `1.2647` vs `1.2596` ($r_{rb} = +0.273$, $p = 1.91e-03$)
- **`dicodon_3600D_unb` (129 Endotherms vs 65 Reptiles):** med `0.2010` vs `0.1577` ($r_{rb} = +0.844$, $p = 9.52e-22$)

## 5. Track Y12 — Biophysical Spillover Shield Law & Endothermy Bifurcation
- **Pos-2 Orthogonal Shield Law (`n=541`):** `SW_p3 -> SW_p2` slope `+0.2598` ($R^2 = 79.1\%$) vs `KM_p2` slope `-0.0079` (**`32.8×` shielded**) and `RY_p2` slope `+0.0026` (**`99.5×` shielded**).
- **Clade-Demeaned Pos-2 Shield (`n=541`):** `dm(SW_p3) -> dm(SW_p2)` slope `+0.2348` ($R^2 = 67.6\%$) vs `dm(KM_p2)` `+0.0203` (`11.5×`) and `dm(RY_p2)` `+0.0050` (`47.3×`).
- **Symmetric-gBGC Counter-Check (Pos-3 vs Pos-2 Base Slopes on `SW_p3`):** Pos-3 breaks C/G parity (`C=+0.2695` vs `G=+0.2305`, driving `KM_p3` slope `-0.0851`), whereas Pos-2 locks C/G (`+0.0663` vs `+0.0636`) and A/T (`-0.0623` vs `-0.0676`) $10.7\times$ tighter.
- **Strict Shared-Exon Firewall (`563` exons shared by BOTH Aves & Mammalia):**
  - **`RY_p1`:** `339/562` exons `Aves > Mam` (`60.3%`, Wilcoxon $p = 4.13e-09$) | Shared-exon species `AUC = 1.0000` ($p = 1.48e-22$).
  - **`RY_p2`:** `320/561` exons `Aves > Mam` (`57.0%`, Wilcoxon $p = 6.04e-05$) | Shared-exon species `AUC = 1.0000` ($p = 1.48e-22$).
  - **`RY_p3`:** `308/563` exons `Aves > Mam` (`54.7%`, Wilcoxon $p = 1.01e-02$) | Shared-exon species `AUC = 0.9930` ($p = 5.68e-22$).
  - **`KM_p2`:** `252/562` exons `Aves > Mam` (`44.8%`, Wilcoxon $p = 2.65e-03$) | Shared-exon species `AUC = 0.0362` ($p = 1.26e-19$).
- **Data Hygiene (`n_nt >= 50,000`):** `1` exact duplicates, `15` low-coverage taxa flagged.

## 6. Track Y13 — Assembly-Completeness Cure & Theria Residual Crystal
- **Non-Identical Numeric-Suffix Duplicates Detected:** `2` pairs.
- **Congeneric Completeness Cure (`n=24` clean pairs):** Raw `d_AA` bias `23/24` ($p = 2.98e-06$) $\to$ MH-Cured `rel_d_AA` `13/24` ($p = 8.39e-01$).
- **Distinct-Species Congeneric Sensitivity (`n=22`):** Raw `d_AA` `21/22` ($p = 1.10e-05$) $\to$ Cured `12/22` ($p = 8.32e-01$).
- **Duplicate-Excluded Sensitivity (`n=539`):** `SW = 97.34%`, `Var(SW_p3)/Var(KM_p2) = 210.3×`, Pos-2 shield `33.4×` (`KM_p2`) / `109.4×` (`RY_p2`).
- **Two-Stage Mammalian Evolution:** Epoch 1 (Synapsid `RY` Island incl. Monotremes: `RY_p2_adj = -0.0083`, Theria `-0.0073` vs Reptilia `+0.0001`); Epoch 2 (Therian `KM_p2` shift: Monotremes ancestral `-0.0018` vs Reptilia `-0.0031`, Theria shifted `+0.0045`).
- **Track Y11B Theria Residual Crystal (`n=120` well-sampled pairs, GC3 linear $R^2 = 83.9\%$):** Within-Theria residuals `AUC = 0.9635` ($p = 1.38e-04$).
- **Track Y11B Full Mammalia Crystal (`GC3 + 1/N`, $R^2 = 86.7\%$):** All `10/10` Mammalia pairs (incl. Monotremes) lie above line (`AUC = 0.9555`, $p = 2.01e-06$, min `+0.0326`); Sauropsida negative control null (`AUC = 0.3129`, $p = 1.25e-01$).

## 7. Track Y14 — Zero-Numerology & Anti-Overclaim Firewall (Exact BH-FDR)
- **`[PASS]` `C1_9ch_distortion_and_pos2_shield`:** SW=97.35%, Var(SW3)/Var(KM2)=210.6x, Pos-2 shield=32.8x(KM2)/99.5x(RY2)
- **`[PASS]` `C2_450Myr_keto_amino_diode_clinvar`:** All r=-0.8403 (p=6.21e-04), Fwd r=-0.8802, Paired=581/785 (p=1.94e-35)
- **`[PASS_SCOPED_BETWEEN_CLADE_AND_TELEOST]` `C5_Y9_longevity_bridge_scoped`:** rel_d_RYKM12 Full10 BH-q(rho)=0.086, BH-q(r)=0.0150, LOO p=0.056; TCW_OE Full10 BH-q(rho)=0.086, Non-Teleost p=0.040; CAVEAT: Tetrapods-only clock is between-clade (p=0.011), null within-clade (p=0.819); dicodon_3600D_unb fails BH-FDR (q=0.096)
- **`[PARTIAL_AVES_PASS_MAMMALS_GC3_EXPLAINED]` `C6_Y10_endothermy_3600D_gc3_firewall`:** OLS ctrl(SW3+CpG+nt): Aves vs Rep beta=+0.667 (p=1.63e-10) | Mam vs Rep beta=+0.059 (p=4.27e-01, FALSIFIED as GC3-independent)
- **`[PASS_TWO_LAYER_GC3_PLUS_THERIA]` `C7_Y11_beyond_M2_two_layer_crystal`:** Layer-1 GC3 rho=-0.8023 (p=8.12e-32); Layer-2 Theria residual AUC=0.9635 (p=1.38e-04)
- **`[PASS_SYNAPSID_ISLAND_AVES_KM2_FALSIFIED]` `C8_Y12B_synapsid_island_vs_aves_km2_artifact`:** Exon-centered Mam vs Rep RY_p2_adj AUC=0.0000 (p=1.84e-23); Aves vs Rep KM_p2_adj AUC=0.5872 (p=9.34e-02, raw KM2 shift falsified as locus-sampling bias)
- **`[PASS_CONGENERIC_AND_TELEOST_CURED]` `C9_Y13_completeness_cure`:** Congeneric raw 23/24 (p=2.98e-06) -> MH-cured 13/24 (p=8.39e-01); Teleostei rho +0.635 -> -0.009; Aves residual microchromosome dropout & Lepidosauria snake-divergence missingness explicitly flagged
