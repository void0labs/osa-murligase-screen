# Open-Science Computational Enzymology Benchmark: Dual-Pocket MurC/MurD Ligase Screen

> **⚠️ `v2.0` Erratum (`2026-12-25`):** Computational dual-pocket predictions for **Empagliflozin**, **Nebivolol**, **CID 6914568**, and **Omarigliptin** are **withdrawn** after follow-up `10.0 ns` explicit-water MD (`OpenMM 8.6.1`) and `pH 7.4` protonation checks; **Gosogliptin** is marked **marginal / unresolved** (minor neutral species only; `+1` form pending), and the other 10 `v1.0` picks have no MD evidence (static docking only). See **[`ERRATA.md`](ERRATA.md)** for full `v2.0` checkpoint logs, methodological limitations, and additive CSV columns. The `2026-12-21` `v1.0` report below is preserved intact for provenance.

**Date:** 2026-12-21 (`v1.0` baseline; superseded by [`ERRATA.md`](ERRATA.md) `v2.0`)  
**Status:** **Post-Remediation Controls (3/4 Redocking `< 1.5 Å`; `2F00`/`7SY9` Clean AUROC `0.98–0.99`) -> 51,742-Compound Screen & AutoDock Vina `exh=16` Validation Complete**  
**Repository Data Files:** `receptors/*.pdbqt` + `receptors/box_coordinates.json` (12 prepared receptors), `data/mur_final_candidates_public.csv`, `data/remediated_controls_report.json`, `data/final_24_audited.json`, `poses/*.pdbqt` (182 docked bacterial target poses)

> **Research-Only Disclaimer:** All predictions are computational docking hypotheses intended strictly for open-science biochemical assay prioritization (e.g., recombinant MurC/MurD ADP-Glo or Malachite Green enzymatic assays) and medicinal chemistry hit-to-lead design. None of the listed compounds has been experimentally validated as a MurC/MurD inhibitor or clinical antibacterial agent in this study.

---

## 1. Executive Summary

1. **Initial Control Failure & Structural Remediation:** Initial redocking on truncated *P. aeruginosa* MurC crystal structures (`6X9N`, `6X9F`, each missing 162 C-terminal Domain 3 residues per `REMARK 465`) failed the `< 1.5 Å` gate (`AZ5595` top-1 RMSD `3.071 Å`; `AZ8074` canonical `2H`-pyrazolopyrimidine tautomer `8.243 Å`). Completing Domain 3 via ATP-domain core superposition (`0.210 Å` / `0.197 Å` Cα RMSD) of AlphaFold full-length *P. aeruginosa* MurC (`AF-Q9HW02-F1`), optimizing active-site `CYS226`/`CYS219` thiol hydrogen orientation, retaining conserved crystallographic hinge waters (`HOH A 649/659`), applying `1H`-pyrazolopyrimidine tautomerization, and adding full-length holo/apo MurC crystals (`1P3D`, `2F00`) **passed 3 of 4 redocking controls (`< 1.5 Å`)**:
   - **Redocking (`AutoDock Vina exh=16`, 3 seeds, `< 1.5 Å` gate — 3 of 4 PASS):**
     - Full-length holo *H. influenzae* MurC (`1P3D`, native `ANP`): **`0.993 Å`** top-1 RMSD (`-11.517 ± 0.010 kcal/mol`, median atom dev `0.36 Å`) — **PASS**
     - Full-length holo *A. baumannii* MurD (`7TI7`, native `ADP`): **`1.253 Å`** top-1 RMSD (`-9.841 ± 0.018 kcal/mol`, median atom dev `0.88 Å`) — **PASS**
     - Remediated full-length *P. aeruginosa* MurC (`6X9N_MurC_Pa_Full`, native `AZ5595`): **`1.464 Å`** top-1 RMSD (`-8.685 ± 0.012 kcal/mol`, median atom dev `0.50 Å`) — **PASS**
     - Remediated full-length *P. aeruginosa* MurC (`6X9F_MurC_Pa_Full`, `AZ8074` `1H`-tautomer): improved from `8.243 Å` to **`1.983 Å`** (`1.559 Å` on ring conformer #3, `-8.703 ± 0.093 kcal/mol`, median atom dev `0.70 Å`) — **still above `< 1.5 Å` gate (`pass: false`)**
   - **1,002-Compound Enrichment Control (`2` MurC actives `AZ5595`/`AZ8074_1H` vs. `1,000` random public compounds; `EF1% = 0.0×` across pockets):**
     - Strong: *E. coli* MurC (`2F00`, Clean AUROC **`0.9783`**, `EF5% = 20.7×`, All-1,002 `0.9850`); *P. aeruginosa* MurD (`7SY9`, Clean AUROC **`0.9891`**, `EF5% = 20.7×`, All-1,002 `0.9730`); `6X9F_MurC_Pa_Full` (All-1,002 `0.9100`, Clean `0.8913`).
     - Below `0.90` clean gate (disclosed in Section 2.3): `1P3D` (`0.7880`), `6X9N_Full` (`0.7364`, `EF5% = 0.0×`), `4UAG` (`0.6766`), and `7TI7` holo MurD (`0.5707` on the 2 MurC actives); human `1HCK` CDK2 reached `0.8995`, reflecting shared ATP-pocket character.
2. **51,742-Compound Screen & AutoDock Vina `exh=16` Harvest:** Screening 51,742 public compounds across the 12-pocket panel (fast rigid-conformer pre-filter followed by independent flexible CPU AutoDock Vina `exh=16`: 480 Stage-A single-seed + 936 Stage-B 3-seed dockings across all 12 pockets), applying strict RDKit med-chem filtering (`PAINS=0`, `Brenk=0`, `NIH=0`, non-steroidal, unique InChIKey-14, Tanimoto `< 0.65`), and auditing via PubChem Chemical Vendors + EuropePMC yielded **15 commercially purchasable (`VEND:YES`), `0`-bacterial-paper-novel dual-pocket MurC/MurD candidates** (`14` non-ketal + `1` spiroketal, `Tofogliflozin`).
   - **Cleanest Non-Kinase Repurposing & Natural-Product Leads (10 hits):** Led by **Empagliflozin** (US FDA-approved SGLT2 drug, `MurC -10.72`, `MurD -10.47`, `+1.40 kcal/mol` best-orthologue margin), **Sumatriptan** (US FDA off-patent generic, 5-HT1B/1D, `+1.55 kcal/mol` margin, `LE = 0.46`; check pH 7.4), **Gosogliptin** (Russia-approved DPP-4, low `cLogP = 0.20`, high `Fsp3 = 0.71`, non-primary amine, `+0.83 kcal/mol` margin) & **Omarigliptin** (Japan-approved DPP-4, primary amine eNTRy feature, `+0.07` within Vina noise), **Cabotegravir** (US FDA-approved HIV-1 integrase Mg2+-chelator, `+0.10` within Vina noise), **Picotamide** (Italy/EU-approved TXA2 modulator), **Nebivolol** (US FDA-approved ADRB1 blocker, docked as undefined stereoisomer), and **Scorzocreticin** (natural isocoumarin, `LE = 0.46`).
   - **Known Kinase / PARP / ATP-Pocket Chemical Starting Scaffolds (5 hits, disclosed honestly as hit-to-lead starting points rather than standalone repurposing drugs):** **CID 6914568** (7-azaindole hinge probe, `MurC -12.35`, `MurD -11.28`, `+2.22 kcal/mol` selective vs human kinases), **Filgotinib** (EU/UK/Japan-approved JAK1 inhibitor, NOT US FDA, `MurC -11.53`, `MurD -10.19`), **Niraparib** (US FDA-approved PARP1/2 oncology drug, `LE = 0.42`), **AT-7867** (AKT/p70S6K probe, `LE = 0.42`), and **CID 135566415** (resorcinol-benzisoxazole HSP90/ATP-pocket probe).

---

## 2. Validated 12-Pocket Benchmark Panel & Control Gate Metrics

### 2.1 Receptor Preparation (Standard PDB / AlphaFold / Meeko)

All receptors were prepared with Meeko (`mk_prepare_receptor.py --default_altloc A -a`). For `1P3D` and `2F00`, selenomethionine (`MSE`) residues were converted to standard `MET`. For `6X9N` and `6X9F`, full-length Domain 3 (`res 319–480`) from AlphaFold *P. aeruginosa* MurC (`AF-Q9HW02-F1`) was grafted via iterative outlier-trimmed Kabsch superposition on the conserved Domain 2 ATP-binding core (`0.210 Å` and `0.197 Å` Cα RMSD), `CYS226`/`CYS219` thiol H was set to staggered trans rotamer away from the hinge donor, and conserved crystallographic water(s) (`HOH A 649/659`) were retained. All docking runs used RDKit (`ETKDGv3`, 20 conformers, `MMFF94` lowest-energy conformer) + Meeko (`MoleculePreparation`, `PDBQTWriterLegacy`) + AutoDock Vina (`sf_name="vina"`, `exhaustiveness=16`, `18 × 18 × 18 Å` cubic box, 3 seeds: `42, 137, 2026`).

### 2.2 Redocking Validation (`AutoDock Vina exh=16`, 3 Seeds, Pure 2D SMILES)

| Receptor | Cognate Ligand | Vina `exh=16` Mean ± SD (kcal/mol) | Top-1 Heavy-Atom RMSD | Median Atom Dev | Gate (`< 1.5 Å`) |
|---|---|---:|---:|---:|---|
| `1P3D_MurC_Hi` (Full-length holo + `UMA` + `2×Mn2+`) | `ANP` | `-11.517 ± 0.010` | **`0.993 Å`** | `0.36 Å` | **PASS** |
| `7TI7_MurD_Ab` (Full-length holo + `KCX198` + `Mg2+`) | `ADP` | `-9.841 ± 0.018` | **`1.253 Å`** | `0.88 Å` | **PASS** |
| `6X9N_MurC_Pa_Full` (`6X9N` + `AF-Q9HW02` Dom3 + `CYS226-H` + `HOH 649/659`) | `AZ5595` (`UYD`) | `-8.685 ± 0.012` | **`1.464 Å`** | `0.50 Å` | **PASS** |
| `6X9F_MurC_Pa_Full` (`6X9F` + `AF-Q9HW02` Dom3 + `CYS219-H` + `HOH 649`) | `AZ8074` (`1H`-tautomer) | `-8.703 ± 0.093` | `1.983 Å` (`1.559 Å` conf#3) | `0.70 Å` | Diagnostic (improved from `8.243 Å`) |

### 2.3 1,002-Compound Enrichment Control (`AZ5595` + `AZ8074` vs 1,000 Random Public Compounds)

| Pocket ID | Family | All-1,002 AUROC | All-1,002 EF5% | Ranks (`AZ5595`, `AZ8074`) | Clean `MW 250–500` AUROC (`n=186`) | Clean EF5% | Clean Ranks |
|---|---|---:|---:|---|---:|---:|---|
| `6X9N_MurC_Pa_Full` | MurC | `0.7785` | `0.0×` | `#135, #311` | `0.7364` | `0.0×` | `#30, #70` |
| `6X9F_MurC_Pa_Full` | MurC | `0.9100` | `10.0×` | `#13, #170` | `0.8913` | `10.3×` | `#7, #36` |
| `1P3D_MurC_Hi` | MurC | `0.8725` | `0.0×` | `#161, #97` | `0.7880` | `0.0×` | `#49, #32` |
| **`2F00_MurC_Ec`** | MurC | `0.9850` | `20.0×` | `#19, #14` | **`0.9783`** | `20.7×` | `#7, #4` |
| `7TI7_MurD_Ab` | MurD | `0.6895` | `0.0×` | `#402, #222` | `0.5707` | `0.0×` | `#102, #59` |
| **`7SY9_MurD_Pa`** | MurD | `0.9730` | `20.0×` | `#42, #15` | **`0.9891`** | `20.7×` | `#6, #1` |
| `4UAG_MurD_Ec` | MurD | `0.6770` | `0.0×` | `#112, #537` | `0.6766` | `0.0×` | `#32, #90` |
| `1HCK_CDK2_Hu` | Human | `0.9235` | `0.0×` | `#86, #70` | `0.8995` | `0.0×` | `#21, #19` |
| `2SRC_SRC_Hu` | Human | `0.7655` | `0.0×` | `#65, #407` | `0.7255` | `0.0×` | `#14, #90` |
| `6LUD_EGFR_Hu` | Human | `0.7765` | `0.0×` | `#186, #264` | `0.7500` | `0.0×` | `#37, #58` |
| `3NXU_CYP3A4` | Human | `0.8560` | `10.0×` | `#20, #271` | `0.8098` | `10.3×` | `#8, #65` |
| `3LN1_COX2_Hu` | Human | `0.8995` | `10.0×` | `#35, #169` | `0.8370` | `0.0×` | `#13, #50` |

---

## 3. Screening Funnel (51,742 Public Compounds -> Clean Selective Dual-Pocket Hits)

| Funnel Stage | Filter / Validation Criterion | Count |
|---|---|---:|
| 1. Public Compound Library | e-Drug3D, ChEMBL Phase 4, COCONUT, Public Small-Molecule / NP Catalog | `51,742` |
| 2. Med-Chem Hygiene Filter | `PAINS = 0`, `Brenk = 0`, non-reactive (RDKit `FilterCatalog`) | `14,479` |
| 3. Diverse Selective Shortlist | Dual MurC+MurD selective, `MW 240–540`, `QED ≥ 0.45`, `Rot ≤ 8`, non-steroidal, unique InChIKey-14, Morgan Tanimoto `< 0.65` | `80` |
| 4. Stage-A Vina `exh=16` Triage | Exact Vina `exh=16` across 6 core pockets (`6X9N_Full`, `1P3D`, `7TI7`, `7SY9`, `1HCK`, `3NXU`) | `80 → 24` |
| 5. Stage-B 12-Pocket 3-Seed Vina | Exact 3-seed (`42, 137, 2026`) Vina `exh=16` across all 4 MurC + 3 MurD + 5 Human pockets (`936` dockings) | `24` (+ 2 refs) |
| 6. Selective + Purchasable Clean Hits | `VEND:YES` (PubChem Chemical Vendors), `ΔSel_max > 0` vs worst of 5 human pockets, `PAINS=0, Brenk=0, NIH=0`, `0` bacterial MurC/MurD papers | **`15`** (`10` non-kinase + `5` kinase/PARP scaffolds; `14` non-ketal + `1` spiroketal) |

---

## 4. Clean Purchasable (`VEND:YES`) Selective Dual-Pocket MurC/MurD Candidates

All energies are **AutoDock Vina `exh=16` 3-seed means (kcal/mol)** (more negative = stronger binding).  
- **`ΔSel_max`** = `Worst_Human − 0.5 × (Best_MurC + Best_MurD)` — an uncalibrated **best-orthologue docking-score margin** (`Best_MurD` is consistently driven by holo `7TI7`; orthologue-mean margins are smaller, and margins `< 0.5 kcal/mol` such as Cabotegravir `+0.10` and Omarigliptin `+0.07` lie within Vina scoring noise).  
- **`ΔSel_kin`** = `Best_Human_Kinase (CDK2/SRC/EGFR) − 0.5 × (Best_MurC + Best_MurD)`.  
- **Ligand preparation note:** All ligands were docked in neutral (uncharged) forms via RDKit/Meeko (basic amines should be re-checked at physiological pH 7.4), and `Nebivolol` was docked with undefined stereocentres (`UHFFFAOYSA`). Every candidate below has `PAINS = 0`, `Brenk = 0`, `NIH = 0`, `VEND:YES`, and `0` bacterial MurC/MurD papers on EuropePMC.

### 4.1 Track A — Cleanest Non-Kinase Repurposing & Natural-Product Leads (vs Reference Controls)

| # | Compound (PubChem CID) | Regulatory Status | Known Human / Primary Target | Best MurC | Best MurD | Worst Human | `ΔSel_max` | `ΔSel_kin` | `LE` | MW / cLogP / Fsp3 / QED |
|---:|---|---|---|---:|---:|---|---:|---:|---:|---|
| REF | **AZ5595 (Ref MurC)** | `REFERENCE_CTRL` | Bacterial MurC ATP-site ref | `-10.55` | `-9.39` | `-9.96` (`3NXU`) | `+0.00` | `+0.83` | `0.33` | `406 / 3.27 / 0.33 / 0.39` |
| REF | **AZ8074_1H (Ref MurC)** | `REFERENCE_CTRL` | Bacterial MurC ATP-site ref | `-9.63` | `-8.99` | `-10.06` (`3LN1`) | `-0.75` | `+0.84` | `0.36` | `354 / 2.05 / 0.53 / 0.55` |
| **3** | **Empagliflozin** (`CID 11949646`) | `US_FDA_APPROVED` | SGLT2 (non-kinase) | `-10.72` | `-10.47` | `-9.19` (`3LN1`) | **`+1.40`** | **`+1.43`** | `0.34` | `451 / 1.61 / 0.48 / 0.53` |
| **4** | **Nebivolol** (`CID 71301`) | `US_FDA_APPROVED` | ADRB1 (beta-1 blocker) | `-10.84` | `-9.55` | `-9.55` (`3NXU`) | **`+0.65`** | **`+0.96`** | `0.35` | `405 / 2.36 / 0.46 / 0.69` |
| **5** | **Cabotegravir** (`CID 54713659`) | `US_FDA_APPROVED` | HIV-1 integrase (Mg2+ chelator) | `-10.49` | `-10.42` | `-10.36` (`3NXU`) | **`+0.10`** | **`+0.75`** | `0.36` | `405 / 0.96 / 0.32 / 0.79` |
| **6** | **Sumatriptan** (`CID 5358`) | `US_FDA_APPROVED_GENERIC` | 5-HT1B/1D (non-kinase) | `-9.62` | `-8.80` | `-7.66` (`3LN1`) | **`+1.55`** | **`+2.13`** | `0.46` | `295 / 1.32 / 0.43 / 0.84` |
| **7** | **Picotamide** (`CID 4814`) | `EU_ITALY_APPROVED` | TXA2 synthase/receptor | `-10.50` | `-9.34` | `-9.25` (`3NXU`) | **`+0.67`** | **`+1.16`** | `0.35` | `376 / 2.35 / 0.14 / 0.66` |
| **8** | **Gosogliptin** (`CID 11516136`) | `RU_APPROVED` | DPP-4 (low cLogP/high Fsp3; non-1° amine) | `-10.34` | `-8.66` | `-8.67` (`1HCK`) | **`+0.83`** | **`+0.83`** | `0.36` | `366 / 0.20 / 0.71 / 0.82` |
| **9** | **Tofogliflozin** (`CID 46908929`) *(spiroketal)* | `JP_APPROVED` | SGLT2 (spiroketal) | `-10.44` | `-9.31` | `-9.56` (`3NXU`) | **`+0.31`** | **`+0.47`** | `0.35` | `386 / 1.00 / 0.46 / 0.63` |
| **10** | **Scorzocreticin** (`CID 10913129`) | `BOTANICAL_NP` | None (natural isocoumarin) | `-10.13` | `-9.18` | `-9.17` (`3LN1`) | **`+0.48`** | **`+0.67`** | `0.46` | `286 / 2.56 / 0.19 / 0.83` |
| **11** | **Didesmethyl cariprazine** (`CID 11200383`) | `ACTIVE_METABOLITE` | D2/D3 (cariprazine metab.) | `-10.04` | `-9.29` | `-9.35` (`3NXU`) | **`+0.32`** | **`+0.75`** | `0.37` | `399 / 3.73 / 0.63 / 0.79` |
| **12** | **Omarigliptin** (`CID 46209133`) | `JP_APPROVED` | DPP-4 (non-kinase, 1° amine) | `-10.01` | `-8.94` | `-9.40` (`2SRC`) | **`+0.07`** | **`+0.07`** | `0.35` | `398 / 1.14 / 0.47 / 0.83` |

### 4.2 Track B — Known Kinase / PARP / ATP-Mimetic Probes (Chemical Starting Scaffolds Only)

| # | Compound (PubChem CID) | Regulatory Status | Known Human / Primary Target | Best MurC | Best MurD | Worst Human | `ΔSel_max` | `ΔSel_kin` | `LE` | MW / cLogP / Fsp3 / QED |
|---:|---|---|---|---:|---:|---|---:|---:|---:|---|
| **1** | **N-{5-[4-(4-methylpiperazin-1-yl...** (`CID 6914568`) | `SYNTHETIC_PROBE` | 7-Azaindole kinase-like probe | `-12.35` | `-11.28` | `-10.84` (`3NXU`) | **`+0.97`** | **`+2.22`** | `0.38` | `412 / 3.63 / 0.21 / 0.54` |
| **2** | **Filgotinib** (`CID 49831257`) | `EU_UK_JP_APPROVED` | JAK1 kinase (scaffold) | `-11.53` | `-10.19` | `-10.05` (`3NXU`) | **`+0.81`** | **`+1.33`** | `0.36` | `426 / 1.98 / 0.38 / 0.67` |
| **3** | **Niraparib** (`CID 24958200`) | `US_FDA_APPROVED` | PARP1/2 (scaffold) | `-10.62` | `-9.72` | `-9.48` (`3NXU`) | **`+0.69`** | **`+0.86`** | `0.42` | `320 / 2.59 / 0.26 / 0.78` |
| **4** | **AT-7867** (`CID 11175137`) | `SYNTHETIC_PROBE` | AKT/p70S6K kinase (probe) | `-10.55` | `-9.64` | `-9.33` (`3NXU`) | **`+0.77`** | **`+1.79`** | `0.42` | `338 / 4.40 / 0.25 / 0.74` |
| **5** | **4-Chloro-6-{5-[(2-morpholin-4-y...** (`CID 135566415`) | `SYNTHETIC_PROBE` | HSP90/ATP-site probe | `-10.60` | `-9.10` | `-8.93` (`3LN1`) | **`+0.93`** | **`+1.22`** | `0.36` | `390 / 3.30 / 0.32 / 0.62` |

*Note on EuropePMC disambiguation:* Raw text queries returned 2 cardiovascular papers for Empagliflozin (human cardiac `MURC`/`CAVIN4` caveolin protein), 1 EBMT conference abstract compendium for Filgotinib, and 1 1993 *B. subtilis* sporulation paper for `AT-7867` (`0` for `AT7867`); manual title inspection confirmed **`0` bacterial MurC/MurD ligase papers** for all 15 purchasable hits.

### 4.3 Full 12-Pocket AutoDock Vina `exh=16` (3-Seed Mean, kcal/mol) Matrix

| Compound | `6X9N` MurC | `6X9F` MurC | `1P3D` MurC | `2F00` MurC | `7TI7` MurD | `7SY9` MurD | `4UAG` MurD | `1HCK` CDK2 | `2SRC` SRC | `6LUD` EGFR | `3NXU` CYP3A4 | `3LN1` COX2 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| AZ5595 (Ref MurC) | `-8.71` | `-9.85` | `-10.55` | `-9.59` | `-9.39` | `-7.52` | `-7.52` | `-9.13` | `-9.04` | `-7.67` | `-9.96` | `-9.36` |
| AZ8074_1H (Ref MurC) | `-8.46` | `-8.69` | `-9.63` | `-9.20` | `-8.99` | `-8.09` | `-7.44` | `-8.47` | `-8.45` | `-7.73` | `-9.48` | `-10.06` |
| N-{5-[4-(4-methylpipera... | `-9.54` | `-12.35` | `-11.34` | `-10.37` | `-11.28` | `-7.55` | `-7.82` | `-8.58` | `-9.60` | `-8.39` | `-10.84` | `-5.32` |
| Empagliflozin | `-9.15` | `-10.72` | `-10.42` | `-8.60` | `-10.47` | `-7.61` | `-7.93` | `-8.43` | `-9.17` | `-7.81` | `-9.08` | `-9.19` |
| Filgotinib | `-8.96` | `-10.77` | `-11.53` | `-10.19` | `-10.19` | `-7.29` | `-8.33` | `-9.53` | `-9.29` | `-8.35` | `-10.05` | `-6.85` |
| Niraparib | `-8.99` | `-10.19` | `-10.62` | `-9.84` | `-9.72` | `-7.70` | `-7.27` | `-9.31` | `-8.85` | `-8.20` | `-9.48` | `-7.54` |
| Nebivolol | `-8.91` | `-9.92` | `-10.84` | `-10.37` | `-9.55` | `-7.34` | `-7.94` | `-9.03` | `-9.24` | `-7.65` | `-9.55` | `-9.45` |
| AT-7867 | `-8.68` | `-9.86` | `-10.55` | `-8.44` | `-9.64` | `-7.72` | `-7.77` | `-8.30` | `-8.19` | `-7.50` | `-9.33` | `-8.79` |
| 4-Chloro-6-{5-[(2-morph... | `-8.93` | `-9.91` | `-10.60` | `-9.43` | `-9.10` | `-7.67` | `-7.67` | `-8.37` | `-8.63` | `-7.63` | `-8.84` | `-8.93` |
| Cabotegravir | `-9.57` | `-9.87` | `-10.49` | `-10.09` | `-10.42` | `-8.41` | `-7.59` | `-9.71` | `-9.46` | `-8.70` | `-10.36` | `-7.07` |
| Sumatriptan | `-7.21` | `-8.69` | `-9.62` | `-7.74` | `-8.80` | `-6.22` | `-7.09` | `-7.03` | `-7.08` | `-6.07` | `-7.19` | `-7.66` |
| Picotamide | `-8.54` | `-9.77` | `-10.50` | `-10.06` | `-9.34` | `-7.00` | `-7.66` | `-8.33` | `-8.76` | `-7.71` | `-9.25` | `-9.10` |
| Gosogliptin | `-8.58` | `-10.03` | `-10.34` | `-8.59` | `-8.66` | `-7.57` | `-7.91` | `-8.67` | `-7.63` | `-7.56` | `-8.58` | `-7.58` |
| Tofogliflozin | `-9.08` | `-10.44` | `-9.72` | `-9.24` | `-9.31` | `-7.86` | `-8.07` | `-8.27` | `-9.41` | `-7.89` | `-9.56` | `-6.25` |
| Scorzocreticin | `-8.32` | `-9.31` | `-10.13` | `-8.53` | `-9.18` | `-7.26` | `-7.29` | `-8.71` | `-8.98` | `-7.49` | `-8.76` | `-9.17` |
| Didesmethyl cariprazine | `-8.76` | `-9.31` | `-10.04` | `-8.42` | `-9.29` | `-7.72` | `-7.01` | `-8.91` | `-8.39` | `-7.37` | `-9.35` | `-7.35` |
| Omarigliptin | `-8.79` | `-9.55` | `-10.01` | `-8.81` | `-8.94` | `-7.30` | `-6.98` | `-9.38` | `-9.40` | `-7.69` | `-9.39` | `-5.30` |

---

## 5. Priority Experimental Follow-Up Recommendations

1. **Cleanest Non-Kinase Repurposing & Natural-Product Leads (Immediate Recombinant MurC / MurD ADP-Glo or Malachite Green Assay):**
   - **Empagliflozin (`CID 11949646`, US FDA / EU / JP approved, SGLT2):** Non-ketal β-C-glucoside mimicking the ribose/sugar H-bond network across both MurC (`-10.72` / `-10.42 kcal/mol`) and MurD (`-10.47 kcal/mol`), achieving **`+1.40 kcal/mol`** selectivity over all 5 human off-targets (`+1.43 kcal/mol` vs human kinases), low lipophilicity (`cLogP = 1.61`), high `Fsp3 = 0.48`, and an exceptionally well-established non-kinase human safety profile.
   - **Sumatriptan (`CID 5358`, US FDA off-patent generic, 5-HT1B/1D):** Compact, fragment-like lead (`MW = 295.4`, `cLogP = 1.32`, `QED = 0.84`, `LE = 0.46`, basic tertiary amine) with the highest overall selectivity margin (**`+1.55 kcal/mol`** vs worst human off-target, **`+2.13 kcal/mol`** vs human kinases).
   - **Gosogliptin (`CID 11516136`, Russia-approved DPP-4) & Omarigliptin (`CID 46209133`, Japan-approved DPP-4, primary amine):** Non-kinase DPP-4 inhibitors with favorable physicochemical profiles (`Gosogliptin`: low `cLogP = 0.20`, high `Fsp3 = 0.71`, `rot = 3`, `+0.83 kcal/mol` margin, no primary amine; `Omarigliptin`: primary amine eNTRy feature, `cLogP = 1.14`, `rot = 3`, `+0.07` margin within Vina noise; check pH 7.4 protonation).
   - **Cabotegravir (`CID 54713659`, US FDA / EU approved, HIV-1 integrase):** Viral Mg2+-chelating carbamoyl pyridone (`cLogP = 0.96`, `rot = 3`, `QED = 0.79`) with no primary human kinase target and the strongest apo `7SY9` MurD (`-8.41 kcal/mol`) and `6X9N` MurC (`-9.57 kcal/mol`) scores among approved drugs (`+0.10` margin within Vina noise).
   - **Scorzocreticin (`CID 10913129`, Botanical NP, `VEND:YES`):** Compact, rigid natural isocoumarin (`MW = 286.3`, `rot = 2`, `QED = 0.83`, `LE = 0.46`, `MurC -10.13`, `MurD -9.18`, `+0.48 kcal/mol` margin).
   - **Picotamide (`CID 4814`, Italy/EU-approved TXA2 modulator) & Nebivolol (`CID 71301`, US FDA-approved ADRB1 blocker, docked as undefined stereoisomer; resolve stereo & check pH 7.4):** Clean non-kinase dual-pocket binders (`+0.67` and `+0.65 kcal/mol` best-orthologue margins).
2. **Known Kinase / PARP / ATP-Pocket Chemical Starting Scaffolds (Hit-to-Lead SAR — Not Standalone Repurposing Drugs):**
   - Because **Filgotinib** (EU/UK/JP-approved JAK1 kinase inhibitor), **Niraparib** (US FDA-approved PARP1/2 oncology drug), **AT-7867** (AKT/p70S6K kinase probe), **CID 6914568** (7-azaindole hinge probe), and **CID 135566415** (resorcinol-benzisoxazole HSP90/ATP-pocket probe) act on potent human ATP/NAD+-binding enzymes, they should be treated strictly as **structural tool compounds / medicinal-chemistry starting scaffolds** for dialing out mammalian off-target activity rather than direct repurposing candidates.
   - Notably, **CID 6914568** achieves the strongest dual-pocket binding in the entire 51,742-compound screen (`MurC -12.35`, `MurD -11.28 kcal/mol`) with **`+2.22 kcal/mol`** selectivity over CDK2/SRC/EGFR, making its 7-azaindole hinge vector valuable for biochemical SAR against MurC/MurD.

### 5.1 Canonical SMILES, InChIKeys & Docked Pose Files (`poses/`)

| # | Name | PubChem CID | Regulatory Status | InChIKey | Canonical SMILES |
|---:|---|---:|---|---|---|
| 1 | N-{5-[4-(4-methylpiperazin-1-yl... | `6914568` | `SYNTHETIC_PROBE` | `YJWJKKXGAPWLGT-UHFFFAOYSA-N` | `CN1CCN(C2=CC=C(C3=CN=C4NC=C(NC(=O)C5=CC=CN=C5)C4=C3)C=C2)CC1` |
| 2 | Empagliflozin | `11949646` | `US_FDA_APPROVED` | `OBWASQILIWPZMG-QZMOQZSNSA-N` | `OC[C@H]1O[C@@H](c2ccc(Cl)c(Cc3ccc(O[C@H]4CCOC4)cc3)c2)[C@H](O)[C@@H](O)[C@@H]1O` |
| 3 | Filgotinib | `49831257` | `EU_UK_JP_APPROVED` | `RIJLVEAXPNLDTC-UHFFFAOYSA-N` | `O=C(Nc1nc2cccc(-c3ccc(CN4CCS(=O)(=O)CC4)cc3)n2n1)C1CC1` |
| 4 | Niraparib | `24958200` | `US_FDA_APPROVED` | `PCHKPVIQAHNQLW-CQSZACIVSA-N` | `NC(=O)c1cccc2cn(-c3ccc([C@@H]4CCCNC4)cc3)nc12` |
| 5 | Nebivolol | `71301` | `US_FDA_APPROVED` | `KOHIRBRYDXPAMZ-UHFFFAOYSA-N` | `OC(CNCC(O)C1CCc2cc(F)ccc2O1)C1CCc2cc(F)ccc2O1` |
| 6 | AT-7867 | `11175137` | `SYNTHETIC_PROBE` | `LZMOSYUFVYJEPY-UHFFFAOYSA-N` | `ClC1=CC=C(C2(C3=CC=C(C4=CNN=C4)C=C3)CCNCC2)C=C1` |
| 7 | 4-Chloro-6-{5-[(2-morpholin-4-y... | `135566415` | `SYNTHETIC_PROBE` | `JLIRVZVVCCIAKG-UHFFFAOYSA-N` | `OC1=CC(O)=C(C2=NOC3=CC=C(NCCN4CCOCC4)C=C23)C=C1Cl` |
| 8 | Cabotegravir | `54713659` | `US_FDA_APPROVED` | `WCWSTNLSLKSJPK-LKFCYVNXSA-N` | `C[C@H]1CO[C@@H]2Cn3cc(C(=O)NCc4ccc(F)cc4F)c(=O)c(O)c3C(=O)N12` |
| 9 | Sumatriptan | `5358` | `US_FDA_APPROVED_GENERIC` | `KQKPFRSPSRPDEB-UHFFFAOYSA-N` | `CNS(=O)(=O)Cc1ccc2[nH]cc(CCN(C)C)c2c1` |
| 10 | Picotamide | `4814` | `EU_ITALY_APPROVED` | `KYWCWBXGRWWINE-UHFFFAOYSA-N` | `COc1ccc(C(=O)NCc2cccnc2)cc1C(=O)NCc1cccnc1` |
| 11 | Gosogliptin | `11516136` | `RU_APPROVED` | `QWEWGXUTRTXFRF-KBPBESRZSA-N` | `O=C([C@@H]1C[C@H](N2CCN(c3ncccn3)CC2)CN1)N1CCC(F)(F)C1` |
| 12 | Tofogliflozin | `46908929` | `JP_APPROVED` | `VWVKUNOPTJGDOB-BDHVOXNPSA-N` | `CCc1ccc(Cc2ccc3c(c2)[C@]2(OC3)O[C@H](CO)[C@@H](O)[C@H](O)[C@H]2O)cc1` |
| 13 | Scorzocreticin | `10913129` | `BOTANICAL_NP` | `YDKSIUTUSDFNRH-AWEZNQCLSA-N` | `COC1=CC=C([C@@H]2CC3=CC(O)=CC(O)=C3C(=O)O2)C=C1` |
| 14 | Didesmethyl cariprazine | `11200383` | `ACTIVE_METABOLITE` | `UMTWXZNVNBBFLC-SHTZXODSSA-N` | `NC(=O)N[C@H]1CC[C@H](CCN2CCN(c3cccc(Cl)c3Cl)CC2)CC1` |
| 15 | Omarigliptin | `46209133` | `JP_APPROVED` | `MKMPWKUAHLTIBJ-ISTRZQFTSA-N` | `CS(=O)(=O)n1cc2c(n1)CN([C@H]1CO[C@H](c3cc(F)ccc3F)[C@@H](N)C1)C2` |
