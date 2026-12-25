# Open-Science Dual-Pocket MurC/MurD Ligase Virtual Screen

> ### ⚠️ `v2.0` Erratum (`2026-12-25`) — Computational Predictions for Empagliflozin, Nebivolol, CID 6914568, and Omarigliptin Withdrawn
> Follow-up `10.0 ns` (`310 K`) explicit-water MD (`OpenMM 8.6.1`, `n = 1`) and `pH 7.4` protonation checks (`Dimorphite-DL`) found that the docked poses of **CID 6914568** (`5.21 Å` drift in `6X9F` MurC), **Empagliflozin** (`4.05 Å` in `6X9F`), and **Nebivolol** (`16.67 Å` dissociation in `7TI7` MurD) failed a stability screen, and **Omarigliptin** lost docking selectivity at `pH 7.4`. **Gosogliptin** is marked **marginal / unresolved** (simulated only as its minor neutral species, drifting to `3.23 Å` by `10 ns` in `7TI7`; dominant `+1` form not yet simulated), and the other 10 `v1.0` picks have no MD evidence (static docking only).
> - **Why `v2.0` & What's New ([`ERRATA.md`](ERRATA.md)):** Full `2.5–10.0 ns` RMSD checkpoint logs ([`data/mur_v2_openmm_10ns_audit.json`](data/mur_v2_openmm_10ns_audit.json)), starting 26 Å shell PDBs ([`receptors/md_shell26_pdbs/`](receptors/md_shell26_pdbs/)), explicit-H ligand `.sdf` files ([`poses/md_ligands_sdf/`](poses/md_ligands_sdf/)), force-field/shell/`KCX198` limitations (score-matched decoy controls are **pending for `v2.1`**), additive status columns in [`data/mur_final_candidates_public.csv`](data/mur_final_candidates_public.csv), archived unvalidated `12.03M` hypotheses ([`data/mur_v2_12m_hypotheses.csv`](data/mur_v2_12m_hypotheses.csv)), and [`SHA256SUMS.txt`](SHA256SUMS.txt). The `v1.0` text below is retained intact for provenance.

![Open-Science Dual MurC/MurD Screen Summary](assets/mur_screen_summary.png)
*Historical `v1.0` (`2026-12-21`) static-docking summary figure retained intact for provenance — superseded by the `v2.0` Erratum above (`Empagliflozin`, `CID 6914568`, `Nebivolol`, and `Omarigliptin` are withdrawn; see [`ERRATA.md`](ERRATA.md)).*

Control-gated computational enzymology benchmark and virtual screen targeting the conserved ATP-binding sites of bacterial **MurC** and **MurD** peptidoglycan ligases (*Pseudomonas aeruginosa*, *Acinetobacter baumannii*, *Escherichia coli*, and *Haemophilus influenzae*) with explicit counter-screening against 5 human off-targets (`CDK2`, `c-SRC`, `EGFR`, `CYP3A4`, `COX-2`).

A two-stage funnel was used: a fast rigid-conformer pre-filter across **51,742 public compounds**, followed by independent, fully open flexible docking confirmation using **RCSB PDB**, **AlphaFold DB (`AF-Q9HW02-F1`)**, **RDKit**, **Meeko**, **AutoDock Vina (`exh=16`)** (480 Stage-A single-seed + 936 Stage-B 3-seed runs across all 12 pockets), **PubChem Chemical Vendors**, and **EuropePMC**. Released under **CC BY 4.0** for open reuse by the Open Source Antibiotics (OSA) Mur ligase consortium and the wider antimicrobial research community.

> **Non-Clinical Research Disclaimer:** All compounds in this repository are unvalidated computational outputs with no experimental support. Following the `v2.0` self-audit ([`ERRATA.md`](ERRATA.md)), the `v1.0` picks below are retained strictly as static-docking records (`4` withdrawn, `1` marginal/unresolved, `10` untested in MD), and the `v2.0` `12.03M` entries ([`data/mur_v2_12m_hypotheses.csv`](data/mur_v2_12m_hypotheses.csv)) are archived computational hypotheses not recommended for testing prior to `v2.1` score-matched decoy and `OpenFF`/`GAFF2` calibration. None has been experimentally validated as a MurC/MurD inhibitor or clinical antibacterial treatment in this work.

---

## 1. Key Finding: Structural Remediation of `6X9N` / `6X9F` (Relates to OSA `#114`)

Initial redocking controls halted our first screening pass because the *P. aeruginosa* MurC crystal structures `6X9N` (2.25 Å, `AZ5595`) and `6X9F` (2.35 Å, `AZ8074`) each lack **162 C-terminal Domain 3 residues** (`REMARK 465`, leaving 7/30 and 7/26 ligand atoms solvent-exposed), and RCSB CCD / RDKit canonicalization assigns `AZ8074` (`UXP`) the hinge-incompatible `2H`-pyrazolopyrimidine tautomer (`8.243 Å` initial redocking RMSD).

Completing Domain 3 via ATP-domain core superposition (`0.210 Å` / `0.197 Å` Cα RMSD) of AlphaFold full-length *P. aeruginosa* MurC (`AF-Q9HW02-F1`), rotating `CYS226`/`CYS219` thiol H away from the hinge donor, retaining conserved crystallographic hinge waters (`HOH A 649/659`), applying `1H`-pyrazolopyrimidine tautomerization, and adding full-length MurC crystals (`1P3D`, `2F00`) **passed 3 of 4 redocking controls (`< 1.5 Å`)** and sharply improved `6X9F`:

### Redocking Controls (`AutoDock Vina exh=16`, 3 seeds, `< 1.5 Å` gate)

| Receptor | Native Ligand | Vina Mean (±SD) | Top-1 RMSD | Gate Status |
|---|---|---:|---:|---|
| `1P3D` (*H. influenzae* full-length holo MurC + `UMA` + `2×Mn2+`) | `ANP` | `-11.52 ± 0.01` | **`0.993 Å`** | **PASS** |
| `7TI7` (*A. baumannii* full-length holo MurD + `KCX198` + `Mg2+`) | `ADP` | `-9.84 ± 0.02` | **`1.253 Å`** | **PASS** |
| `6X9N_MurC_Pa_Full` (`AF-Q9HW02` Dom3 + `CYS226-H` + `HOH 649/659`) | `AZ5595` | `-8.69 ± 0.01` | **`1.464 Å`** | **PASS** *(was `3.071 Å`)* |
| `6X9F_MurC_Pa_Full` (`AF-Q9HW02` Dom3 + `CYS219-H` + `HOH 649` + `1H`) | `AZ8074` (`1H`) | `-8.70 ± 0.09` | `1.983 Å` (`1.559 Å` c#3) | **IMPROVED** *(was `8.243 Å`; still > `1.5 Å`)* |

### Full 1,002-Compound Enrichment Disclosure (`2` MurC Actives vs. `1,000` Random Public Compounds)

Enrichment was evaluated using only **2 MurC reference actives** (`AZ5595`, `AZ8074_1H`) embedded in 1,000 random public compounds (`n = 186` in the clean `PAINS=0, Brenk=0, MW 250–500` subset; `EF1% = 0.0×` across pockets, and human `1HCK` CDK2 reached `0.8995` clean AUROC, reflecting shared ATP-site character):

- **Strong enrichment (`≥ 0.90` clean AUROC):** `7SY9` (*P. aeruginosa* apo MurD: clean AUROC **`0.9891`**, `EF5% = 20.7×`, all-1,002 `0.9730`), `2F00` (*E. coli* MurC: clean AUROC **`0.9783`**, `EF5% = 20.7×`, all-1,002 `0.9850`), `6X9F_Full` (clean `0.8913`, all-1,002 `0.9100`, `EF5% = 10.0×`).
- **Weaker / below-gate enrichment (disclosed transparently):** `1P3D` (clean `0.7880`), `6X9N_Full` (clean `0.7364`, `EF5% = 0.0×`), `4UAG` (clean `0.6766`), and **`7TI7` holo MurD (clean `0.5707` — near random on the 2 MurC-specific actives)**. Full numbers for all 12 pockets are in [`data/remediated_controls_report.json`](data/remediated_controls_report.json).

---

## 2. Historical `v1.0` Dual-Pocket MurC/MurD Static-Docking Tables *(See `v2.0 Status` Column)*

> **`v2.0` Status Summary:** `4` withdrawn (`3` failed `10 ns` MD stability screen, `1` lost `pH 7.4` selectivity), `1` marginal/unresolved (neutral minor species only), and `10` untested in MD (static docking only). See [`ERRATA.md`](ERRATA.md) and the `v2_status` column in [`data/mur_final_candidates_public.csv`](data/mur_final_candidates_public.csv).

From **51,742** public compounds (`14,479` passing `PAINS=0`, `Brenk=0`, non-reactive → `80` diverse scaffolds in Stage-A single-seed Vina `exh=16` → `24` finalists in Stage-B **3-seed AutoDock Vina `exh=16` across all 12 pockets = 936 runs**), **15** commercially purchasable (`VEND:YES`) hits showed positive best-orthologue docking margin (`ΔSel_max > 0`), `NIH = 0`, and **`0` bacterial MurC/MurD papers** on EuropePMC.

> **Important Methodological Caveats:**
> - **Best-orthologue margin (`ΔSel_max = Worst_Human − 0.5×[Best_MurC + Best_MurD]`):** This is an uncalibrated docking-score margin, not experimental selectivity. `Best_MurD` is consistently driven by holo **`7TI7`** (where clean MurC-active enrichment was `0.571`). Orthologue-mean margins are smaller (e.g., Empagliflozin `~0.0`), and small margins (`Cabotegravir +0.10`, `Omarigliptin +0.07`) lie well within Vina scoring noise (per-pocket seed SDs reach `0.50–0.90 kcal/mol` on flexible ligands).
> - **Ligand preparation:** All ligands were docked in **neutral (uncharged)** states via standard RDKit/Meeko; basic amines (`Sumatriptan`, `Nebivolol`, `Gosogliptin`, `Omarigliptin`) should be re-checked at physiological pH 7.4 protonation. **Nebivolol** was docked with undefined stereocentres (`UHFFFAOYSA` in InChIKey). Only **Omarigliptin** carries a primary amine (Hergenrother `eNTRy` rule); `Gosogliptin` has favorable low `cLogP` / high `Fsp3` without a primary amine.

### Track A — `v1.0` Non-Kinase Repurposing & Natural-Product Entries

| Compound (PubChem CID) | `v2.0 Status` | Regulatory Status | Known Human / Primary Target | Best MurC | Best MurD (`7TI7`) | Worst Human | `ΔSel_max` | `ΔSel_kin` | `LE` | MW / cLogP / Fsp3 |
|---|---|---|---|---:|---:|---|---:|---:|---:|---|
| ~~Empagliflozin~~ (`11949646`) | **Withdrawn (MD)** | US FDA / EU / JP | SGLT2 (non-kinase β-C-glucoside) | `-10.72` | `-10.47` | `-9.19` (`3LN1`) | `+1.40` | `+1.43` | `0.34` | `451 / 1.61 / 0.48` |
| **Sumatriptan** (`5358`) | Untested (static only) | US FDA (off-patent generic) | 5-HT1B/1D (non-kinase; check pH 7.4) | `-9.62` | `-8.80` | `-7.66` (`3LN1`) | `+1.55` | `+2.13` | `0.46` | `295 / 1.32 / 0.43` |
| **Gosogliptin** (`11516136`) | **Marginal / unresolved** | Russia approved *(not US FDA)* | DPP-4 (low cLogP, high Fsp3; non-primary amine) | `-10.34` | `-8.66` | `-8.67` (`1HCK`) | `+0.83` | `+0.83` | `0.36` | `366 / 0.20 / 0.71` |
| **Picotamide** (`4814`) | Untested (static only) | Italy / EU approved *(not US FDA)* | TXA2 synthase/receptor | `-10.50` | `-9.34` | `-9.25` (`3NXU`) | `+0.67` | `+1.16` | `0.35` | `376 / 2.35 / 0.14` |
| ~~Nebivolol~~ (`71301`) | **Withdrawn (MD)** | US FDA / EU | ADRB1 *(undefined stereo; check pH 7.4)* | `-10.84` | `-9.55` | `-9.55` (`3NXU`) | `+0.65` | `+0.96` | `0.35` | `405 / 2.36 / 0.46` |
| **Scorzocreticin** (`10913129`) | Untested (static only) | Botanical natural product | None (natural isocoumarin) | `-10.13` | `-9.18` | `-9.17` (`3LN1`) | `+0.48` | `+0.67` | `0.46` | `286 / 2.56 / 0.19` |
| **Cabotegravir** (`54713659`) | Untested (static only) | US FDA / EU | HIV-1 integrase (Mg2+ chelator; *within noise*) | `-10.49` | `-10.42` | `-10.36` (`3NXU`) | `+0.10` | `+0.75` | `0.36` | `405 / 0.96 / 0.32` |
| ~~Omarigliptin~~ (`46209133`) | **Withdrawn (pH 7.4)** | Japan approved *(not US FDA)* | DPP-4 (primary amine, eNTRy; *within noise*) | `-10.01` | `-8.94` | `-9.40` (`2SRC`) | `+0.07` | `+0.07` | `0.35` | `398 / 1.14 / 0.47` |

*(Also in `data/mur_final_candidates_public.csv`, both `Untested (static only)`: `Didesmethyl cariprazine` [`CID 11200383`, active metabolite, `+0.32`] and `Tofogliflozin` [`CID 46908929`, Japan-approved SGLT2 spiroketal, `+0.31`].)*

### Track B — `v1.0` Kinase / PARP / ATP-Pocket Chemical Starting Scaffolds *(Hit-to-Lead SAR Only)*

Disclosed transparently as **structural starting scaffolds** (not standalone repurposing drugs) due to known mammalian ATP/NAD+-binding activity:

| Compound (PubChem CID) | `v2.0 Status` | Regulatory Status | Known Human Target | Best MurC | Best MurD (`7TI7`) | Worst Human | `ΔSel_max` | `ΔSel_kin` | `LE` |
|---|---|---|---|---:|---:|---|---:|---:|---:|
| ~~CID 6914568~~ (7-azaindole nicotinamide) | **Withdrawn (MD)** | Synthetic probe | 7-Azaindole ATP-hinge scaffold | `-12.35` | `-11.28` | `-10.84` (`3NXU`) | `+0.97` | `+2.22` | `0.38` |
| **CID 135566415** (morpholino-benzisoxazole) | Untested (static only) | Synthetic probe | Resorcinol-benzisoxazole (HSP90/ATP probe) | `-10.60` | `-9.10` | `-8.93` (`3LN1`) | `+0.93` | `+1.22` | `0.36` |
| **Filgotinib** (`49831257`) | Untested (static only) | EU / UK / JP *(not US FDA)* | JAK1 kinase | `-11.53` | `-10.19` | `-10.05` (`3NXU`) | `+0.81` | `+1.33` | `0.36` |
| **AT-7867** (`11175137`) | Untested (static only) | Synthetic probe | AKT1/2/3 & p70S6K kinase | `-10.55` | `-9.64` | `-9.33` (`3NXU`) | `+0.77` | `+1.79` | `0.42` |
| **Niraparib** (`24958200`) | Untested (static only) | US FDA / EU | PARP1/2 oncology drug | `-10.62` | `-9.72` | `-9.48` (`3NXU`) | `+0.69` | `+0.86` | `0.42` |

*Reference MurC controls on the exact same 12-pocket panel: `AZ5595` (`MurC -10.55`, `MurD -9.39`, `WorstHum -9.96`, `ΔSel_max = +0.00`, `ΔSel_kin = +0.83`); `AZ8074_1H` (`MurC -9.63`, `MurD -8.99`, `WorstHum -10.06`, `ΔSel_max = -0.75`, `ΔSel_kin = +0.84`).*

---

## 3. Repository Structure & Reproducibility

Every Vina score in this repository can be reproduced directly using standard `AutoDock Vina` (`exh=16`, seeds `42, 137, 2026`) with the deposited receptors and box coordinates (raw Stage-1 pre-filter scores for the 51,742-compound library and human-pocket poses are not included):

- [`ERRATA.md`](ERRATA.md) — **`v2.0` Self-Audit Erratum (`2026-12-25`):** `v1.0` retractions, `2.5–10.0 ns` explicit-water MD checkpoint table, force-field/shell/electrostatic caveats, and biochemical assay-interference controls.
- [`receptors/`](receptors/) — All **12 prepared receptor `.pdbqt` files** (including Domain-3 grafted `6X9N_MurC_Pa_Full_rec.pdbqt` and `6X9F_MurC_Pa_Full_rec.pdbqt`), [`receptors/box_coordinates.json`](receptors/box_coordinates.json), and **`receptors/md_shell26_pdbs/`** (exact 3 starting 26 Å MD pocket-shell PDBs).
- [`poses/`](poses/) — **182** `v1.0` docked poses (`.pdbqt`), **`poses/controls/`** (4 cognate redocked poses), **`poses/md_ligands_sdf/`** (**16** explicit-H starting `.sdf` structures preserving bond orders, stereo, and charge for every MD run), and **`poses/v2_hypotheses/`** (**6** exact `PC3D` MD starting poses + **28** 7-pocket 2D re-embed poses).
- [`SHA256SUMS.txt`](SHA256SUMS.txt) — File-integrity SHA-256 checksum manifest across all repository data, receptors, poses, and docs.
- [`data/mur_final_candidates_public.csv`](data/mur_final_candidates_public.csv) — Finalist CSV of all 15 `v1.0` hits + 2 reference controls, preserved intact with additive `v2_status` erratum columns.
- [`data/mur_v2_openmm_10ns_audit.json`](data/mur_v2_openmm_10ns_audit.json) — Machine-readable `2.5 / 5.0 / 7.5 / 10.0 ns` explicit-water OpenMM RMSD checkpoint logs and protocol metadata for all 16 simulated complexes.
- [`data/mur_v2_12m_hypotheses.csv`](data/mur_v2_12m_hypotheses.csv) — Full 12-pocket Vina scores, stereoisomer/protonation sensitivities, and caveats for the 3 unvalidated `12.03M`-screen computational hypotheses.
- [`data/remediated_controls_report.json`](data/remediated_controls_report.json) — Machine-readable redocking RMSDs and full 12-pocket 1,002-compound enrichment control metrics.
- [`data/final_24_audited.json`](data/final_24_audited.json) — Full 24-finalist `v1.0` JSON audit (3-seed Vina means/SDs, RDKit PAINS/Brenk/NIH checks, PubChem vendor status, and EuropePMC counts).
- [`MUR_FINAL_SCREEN_REPORT.md`](MUR_FINAL_SCREEN_REPORT.md) — Detailed `v1.0` benchmark report and canonical SMILES/InChIKeys (superseded by [`ERRATA.md`](ERRATA.md)).
- [`GITHUB_ISSUE_DRAFT.md`](GITHUB_ISSUE_DRAFT.md) — Original `v1.0` summary drafted for the Open Source Antibiotics `murligase` repository.
- [`LICENSE`](LICENSE) — Creative Commons Attribution 4.0 International (CC BY 4.0).
