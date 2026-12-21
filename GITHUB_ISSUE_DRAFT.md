# Draft GitHub Issue for `opensourceantibiotics/murligase`

**Target URL:** https://github.com/opensourceantibiotics/murligase/issues/new  
**Suggested Title:** `Control-gated dual MurC/MurD virtual screen: 6X9N/6X9F Domain-3 + 1H-tautomer remediation (#114) and purchasable non-kinase leads`

---

### Summary

*(Relates to #114 on the `6X9N`/`6X9F` Domain-3 truncation & AZ binding-mode justification.)*

We ran a control-gated, two-stage open-science virtual screen of **51,742 public compounds** across a 12-structure MurC/MurD ATP-site panel (**4 MurC** + **3 MurD** + **5 human off-targets**: `1HCK` CDK2, `2SRC` c-SRC, `6LUD` EGFR, `3NXU` CYP3A4, `3LN1` COX-2): a fast rigid-conformer pre-filter followed by independent flexible **AutoDock Vina (`exhaustiveness=16`, RDKit/Meeko)** validation (480 Stage-A single-seed runs on the top 80 scaffolds + 936 Stage-B 3-seed runs on 24 finalists across all 12 pockets), audited via `PubChem Chemical Vendors` and `EuropePMC`.

Finalist tables (CSV/JSON), control receipts, all **12 prepared receptor `.pdbqt` files + Vina box coordinates** (including Domain-3 grafted `6X9N`/`6X9F`), the **4 cognate redocked control `.pdbqt` poses** (`poses/controls/`), and **182 docked bacterial-pocket `.pdbqt` poses** are available under **CC BY 4.0** for direct Vina reproduction at:  
**https://github.com/void0labs/osa-murligase-screen**

![Open-Science Dual MurC/MurD Screen Summary](https://raw.githubusercontent.com/void0labs/osa-murligase-screen/main/assets/mur_screen_summary.png)

---

### 1. Structural Finding Directly Relevant to `#114`: `6X9N` / `6X9F` Remediation

Before screening, mandatory redocking controls on raw chain A of `6X9N` (`AZ5595`) and `6X9F` (`AZ8074`) failed `< 1.5 Å` redocking (`3.071 Å` and `8.243 Å`). Root-cause inspection confirmed two pitfalls in these structures:

1. **Missing C-terminal Domain 3 (`REMARK 465` = 162 unmodeled residues):** Both `6X9N` (res 15–318) and `6X9F` (res 8–311) leave the ribose/solvent side of the ATP pocket unenclosed (`7/30` atoms of `UYD` and `7/26` of `UXP` have ≤2 protein contacts within 4.5 Å, vs `1/27` for `ADP` in full-length `7TI7`).
2. **`AZ8074` (`UXP`) tautomer inversion:** Both RCSB CCD SMILES and RDKit `TautomerEnumerator().Canonicalize()` assign the `2H`-pyrazolopyrimidine tautomer, flipping the hinge donor/acceptor motif against `THR182.O` and `TYR239.OH` (`8.243 Å`).

**Remediation:** Grafting Domain 3 (`res 319–480`) from AlphaFold full-length *P. aeruginosa* MurC (`AF-Q9HW02-F1`) onto the conserved Domain 2 core (`0.210 Å` / `0.197 Å` Cα RMSD), rotating `CYS226`/`CYS219` thiol H away from the hinge donor, retaining conserved crystallographic waters (`HOH A 649/659`), applying `1H`-pyrazolopyrimidine tautomerization, and including full-length MurC crystals (`1P3D`, `2F00`) **passed 3 of 4 redocking controls (`< 1.5 Å`)**:

- **Redocking (`AutoDock Vina exh=16`, 3 seeds, pure 2D SMILES):**
  - `1P3D` (*H. influenzae* full-length holo MurC + `UMA` + `2×Mn2+`, native `ANP`): **`0.993 Å`** (`-11.52 ± 0.01 kcal/mol`) — **PASS**
  - `7TI7` (*A. baumannii* full-length holo MurD + `KCX198` + `Mg2+`, native `ADP`): **`1.253 Å`** (`-9.84 ± 0.02 kcal/mol`) — **PASS**
  - `6X9N_MurC_Pa_Full` (Domain-3 completed + `CYS226-H` + `HOH 649/659`, `AZ5595`): **`1.464 Å`** (`-8.69 ± 0.01 kcal/mol`) — **PASS** *(was `3.071 Å`)*
  - `6X9F_MurC_Pa_Full` (`AZ8074` `1H`-tautomer): improved from `8.243 Å` → **`1.983 Å`** (`1.559 Å` on ring conformer #3) — **still above the `1.5 Å` gate**
- **1,002-Compound Enrichment (`2` MurC actives `AZ5595` + `AZ8074_1H` vs. `1,000` random public compounds; clean `MW 250–500` subset `n = 186`, `EF1% = 0.0×`):**
  - Strong: `7SY9` (*P. aeruginosa* MurD: **`0.9891`**, `EF5% = 20.7×`), `2F00` (*E. coli* MurC: **`0.9783`**, `EF5% = 20.7×`), `6X9F_Full` (`0.8913`, all-1,002 `0.9100`).
  - Weaker (disclosed transparently): `1P3D` (`0.7880`), `6X9N_Full` (`0.7364`, `EF5% = 0.0×`), `4UAG` (`0.6766`), and `7TI7` MurD (`0.5707` on these 2 MurC actives); human `1HCK` CDK2 also scored `0.8995`, reflecting shared ATP-pocket character.

---

### 2. Purchasable Dual MurC/MurD Candidates for Biochemical Assay

All candidates below pass **`PAINS = 0`**, **`Brenk = 0`**, **`NIH = 0`**, non-steroidal / non-ketal filtering, **`VEND:YES`** (`PubChem Chemical Vendors`), **`0` bacterial MurC/MurD papers** on EuropePMC, and **exact 3-seed AutoDock Vina `exh=16` across all 12 pockets**.

**Important caveats:**
- `ΔSel_max = Worst_Human − 0.5×(Best_MurC + Best_MurD)` is a **best-orthologue docking-score margin** (not calibrated experimental selectivity). `Best_MurD` is driven by holo **`7TI7`** across all hits; orthologue-mean margins are smaller (e.g., Empagliflozin `~0.0`), and small margins (`Cabotegravir +0.10`, `Omarigliptin +0.07`) sit within Vina scoring noise (`SD` up to `0.50–0.90 kcal/mol` on flexible ligands). For labs specifically prioritizing *P. aeruginosa* `6X9N` / `6X9F` + `7SY9` enzyme assays, the strongest dual-*Pae* scorers among the non-kinase leads are **Cabotegravir** (`-9.57 / -9.87 / -8.41 kcal/mol`), **Tofogliflozin** (`-9.08 / -10.44 / -7.86`), and **Empagliflozin** (`-9.15 / -10.72 / -7.61`).
- All ligands were docked in **neutral (uncharged)** states (basic amines — Sumatriptan, Nebivolol, Gosogliptin, Omarigliptin — should be re-checked at pH 7.4). **Nebivolol** was docked as an undefined stereoisomer (`UHFFFAOYSA`). Only **Omarigliptin** carries a primary amine (`eNTRy`); Gosogliptin has low `cLogP` / high `Fsp3` without a primary amine.

#### Priority Non-Kinase Leads (8 Clean Starting Candidates)

| Candidate (PubChem CID) | Regulatory Status | Known Primary Target | Best MurC | Best MurD (`7TI7`) | Worst Human | `ΔSel_max` | `ΔSel_kin` | `LE` | MW / cLogP / Fsp3 |
|---|---|---|---:|---:|---|---:|---:|---:|---|
| **Empagliflozin** (`11949646`) | US FDA / EU / JP | SGLT2 (non-kinase β-C-glucoside) | **`-10.72`** | **`-10.47`** | `-9.19` (`3LN1`) | **`+1.40`** | **`+1.43`** | `0.34` | `451 / 1.61 / 0.48` |
| **Sumatriptan** (`5358`) | US FDA off-patent generic | 5-HT1B/1D *(check pH 7.4)* | `-9.62` | `-8.80` | `-7.66` (`3LN1`) | **`+1.55`** | **`+2.13`** | **`0.46`** | `295 / 1.32 / 0.43` |
| **Gosogliptin** (`11516136`) | Russia approved *(not US FDA)* | DPP-4 (low cLogP, high Fsp3) | `-10.34` | `-8.66` | `-8.67` (`1HCK`) | **`+0.83`** | `+0.83` | `0.36` | `366 / 0.20 / 0.71` |
| **Picotamide** (`4814`) | Italy / EU approved *(not US FDA)* | TXA2 synthase/receptor | `-10.50` | `-9.34` | `-9.25` (`3NXU`) | **`+0.67`** | `+1.16` | `0.35` | `376 / 2.35 / 0.14` |
| **Nebivolol** (`71301`) | US FDA / EU | ADRB1 *(undefined stereo; pH 7.4)* | `-10.84` | `-9.55` | `-9.55` (`3NXU`) | **`+0.65`** | `+0.96` | `0.35` | `405 / 2.36 / 0.46` |
| **Scorzocreticin** (`10913129`) | Botanical natural product | None (natural isocoumarin) | `-10.13` | `-9.18` | `-9.17` (`3LN1`) | **`+0.48`** | `+0.67` | **`0.46`** | `286 / 2.56 / 0.19` |
| **Cabotegravir** (`54713659`) | US FDA / EU | HIV-1 integrase (Mg2+ chelator; *within noise*) | `-10.49` | `-10.42` | `-10.36` (`3NXU`) | `+0.10` | `+0.75` | `0.36` | `405 / 0.96 / 0.32` |
| **Omarigliptin** (`46209133`) | Japan approved *(not US FDA)* | DPP-4 (primary amine, eNTRy; *within noise*) | `-10.01` | `-8.94` | `-9.40` (`2SRC`) | `+0.07` | `+0.07` | `0.35` | `398 / 1.14 / 0.47` |

*(Reference MurC controls on the exact same 12-pocket panel: `AZ5595` scored `MurC -10.55`, `MurD -9.39`, `WorstHum -9.96`, `ΔSel_max = +0.00`; `AZ8074_1H` scored `MurC -9.63`, `MurD -8.99`, `WorstHum -10.06`, `ΔSel_max = -0.75`.)*

#### Optional ATP-Mimetic Chemical Starting Scaffolds *(Tool Compounds Only — Known Mammalian Kinase/PARP Targets)*

If the team is also interested in hinge-binding starting scaffolds for medicinal-chemistry SAR (not direct repurposing due to mammalian kinase/PARP activity), our finalist CSV includes **PubChem CID 6914568** (7-azaindole nicotinamide probe; `MurC -12.35`, `MurD -11.28`, `+2.22 kcal/mol` vs CDK2/SRC/EGFR), **Filgotinib** (EU/UK/JP-approved JAK1 inhibitor; `MurC -11.53`, `MurD -10.19`), **AT-7867** (AKT/p70S6K probe; `LE = 0.42`), and **Niraparib** (US FDA-approved PARP1/2 inhibitor; `LE = 0.42`).

---

### Suggested Next Step

If any lab in the consortium has recombinant *P. aeruginosa* / *E. coli* / *A. baumannii* **MurC** and **MurD** running in ADP-Glo or Malachite Green format, a **cell-free biochemical single-point screen at `50–100 µM`** of the **8 non-kinase leads above** — prioritizing **Empagliflozin**, **Sumatriptan**, **Gosogliptin**, **Picotamide**, **Scorzocreticin**, **Cabotegravir**, and **Omarigliptin** (plus stereochemically resolved **Nebivolol**) — would quickly test whether these docking hypotheses translate into enzyme inhibition. Because MurC and MurD are cytoplasmic targets in Gram-negative pathogens (where outer-membrane porin entry and MexAB-OprM efflux have historically limited whole-cell MICs), any biochemical hit achieving `IC50 < 25 µM` should be evaluated in whole cells alongside an outer-membrane permeabilizer (`PMBN`) or efflux-deficient mutant strains to separate target engagement from permeation/efflux. All 12 prepared receptor `.pdbqt` files (including Domain-3 grafted `6X9N`/`6X9F`), box coordinates, and all 4 cognate redocked control poses (`poses/controls/`) are in the repo for direct inspection on `#114`.
