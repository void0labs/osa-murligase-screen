# `v2.0` Self-Audit Erratum & Explicit-Water MD Follow-Up (`2026-12-25`)

> **Erratum Notice:** Computational dual-pocket predictions from our `v1.0` (`2026-12-21`) static docking screen for **Empagliflozin** (`CID 11949646`), **Nebivolol** (`CID 71301`), **CID 6914568**, and **Omarigliptin** (`CID 46209133`) are **withdrawn**. In follow-up `10.0 ns` explicit-water MD (`OpenMM 8.6.1`, `310 K`, `n = 1`) and `pH 7.4` protonation checks (`Dimorphite-DL`), the docked poses of `CID 6914568`, `Empagliflozin`, and `Nebivolol` failed a stability screen in at least one enzyme, and `Omarigliptin` lost docking selectivity at `pH 7.4`. **Gosogliptin** (`CID 11516136`) is marked **marginal / unresolved** (simulated only as its minor neutral species, drifting to `3.23 Å` by `10.0 ns` in `7TI7`), and the remaining 10 `v1.0` picks have **no MD evidence** (static docking only). All `v1.0` rows are preserved intact in [`data/mur_final_candidates_public.csv`](data/mur_final_candidates_public.csv) with additive `v2_status` columns for provenance.

---

## Why `v2.0` & What's New (`v1.0 → v2.0`)

- **Why we issued `v2.0`:** Static `AutoDock Vina` docking (`v1.0`) neglects explicit pocket hydration, thermal pose drift, stereoisomer variance, and physiological `pH 7.4` microspecies. Before any consortium lab acted on our `v1.0` shortlist, we ran an explicit-water MD and `pH 7.4` self-audit showing that three of four MD-tested `v1.0` dual picks failed pose stability, prompting this immediate withdrawal erratum.
- **What's new in `v2.0` (documentation, tabular data, and 3D structural files only — zero code files, `v1.0` preserved intact):**
  1. **Additive `v1.0` Retractions & Status Tiers:** Added `v2_status`, `v2_md_murc_5_10ns_rmsd_A`, `v2_md_murd_7TI7_5_10ns_rmsd_A`, and `v2_erratum_note` columns to [`data/mur_final_candidates_public.csv`](data/mur_final_candidates_public.csv) (`0` rows deleted).
  2. **Self-Contained Explicit-Water MD Audit & Starting Structures:** Deposited `OpenMM 8.6.1` `2.5 / 5.0 / 7.5 / 10.0 ns` RMSD checkpoint logs, velocity seed (`42`), exact pocket-shell residue ranges, and restraint atom counts in [`data/mur_v2_openmm_10ns_audit.json`](data/mur_v2_openmm_10ns_audit.json), alongside the exact **3 starting pocket-shell PDBs** ([`receptors/md_shell26_pdbs/`](receptors/md_shell26_pdbs/)), **16 explicit-H starting ligand `.sdf` files** preserving exact bond orders, stereochemistry, and formal charge ([`poses/md_ligands_sdf/`](poses/md_ligands_sdf/)), and a full **`SHA256SUMS.txt`** checksum manifest.
  3. **Archived `12.03M` Computational Hypotheses (Not Recommendations):** Deposited three catalog compounds from an expanded `12,026,923`-compound flexible re-sweep strictly as unvalidated computational hypotheses ([`data/mur_v2_12m_hypotheses.csv`](data/mur_v2_12m_hypotheses.csv), [`poses/v2_hypotheses/`](poses/v2_hypotheses/)), explicitly disclosing their docking-noise limits, pocket mismatches, and assay-artifact risks.
  4. **Assay-Interference Controls & `v2.1` Calibration Plan:** Documented mandatory biochemical counter-screens and the pending score-matched decoy negative-control + `OpenFF`/`GAFF2` calibration roadmap.

---

## 1. Summary of `v1.0` Withdrawals & Status Tiers

| Tier (`v2_status`) | `v1.0` Compound(s) | Status Basis |
|---|---|---|
| **`WITHDRAWN_MD_WASHOUT`** | **`CID 6914568`**, **`Empagliflozin`** (`11949646`), **`Nebivolol`** (`71301`) | Docked poses failed the `10.0 ns` (`310 K`) stability screen in at least one enzyme: `CID 6914568` drifted to `5.21 Å` (`max 6.32 Å`) in `6X9F` MurC; `Empagliflozin` drifted to `4.05 Å` (`max 4.62 Å`) in `6X9F` MurC (`2.91 Å` in `7TI7` MurD); `Nebivolol` dissociated completely from `7TI7` MurD (`16.67 Å`, `max 25.46 Å`) and had undefined stereochemistry. *(Note: MD drift under an unvalidated force field is evidence against the docked pose, not proof that a compound cannot bind.)* |
| **`WITHDRAWN_PH74_SELECTIVITY`** | **`Omarigliptin`** (`46209133`) | Not MD-tested. Its `v1.0` neutral margin (`+0.07 kcal/mol`) was within Vina noise, and `pH 7.4` `[NH3+]` protonation (`Dimorphite-DL`) gave negative human off-target margins (`ΔSel_worst = -0.14` to `-1.11 kcal/mol`). |
| **`MARGINAL_UNRESOLVED_NEUTRAL_ONLY`** | **`Gosogliptin`** (`11516136`) | Held in `6X9F` MurC (`1.64 Å`), but in `7TI7` MurD averaged `2.33 Å` (`5–10 ns`) and drifted to **`3.23 Å`** at `10.0 ns` (`max 3.72 Å`, exceeding the `AZ5595` control max of `2.13 Å`). Furthermore, it was simulated only as its **minor neutral microspecies**; the dominant `pH 7.4` `+1` pyrrolidinium cation has not yet been simulated. Approved clinically only in Russia (stocked as a research reagent by ~40 chemical vendors, e.g., MCE, TargetMol, Ambeed); poor Gram-negative whole-cell accumulation expected. |
| **`UNTESTED_STATIC_ONLY`** | `Sumatriptan`, `Picotamide`, `Scorzocreticin`, `Cabotegravir`, `Tofogliflozin`, `Didesmethyl cariprazine`, `Filgotinib`, `Niraparib`, `AT-7867`, `CID 135566415` | Not tested in explicit-water MD; treat as unvalidated `v1.0` static AutoDock Vina docking only. |
| **`CONTROL_HELD_MD`** | `AZ5595` (`6X9N_Full`), `AZ8074_1H` (`6X9F_Full`) | Cognate MurC crystal controls stayed bound (`1.73 Å`, `max 2.13 Å` and `1.81 Å`, `max 3.11 Å`, `n = 1`), showing the setup can retain known binders; consistent with (not proof of) the `#114` Domain-3 graft and `1H` tautomer inside a restrained shell. |

---

## 2. Explicit-Water MD Protocol, Limitations & `2.5–10.0 ns` Checkpoint Logs

All 16 simulations ran in **`OpenMM 8.6.1`** (CUDA mixed precision, velocity initialization seed `42`, `LangevinMiddleIntegrator` at `310.0 K`, `1.0 ps⁻¹` friction, `2.0 fs` timestep, `HMass = 1.5 amu`, constrained `HBonds` and ligand `X-H` bonds, `MonteCarloBarostat` at `1.0 bar` every `25` steps, PME electrostatics with `0.9 nm` cutoff). Equilibration comprised `2,000`-step energy minimization followed by `5 ps` at `100 K` (`1 fs`), `5 ps` at `310 K` (`1 fs`), and `100 ps` at `310 K` (`2 fs`) under `400 kJ/mol/nm²` positional restraints on protein `Cα`, `Mg²⁺`, and ligand heavy atoms, prior to `10.0 ns` NPT production (`100` frames at `0.1 ns` intervals; RMSD measured vs the post-equilibration `t = 0 ns` frame after inner-pocket `Cα < 22.5 Å` Kabsch alignment, averaged over `5.0–10.0 ns`). Exact starting shell PDBs ([`receptors/md_shell26_pdbs/`](receptors/md_shell26_pdbs/)), explicit-H ligand starting `.sdf` structures ([`poses/md_ligands_sdf/`](poses/md_ligands_sdf/)), residue lists, restraint atom counts, and checkpoint logs are archived in [`data/mur_v2_openmm_10ns_audit.json`](data/mur_v2_openmm_10ns_audit.json) (raw `.dcd`/`.xtc` coordinate trajectories are not stored).

### Critical Methodological Limitations

1. **Unvalidated Hybrid Ligand Force Field (`AMBER ff14SB` + `RDKit MMFF94` / Element-LJ):** Protein and water used `AMBER ff14SB` (`amber14-all.xml`, `Modeller.addHydrogens(pH=7.4)`) and `TIP3P-FB` (`amber14/tip3pfb.xml`, `0.70 nm` padding, `0.15 M NaCl`, retaining crystal waters within `16 Å` that sit `>= 2.2 Å` from docked ligand heavy atoms), whereas ligands used `RDKit MMFF94` partial charges (normalized to integer formal charge) and harmonic internal bond (`150,000–200,000 kJ/mol/nm²`), angle (`250–350 kJ/mol/rad²`), and ring/double-bond planarity (`3.5–12.0 kJ/mol`) terms with element-level `GAFF`-scale Lennard-Jones parameters (`ELEM_LJ`, `1–4` scaling `0.8333` electrostatic / `0.5` LJ) — **not** `OpenFF` or `GAFF2/AM1-BCC`.
2. **Restrained `26.0 Å` Pocket Shell & Uncapped Termini:** Receptors were truncated to a `26.0 Å` shell around the Vina box center (`304–347` of `431–447` residues; inner `Cα < 22.5 Å` + ligand unrestrained; outer rim `Cα >= 22.5 Å` + `Mg²⁺` restrained at `120 kJ/mol/nm²`). Truncation cuts were terminated with planar `OXT` + `TER` (**uncapped zwitterionic termini at shell cuts rather than ACE/NME caps**). Because the restrained shell freezes Mur-ligase inter-domain hinge motion, **pose survival at `n = 1` (`10 ns`) is weak evidence, while drift/dissociation is evidence against the docked pose (not proof against binding)**.
3. **Cross-System Asymmetry (`6X9N`/`6X9F` vs `7TI7`) & `KCX198 → LYS198` Charge Inversion:** `6X9N_MurC_Pa_Full` and `6X9F_MurC_Pa_Full` contain **`0` metal ions (`MG = 0`)**, whereas `7TI7_MurD_Ab` retains **`1` crystallographic `Mg²⁺` (`MG = 1`)** and had carbamylated lysine `KCX198` (`-1` carbamate) stripped to standard `LYS198` (protonated to `+1` ammonium at `pH 7.4` next to the harmonically restrained `+2` `Mg²⁺`). Because the two MD systems differ in metal content and local active-site charge, "dual stability" partly reflects system-setup differences rather than pure binding equivalence.
4. **Post-Hoc / Uncalibrated Retention Threshold & Missing Score-Matched Decoy Control:** The `<= 2.5 Å` `5–10 ns` heuristic was not pre-calibrated against score-matched (`-10` to `-11 kcal/mol`, `N_heavy = 29–31`) decoys; until that negative-control pass rate is measured, pose retention carries unmeasured discriminating power. `Gosogliptin` (`2.33 Å` mean, `3.23 Å` at `10 ns`, `max 3.72 Å`) exceeds the `AZ5595` control max (`2.13 Å`) and is therefore labeled **marginal / unresolved** rather than held.
5. **AutoDock Vina Lacks Coulomb Electrostatics & Selection Bias:** Protonation checks (`Dimorphite-DL 2.1`) change Vina scores strictly through donor/acceptor atom typing rather than physical salt bridges. Size-matched `N = 64` background Z-scores were deliberately dropped because selecting top hits from `12.03M` compounds and taking the best of `3–4` orthologue pockets introduces severe winner's-curse inflation.

### Complete `10.0 ns` RMSD Checkpoint Table (`OpenMM 8.6.1`, `n = 1`, Seed `42`)

| Cohort | Compound | Stereo & Protonation State Simulated | Pocket (`Shell Res`, `MG`, `Atoms`) | `2.5 / 5.0 / 7.5 / 10.0 ns` Lig RMSD (`Å`) | `5–10 ns` Mean (Max) | Classification |
|---|---|---|---|---|---:|---|
| Control | `AZ5595` | `(R)` crystal stereo, neutral (`0`) | `6X9N_Full` (`304/447`, `MG=0`, `44,589`) | `1.85 / 1.24 / 2.00 / 2.09` | `1.73 Å` (`2.13 Å`) | Control held |
| Control | `AZ8074_1H` | `(S)` `1H`-tautomer, neutral (`0`) | `6X9F_Full` (`322/447`, `MG=0`, `38,599`) | `1.19 / 1.23 / 1.26 / 2.86` | `1.81 Å` (`3.11 Å`) | Control held |
| `v1.0` | `CID 6914568` | achiral, neutral (`0`, minor amine state) | `6X9F_Full` (`322/447`, `MG=0`, `38,606`) | `4.54 / 4.62 / 4.61 / 6.04` | **`5.21 Å`** (`6.32 Å`) | **Failed stability screen** |
| `v1.0` | `CID 6914568` | achiral, neutral (`0`, minor amine state) | `7TI7_Ab` (`347/431`, `MG=1`, `37,468`) | `2.05 / 2.21 / 1.83 / 2.09` | `2.39 Å` (`2.69 Å`) | Single-pocket only |
| `v1.0` | `Empagliflozin` | clinical stereo, neutral (`0`) | `6X9F_Full` (`322/447`, `MG=0`, `38,603`) | `4.33 / 4.23 / 4.12 / 4.03` | **`4.05 Å`** (`4.62 Å`) | **Failed stability screen** |
| `v1.0` | `Empagliflozin` | clinical stereo, neutral (`0`) | `7TI7_Ab` (`347/431`, `MG=1`, `37,675`) | `2.82 / 2.97 / 2.77 / 3.13` | `2.91 Å` (`3.63 Å`) | Marginal drift |
| `v1.0` | `Nebivolol` | undefined stereo, neutral (`0`, minor amine) | `6X9F_Full` (`322/447`, `MG=0`, `38,608`) | `1.34 / 1.04 / 1.42 / 1.32` | `1.35 Å` (`1.65 Å`) | Single-pocket only |
| `v1.0` | `Nebivolol` | undefined stereo, neutral (`0`, minor amine) | `7TI7_Ab` (`347/431`, `MG=1`, `37,341`) | `7.21 / 9.68 / 21.76 / 21.48` | **`16.67 Å`** (`25.46 Å`) | **Dissociated** |
| `v1.0` | `Gosogliptin` | `(S,S)` clinical stereo, **minor neutral (`0`)** | `6X9F_Full` (`322/447`, `MG=0`, `38,607`) | `1.84 / 1.66 / 1.78 / 1.67` | `1.64 Å` (`2.08 Å`) | Minor neutral state only |
| `v1.0` | `Gosogliptin` | `(S,S)` clinical stereo, **minor neutral (`0`)** | `7TI7_Ab` (`347/431`, `MG=1`, `37,820`) | `1.93 / 2.22 / 2.25 / 3.23` | `2.33 Å` (`3.72 Å`) | **Marginal / unresolved** (`3.23 Å` @ `10 ns`) |
| `v2.0` Hyp | `CID 146083681` | **`(R)`-enantiomer** (`GJULWVSJSA-N`), neutral (`0`) | `6X9F_Full` (`322/447`, `MG=0`, `38,595`) | `1.86 / 1.83 / 1.93 / 1.98` | `2.06 Å` (`2.55 Å`) | Held (`n=1`, uncalibrated) |
| `v2.0` Hyp | `CID 146083681` | **`(R)`-enantiomer** (`GJULWVSJSA-N`), neutral (`0`) | `7TI7_Ab` (`347/431`, `MG=1`, `37,421`) | `1.18 / 1.21 / 1.85 / 2.01` | `1.64 Å` (`2.18 Å`) | Held (`n=1`, uncalibrated) |
| `v2.0` Hyp | `CID 56743323` | achiral, neutral (`0`, dominant) | `6X9F_Full` (`322/447`, `MG=0`, `38,593`) | `1.44 / 1.35 / 1.12 / 1.19` | `1.25 Å` (`1.82 Å`) | Held (`n=1`, separate system) |
| `v2.0` Hyp | `CID 56743323` | achiral, neutral (`0`, dominant) | `7TI7_Ab` (`347/431`, `MG=1`, `36,999`) | `1.10 / 1.02 / 1.10 / 1.21` | `1.25 Å` (`1.96 Å`) | Held (`n=1`, separate system) |
| `v2.0` Hyp | `CID 170984759` | achiral, neutral (`0`) | `6X9F_Full` (`322/447`, `MG=0`, `38,598`) | `1.86 / 1.27 / 1.12 / 2.17` | `1.67 Å` (`2.63 Å`) | Held (`n=1`, high artifact risk) |
| `v2.0` Hyp | `CID 170984759` | achiral, neutral (`0`) | `7TI7_Ab` (`347/431`, `MG=1`, `37,340`) | `1.50 / 1.99 / 1.37 / 1.38` | `1.54 Å` (`2.24 Å`) | Held (`n=1`, high artifact risk) |

---

## 3. Archived Computational Hypotheses from `12.03M` Flexible Re-Sweep *(Not Recommended for Testing)*

From a flexible re-sweep of `12,026,923` clean PubChem3D compounds (`PAINS = 0`, `Brenk = 0`) re-scored by 3-seed CPU `AutoDock Vina v1.2 (exh=16)` across all 12 pockets (excluding 2-aminothiazole `CID 179378314`, minor pyrazole-`NH` tautomer `CID 171133814`, and 5-ring biaryl anilide `CID 7532613`), three catalog compounds did not dissociate in `10.0 ns` MD. All three rely on `7TI7` for their headline MurD score (`-11.63` to `-12.36` vs `-7.75` to `-9.17` on `7SY9`/`4UAG`, where `v1.0` MurC-active enrichment was `0.571`).

**Applying a uniform docking-noise bar:** Fresh 2D re-embedding shifted `CID 146083681`'s `ΔSel_worst` from `+1.27` down to **`+0.73` `(R)`** and **`+0.33` `(S)`**, and `N2-H+` protonation dropped `CID 56743323` from `+2.08` down to **`+0.63`**. Both `ΔSel_worst` margins sit within Vina conformer/protonation noise; only `CID 170984759` (`+1.72` neutral / `+1.89` `+1`) clearly exceeds that noise floor, and it carries the highest aggregation and kinase-hinge risk.

Archived in [`data/mur_v2_12m_hypotheses.csv`](data/mur_v2_12m_hypotheses.csv) and [`poses/v2_hypotheses/`](poses/v2_hypotheses/) (`md_starting_poses_pc3d/` holds the 6 exact MD input poses; `reembed_2d_7bact/` holds 28 fresh 2D re-embed poses):

| Hypothesis | Listed PubChem Supplier | MurC (`6X9N / 6X9F / 1P3D / 2F00`) | MurD (`7TI7 / 7SY9 / 4UAG`) | Human Off-Targets (`1HCK / 2SRC / 6LUD / 3NXU / 3LN1`) | Key Sensitivities & Liability Flags |
|---|---|---|---|---|---|
| **`CID 146083681`** (`MW 396.5`, `cLogP 3.05`) | Enamine *(typically racemic; verify stereo/stock)* | `-11.31 / -12.48 / -13.10 / -11.21` | `-12.36 / -9.17 / -8.76` | `-9.61 / -10.29 / -9.22 / -11.46 / -7.38` | Rigid 9,10-ethanoanthracene cage. Only `(R)` was run in MD; `(S)` not simulated. Fresh 2D re-embed drops `ΔSel_worst` to `+0.73 (R)` / `+0.33 (S)` (within docking noise). |
| **`CID 56743323`** (`MW 399.5`, `cLogP 2.68`) | ChemBridge *(verify stock/purity)* | `-9.84 / -10.60 / -13.49 / -10.84` | `-11.88 / -8.40 / -8.07` | `-9.48 / -10.61 / -8.65 / -10.51 / -9.77` | **Zero selectivity signal in the MD pocket:** Headline `-13.49` is in `1P3D` (`2×Mn²⁺ + UMA`, `1.47 Å` from `ANP` vs `24.31 Å` from `UMA`), which was not simulated; in `6X9F` (where MD ran), `CID 56743323` (`-10.60`) has **zero selectivity over human `2SRC` (`-10.61`) and `3NXU` (`-10.51`)**. Minority `N2-H+` drops `ΔSel_worst` to `+0.63` (`ΔSel_kin +0.71`). |
| **`CID 170984759`** (`MW 410.5`, `cLogP 4.00`) | Debye Scientific Co., Ltd *(single vendor)* | `-9.91 / -12.56 / -13.33 / -10.15` | `-11.63 / -8.26 / -7.75` | `-10.15 / -10.01 / -8.53 / -10.76 / -7.64` | **Highest assay-artifact risk:** Flat indole-indazole-pyridazine (`3` NH donors, `cLogP 4.00`, `1HCK -10.15`, `2SRC -10.01`); kinase-hinge and colloidal aggregation risk. |

---

## 4. Mandatory Assay-Interference Controls & `v2.1` Calibration Roadmap

If any group evaluates ATP-site computational hypotheses biochemically (`ADP-Glo` or `Malachite Green`):
1. **No-Enzyme ADP-Glo / Firefly-Luciferase Counter-Screen:** Compound + fixed `ADP/ATP` mix without Mur ligase to eliminate luciferase/detection interference.
2. **Detergent Aggregation & Hill-Slope Check:** Test `± 0.01% Triton X-100` (and `Tween-20`, after checking compatibility with the Malachite Green reagent and `620 nm` turbidity/absorbance).
3. **ATP-Site Specificity & Score-Matched Negative Controls:** Counter-screen an unrelated ATP-consuming enzyme and include size-matched (`N_heavy ~ 30`) negative controls.

**`v2.1` calibration roadmap:** (i) Run score-matched (`-10` to `-11 kcal/mol`, `N_heavy = 29–31`) decoys in both `6X9F` and `7TI7` + `pH 7.4` `+1` `Gosogliptin` (in duplicate); (ii) replace `MMFF94/element-LJ` with `OpenFF` or `GAFF2/AM1-BCC`, cap shell termini (`ACE/NME`), and parameterize `KCX198` carbamate properly; (iii) run `1P3D + ANP` (`2×Mn²⁺`) and replicate MD seeds on borderline runs.
