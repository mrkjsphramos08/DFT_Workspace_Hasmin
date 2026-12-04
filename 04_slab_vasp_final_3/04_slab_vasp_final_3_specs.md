# VASP Run Specifications: `04_slab_vasp_final_3`

## 1. Convergence & Run Status

- **Ionic Relaxation:** CONVERGED (286 / 100 steps)
- **Final Electronic SCF:** CONVERGED (16 SCF steps)
- **External Pressure:** `-8.01` kB
- **MPI Cores / Wall Time:** `N/A` cores | 74975.1 s (20.83 hr)

## 2. Energies & Electronic Structure

| Metric | eV | Rydberg (Ry) |
|---|---|---|
| **Final `energy(sigma->0)`** | `-413.990908` eV (`-5.749874` eV/atom) | `-30.427771` Ry (`-0.422608` Ry/atom) |
| **Final `TOTEN` (free energy)** | `-413.990908` eV | `-30.427771` Ry |
| **Step 1 `energy(sigma->0)`** | `6396.869342` eV (`Delta E = -6810.860250` eV) | `470.161225` Ry (`Delta E = -500.588995` Ry) |
| **Fermi Energy (`E-fermi`)** | `-1.7193` eV | `-0.12637` Ry |
| **Valence Electrons / Bands** | `NELECT = 540.0` | `NBANDS = 335` |
| **Bandgap (`EIGENVAL`)** | **`0.7626` eV** (VBM `-2.0964`, CBM `-1.3338`) | **`0.05605` Ry** |
| **Spin-Resolved Gaps (`EIGENVAL`)** | Up: `0.7626` eV (Direct) / Down: `1.5967` eV (Indirect (k3 -> k6)) | Up: `0.05605` Ry / Down: `0.11735` Ry |


## 3. Structure & Cell Geometry

- **Source File:** `CONTCAR` (`LiCoO2 (104) candidate; verify terminati`)
- **Formula & Atoms:** `Li18Co18O36` (72 atoms — Li: 18, Co: 18, O: 36)
- **Selective Dynamics:** Enabled (`24` mobile `T`, `48` frozen `F`)
- **Lattice Lengths:** `a = 8.436927` A | `b = 11.324456` A | `c = 22.135645` A
- **Lattice Angles:** `alpha = 90.00` deg | `beta = 90.00` deg | `gamma = 90.00` deg
- **Cell Volume:** `2114.9196` A^3 (`29.3739` A^3/atom)
- **In-Plane Area (`|a x b|`):** `95.5436` A^2
- **Slab & Vacuum Thickness:** Slab = `4.324` A | Vacuum = `17.812` A
- **Net Dipole Moment:** `[+0.0000, +0.0000, +0.1842]` e*A (correction = `+0.001453` eV / `+0.000107` Ry)

## 4. Structural & Interatomic Deviation (`POSCAR` -> `CONTCAR`)

| Displacement Metric | Result |
|---|---|
| **Max Atomic Displacement** | `0.03601` A (`Co1 (atom #19)`) |
| **Mobile Atoms (`T`) Displacement** | RMS = `0.02355` A \| Mean = `0.01944` A |
| **All Atoms Displacement** | RMS = `0.01360` A \| Mean = `0.00648` A |
| **In-Plane vs. Out-of-Plane (`T`)** | Max `d_xy = 0.01497` A (RMS `0.01135` A) \| Max `\|d_z\| = 0.03279` A (RMS `0.02064` A) |
| **By Species (`T`)** | `Li`: max `0.0290` A, RMS `0.0290` A \| `Co`: max `0.0360` A, RMS `0.0360` A \| `O`: max `0.0067` A, RMS `0.0064` A |
| **Cell Parameter Change** | `da = +0.00000` A \| `db = +0.00000` A \| `dc = +0.00000` A \| `dV = +0.0000` A^3 (`+0.00%`) |


### 4a. Nearest-Neighbor Bond Deviations (involving moving (`T`) layers)

| Pair | Bonds | `POSCAR` Mean (A) | `CONTCAR` Mean (A) | `CONTCAR` Range (A) | Mean `Δd` (A) | RMS `Δd` (A) | Max `Δd` (A) | `% Change` |
|---|---|---|---|---|---|---|---|---|
| **Li-Li** | 18 | `2.7883` | `2.8050` | `2.8014–2.8123` | `+0.01667` | `0.02042` | `+0.02501` (`Li1-Li7`) | `+0.60%` |
| **Li-Co** | 36 | `2.8725` | `2.8647` | `2.7445–2.9195` | `-0.00785` | `0.01880` | `-0.03106` (`Li7-Co1`) | `-0.27%` |
| **Li-O** | 36 | `2.1177` | `2.1214` | `2.0623–2.2609` | `+0.00365` | `0.01054` | `+0.02338` (`Li2-O24`) | `+0.17%` |
| **Co-Co** | 18 | `2.8781` | `2.8671` | `2.8123–2.8945` | `-0.01102` | `0.01349` | `-0.01652` (`Co6-Co9`) | `-0.38%` |
| **Co-O** | 36 | `1.9473` | `1.9423` | `1.8911–2.0203` | `-0.00506` | `0.01336` | `-0.03197` (`Co2-O14`) | `-0.26%` |
| **O-O** | 54 | `2.7884` | `2.7897` | `2.6006–2.9352` | `+0.00130` | `0.00313` | `+0.00525` (`O3-O17`) | `+0.05%` |


### 4b. Moving Surface Atomic Planes (`T`) Breakdown (Top to Bottom)

| Plane | Composition | Mean `z` (A) | Mean `Δz` (A) | RMS `Δr` (A) | Max `Δr` (A) |
|---|---|---|---|---|---|
| Plane 1 | `O12Co6Li6` (24 atoms) | `4.151` | `-0.00108` | `0.02355` | `0.03601` |


### 4c. Individual Moving Atoms (`T`) Displacements

| Atom | `Δx` (A) | `Δy` (A) | `Δz` (A) | Total `Δr` (A) |
|---|---|---|---|---|
| `O1` (#37) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `O2` (#38) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `O3` (#39) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `O4` (#40) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `O5` (#41) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `O6` (#42) | `-0.00000` | `-0.00581` | `+0.00343` | `0.00675` |
| `Co1` (#19) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Co2` (#20) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Co3` (#21) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Co4` (#22) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Co5` (#23) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Co6` (#24) | `-0.00000` | `-0.01487` | `-0.03279` | `0.03601` |
| `Li1` (#1) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `Li2` (#2) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `Li3` (#3) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `Li4` (#4) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `Li5` (#5) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `Li6` (#6) | `-0.00000` | `-0.01497` | `+0.02483` | `0.02899` |
| `O7` (#43) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |
| `O8` (#44) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |
| `O9` (#45) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |
| `O10` (#46) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |
| `O11` (#47) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |
| `O12` (#48) | `-0.00000` | `-0.00600` | `+0.00022` | `0.00601` |


## 5. Magnetism, DFT+U & Charge Analysis

- **Total Cell Magnetization:** `24.0000` mu_B
- **Hubbard DFT+U Mapping:** `Co`: `U_eff = 3.20` eV (`U=3.20`, `J=0.00`, `l=2`)

## 6. K-Points & Pseudopotentials

- **KPOINTS:** Gamma | Mesh: 4 3 1 | Shift: 0 0 0 (Irreducible `NKPTS` = `6`)
- **POTCAR (`TITEL`):** `PAW_PBE Li_sv 10Sep2004`, `PAW_PBE Co_pv 23Apr2009`, `PAW_PBE O 08Apr2002`

## 7. Key DFT / INCAR Parameters

| Tag | Value |
|---|---|
| `ALGO` | `Normal` |
| `EDIFF` | `1E-6` |
| `EDIFFG` | `-0.01` |
| `ENCUT` | `550 eV (40.42 Ry)` |
| `GGA` | `PE` |
| `IBRION` | `1` |
| `ICHARG` | `2` |
| `IDIPOL` | `3` |
| `ISIF` | `2` |
| `ISMEAR` | `0` |
| `ISPIN` | `2` |
| `ISTART` | `0` |
| `IVDW` | `12` |
| `KPAR` | `2` |
| `LASPH` | `.TRUE.` |
| `LDAU` | `.TRUE.` |
| `LDAUJ` | `0 0 0` |
| `LDAUL` | `-1 2 -1` |
| `LDAUTYPE` | `2` |
| `LDAUU` | `0 3.2 0` |
| `LDIPOL` | `F` |
| `LMAXMIX` | `4` |
| `LORBIT` | `0` |
| `LREAL` | `.FALSE.` |
| `MAGMOM` | `18*0.0 18*1.0 36*0.0` |
| `NCORE` | `4` |
| `NELM` | `500` |
| `NSW` | `100` |
| `POTIM` | `0.1` |
| `PREC` | `Accurate` |
| `SIGMA` | `0.1` |
| `SYSTEM` | `LiCoO2_104_slab_3x2_PBE_U3.2_D3` |

