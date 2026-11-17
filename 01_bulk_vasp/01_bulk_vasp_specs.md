# VASP Run Specifications: `01_bulk_vasp`

## 1. Convergence & Run Status

- **Ionic Relaxation:** CONVERGED (79 / 100 steps)
- **Final Electronic SCF:** CONVERGED (7 SCF steps)
- **External Pressure:** `0.56` kB
- **MPI Cores / Wall Time:** `N/A` cores | 790.5 s (0.22 hr)

## 2. Energies & Electronic Structure

| Metric | eV | Rydberg (Ry) |
|---|---|---|
| **Final `energy(sigma->0)`** | `-71.327748` eV (`-5.943979` eV/atom) | `-5.242493` Ry (`-0.436874` Ry/atom) |
| **Final `TOTEN` (free energy)** | `-71.327748` eV | `-5.242493` Ry |
| **Step 1 `energy(sigma->0)`** | `1259.659886` eV (`Delta E = -1330.987634` eV) | `92.583294` Ry (`Delta E = -97.825787` Ry) |
| **Fermi Energy (`E-fermi`)** | `5.6125` eV | `0.41251` Ry |
| **Valence Electrons / Bands** | `NELECT = 90.0` | `NBANDS = 60` |
| **Bandgap (`EIGENVAL`)** | **`2.2866` eV** (VBM `4.9848`, CBM `7.2714`) | **`0.16806` Ry** |
| **Spin-Resolved Gaps (`EIGENVAL`)** | Up: `2.2866` eV (Indirect (k23 -> k4)) / Down: `2.2866` eV (Indirect (k23 -> k4)) | Up: `0.16806` Ry / Down: `0.16806` Ry |


## 3. Structure & Cell Geometry

- **Source File:** `CONTCAR` (`LiCoO2 bulk 12 atoms - exact QE geometry`)
- **Formula & Atoms:** `Li3Co3O6` (12 atoms — Li: 3, Co: 3, O: 6)
- **Selective Dynamics:** Disabled (all atoms free)
- **Lattice Lengths:** `a = 2.810462` A | `b = 2.810462` A | `c = 13.977850` A
- **Lattice Angles:** `alpha = 90.00` deg | `beta = 90.00` deg | `gamma = 120.00` deg
- **Cell Volume:** `95.6151` A^3 (`7.9679` A^3/atom)
- **In-Plane Area (`|a x b|`):** `6.8405` A^2

## 4. Structural & Interatomic Deviation (`POSCAR` -> `CONTCAR`)

| Displacement Metric | Result |
|---|---|
| **Max Atomic Displacement** | `0.00585` A (`O1 (atom #7)`) |
| **All Atoms Displacement** | RMS = `0.00414` A \| Mean = `0.00293` A |
| **By Species (`T`)** | `Li`: max `0.0000` A, RMS `0.0000` A \| `Co`: max `0.0000` A, RMS `0.0000` A \| `O`: max `0.0059` A, RMS `0.0059` A |
| **Cell Parameter Change** | `da = -0.01071` A \| `db = -0.01071` A \| `dc = -0.04882` A \| `dV = -1.0664` A^3 (`-1.10%`) |


### 4a. Nearest-Neighbor Bond Deviations (all 1st-shell pairs)

| Pair | Bonds | `POSCAR` Mean (A) | `CONTCAR` Mean (A) | `CONTCAR` Range (A) | Mean `Δd` (A) | RMS `Δd` (A) | Max `Δd` (A) | `% Change` |
|---|---|---|---|---|---|---|---|---|
| **Li-Li** | 9 | `2.8212` | `2.8105` | `2.8105–2.8105` | `-0.01071` | `0.01071` | `-0.01071` (`Li1-Li1`) | `-0.38%` |
| **Li-Co** | 18 | `2.8492` | `2.8390` | `2.8390–2.8390` | `-0.01021` | `0.01021` | `-0.01021` (`Li2-Co1`) | `-0.36%` |
| **Li-O** | 18 | `2.0867` | `2.0754` | `2.0754–2.0754` | `-0.01132` | `0.01132` | `-0.01132` (`Li1-O5`) | `-0.54%` |
| **Co-Co** | 9 | `2.8212` | `2.8105` | `2.8105–2.8105` | `-0.01071` | `0.01071` | `-0.01071` (`Co1-Co1`) | `-0.38%` |
| **Co-O** | 18 | `1.9290` | `1.9250` | `1.9250–1.9250` | `-0.00401` | `0.00401` | `-0.00401` (`Co1-O2`) | `-0.21%` |
| **O-O** | 27 | `2.7579` | `2.7507` | `2.6312–2.8105` | `-0.00723` | `0.00874` | `-0.01071` (`O1-O1`) | `-0.26%` |


## 5. Magnetism, DFT+U & Charge Analysis

- **Total Cell Magnetization:** `0.0000` mu_B
- **Hubbard DFT+U Mapping:** `Co`: `U_eff = 3.20` eV (`U=3.20`, `J=0.00`, `l=2`)

## 6. K-Points & Pseudopotentials

- **KPOINTS:** Gamma | Mesh: 12 12 4 | Shift: 0 0 0 (Irreducible `NKPTS` = `69`)
- **POTCAR (`TITEL`):** `PAW_PBE Li_sv 10Sep2004`, `PAW_PBE Co_pv 23Apr2009`, `PAW_PBE O 08Apr2002`

## 7. Key DFT / INCAR Parameters

| Tag | Value |
|---|---|
| `ALGO` | `Normal` |
| `EDIFF` | `1E-6` |
| `EDIFFG` | `-0.0103` |
| `ENCUT` | `550 eV (40.42 Ry)` |
| `GGA` | `PE` |
| `IBRION` | `2` |
| `ICHARG` | `2` |
| `IDIPOL` | `0` |
| `ISIF` | `3` |
| `ISMEAR` | `0` |
| `ISPIN` | `2` |
| `ISTART` | `0` |
| `IVDW` | `11` |
| `KPAR` | `4` |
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
| `MAGMOM` | `3*0.0 3*1.0 6*0.0` |
| `NCORE` | `1` |
| `NELM` | `500` |
| `NSW` | `100` |
| `POMASS` | `6.941 58.933 15.999` |
| `PREC` | `Accurate` |
| `PSTRESS` | `0` |
| `SIGMA` | `0.13606` |
| `SYSTEM` | `LiCoO2_bulk_PBE_U3.2_D3` |

