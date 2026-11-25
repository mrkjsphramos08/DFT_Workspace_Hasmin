# VASP Run Specifications: `01_bulk_vasp_final`

## 1. Convergence & Run Status

- **Ionic Relaxation:** CONVERGED (78 / 100 steps)
- **Final Electronic SCF:** CONVERGED (6 SCF steps)
- **External Pressure:** `-0.02` kB
- **MPI Cores / Wall Time:** `N/A` cores | 284.9 s (0.08 hr)

## 2. Energies & Electronic Structure

| Metric | eV | Rydberg (Ry) |
|---|---|---|
| **Final `energy(sigma->0)`** | `-71.655261` eV (`-5.971272` eV/atom) | `-5.266565` Ry (`-0.438880` Ry/atom) |
| **Final `TOTEN` (free energy)** | `-71.655261` eV | `-5.266565` Ry |
| **Step 1 `energy(sigma->0)`** | `1338.881153` eV (`Delta E = -1410.536414` eV) | `98.405950` Ry (`Delta E = -103.672514` Ry) |
| **Fermi Energy (`E-fermi`)** | `5.6248` eV | `0.41342` Ry |
| **Valence Electrons / Bands** | `NELECT = 90.0` | `NBANDS = 56` |
| **Bandgap (`EIGENVAL`)** | **`2.2822` eV** (VBM `5.0190`, CBM `7.3012`) | **`0.16774` Ry** |
| **Spin-Resolved Gaps (`EIGENVAL`)** | Up: `2.2822` eV (Indirect (k23 -> k4)) / Down: `2.2822` eV (Indirect (k23 -> k4)) | Up: `0.16774` Ry / Down: `0.16774` Ry |


## 3. Structure & Cell Geometry

- **Source File:** `CONTCAR` (`LiCoO2 bulk 12 atoms - exact QE geometry`)
- **Formula & Atoms:** `Li3Co3O6` (12 atoms — Li: 3, Co: 3, O: 6)
- **Selective Dynamics:** Disabled (all atoms free)
- **Lattice Lengths:** `a = 2.812309` A | `b = 2.812309` A | `c = 13.915404` A
- **Lattice Angles:** `alpha = 90.00` deg | `beta = 90.00` deg | `gamma = 120.00` deg
- **Cell Volume:** `95.3131` A^3 (`7.9428` A^3/atom)
- **In-Plane Area (`|a x b|`):** `6.8495` A^2

## 4. Structural & Interatomic Deviation (`POSCAR` -> `CONTCAR`)

| Displacement Metric | Result |
|---|---|
| **Max Atomic Displacement** | `0.00774` A (`O6 (atom #12)`) |
| **All Atoms Displacement** | RMS = `0.00547` A \| Mean = `0.00387` A |
| **By Species (`T`)** | `Li`: max `0.0000` A, RMS `0.0000` A \| `Co`: max `0.0000` A, RMS `0.0000` A \| `O`: max `0.0077` A, RMS `0.0077` A |
| **Cell Parameter Change** | `da = -0.00886` A \| `db = -0.00886` A \| `dc = -0.11126` A \| `dV = -1.3684` A^3 (`-1.42%`) |


### 4a. Nearest-Neighbor Bond Deviations (all 1st-shell pairs)

| Pair | Bonds | `POSCAR` Mean (A) | `CONTCAR` Mean (A) | `CONTCAR` Range (A) | Mean `Δd` (A) | RMS `Δd` (A) | Max `Δd` (A) | `% Change` |
|---|---|---|---|---|---|---|---|---|
| **Li-Li** | 9 | `2.8212` | `2.8123` | `2.8123–2.8123` | `-0.00886` | `0.00886` | `-0.00886` (`Li1-Li1`) | `-0.31%` |
| **Li-Co** | 18 | `2.8492` | `2.8311` | `2.8311–2.8311` | `-0.01813` | `0.01813` | `-0.01813` (`Li2-Co1`) | `-0.64%` |
| **Li-O** | 18 | `2.0867` | `2.0714` | `2.0714–2.0715` | `-0.01527` | `0.01527` | `-0.01527` (`Li1-O5`) | `-0.73%` |
| **Co-Co** | 9 | `2.8212` | `2.8123` | `2.8123–2.8123` | `-0.00886` | `0.00886` | `-0.00886` (`Co1-Co1`) | `-0.31%` |
| **Co-O** | 18 | `1.9290` | `1.9244` | `1.9244–1.9244` | `-0.00456` | `0.00456` | `-0.00456` (`Co1-O1`) | `-0.24%` |
| **O-O** | 27 | `2.7579` | `2.7507` | `2.6276–2.8123` | `-0.00720` | `0.00757` | `-0.00886` (`O1-O1`) | `-0.26%` |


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
| `EDIFFG` | `-0.01` |
| `ENCUT` | `550 eV (40.42 Ry)` |
| `GGA` | `PE` |
| `IBRION` | `2` |
| `ICHARG` | `2` |
| `IDIPOL` | `0` |
| `ISIF` | `3` |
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
| `PREC` | `Accurate` |
| `SIGMA` | `0.1` |
| `SYSTEM` | `LiCoO2_104_slab_3x2_PBE_U3.2_D3` |

