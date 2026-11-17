# VASP Run Specifications: `04_slab_vasp_new`

## 1. Convergence & Run Status

- **Ionic Relaxation:** CONVERGED (678 / 100 steps)
- **Final Electronic SCF:** CONVERGED (4 SCF steps)
- **External Pressure:** `-8.05` kB
- **MPI Cores / Wall Time:** `N/A` cores | 35251.3 s (9.79 hr)

## 2. Energies & Electronic Structure

| Metric | eV | Rydberg (Ry) |
|---|---|---|
| **Final `energy(sigma->0)`** | `-412.130341` eV (`-5.724033` eV/atom) | `-30.291021` Ry (`-0.420709` Ry/atom) |
| **Final `TOTEN` (free energy)** | `-412.130345` eV | `-30.291022` Ry |
| **Step 1 `energy(sigma->0)`** | `6381.948830` eV (`Delta E = -6794.079171` eV) | `469.064587` Ry (`Delta E = -499.355609` Ry) |
| **Fermi Energy (`E-fermi`)** | `-1.7221` eV | `-0.12657` Ry |
| **Valence Electrons / Bands** | `NELECT = 540.0` | `NBANDS = 335` |
| **Bandgap (`EIGENVAL`)** | **`0.7632` eV** (VBM `-2.0961`, CBM `-1.3329`) | **`0.05610` Ry** |
| **Spin-Resolved Gaps (`EIGENVAL`)** | Up: `0.7632` eV (Direct) / Down: `1.6050` eV (Indirect (k3 -> k6)) | Up: `0.05610` Ry / Down: `0.11797` Ry |
| **`d`-Band Center (`E - E_F`, `DOSCAR`)** | `Co`: `-1.957` eV | `Co`: `-0.1438` Ry |


## 3. Structure & Cell Geometry

- **Source File:** `CONTCAR` (`LiCoO2 (104), 3 layers; ionic evaluation`)
- **Formula & Atoms:** `Li18Co18O36` (72 atoms — Li: 18, Co: 18, O: 36)
- **Selective Dynamics:** Enabled (`24` mobile `T`, `48` frozen `F`)
- **Lattice Lengths:** `a = 8.431385` A | `b = 11.356146` A | `c = 22.142089` A
- **Lattice Angles:** `alpha = 90.00` deg | `beta = 90.00` deg | `gamma = 90.00` deg
- **Cell Volume:** `2120.0617` A^3 (`29.4453` A^3/atom)
- **In-Plane Area (`|a x b|`):** `95.7480` A^2
- **Slab & Vacuum Thickness:** Slab = `4.337` A | Vacuum = `17.805` A
- **Net Dipole Moment:** `[+0.0000, +0.0000, +0.1253]` e*A (correction = `-0.000670` eV / `-0.000049` Ry)

## 4. Structural & Interatomic Deviation (`POSCAR` -> `CONTCAR`)

| Displacement Metric | Result |
|---|---|
| **Max Atomic Displacement** | `0.07372` A (`O1 (atom #37)`) |
| **Mobile Atoms (`T`) Displacement** | RMS = `0.04816` A \| Mean = `0.04323` A |
| **All Atoms Displacement** | RMS = `0.02780` A \| Mean = `0.01441` A |
| **In-Plane vs. Out-of-Plane (`T`)** | Max `d_xy = 0.02138` A (RMS `0.01837` A) \| Max `\|d_z\| = 0.07055` A (RMS `0.04452` A) |
| **By Species (`T`)** | `Li`: max `0.0520` A, RMS `0.0520` A \| `Co`: max `0.0201` A, RMS `0.0201` A \| `O`: max `0.0737` A, RMS `0.0555` A |
| **Cell Parameter Change** | `da = +0.00000` A \| `db = +0.00000` A \| `dc = +0.00000` A \| `dV = +0.0000` A^3 (`+0.00%`) |


### 4a. Nearest-Neighbor Bond Deviations (involving moving (`T`) layers)

| Pair | Bonds | `POSCAR` Mean (A) | `CONTCAR` Mean (A) | `CONTCAR` Range (A) | Mean `Δd` (A) | RMS `Δd` (A) | Max `Δd` (A) | `% Change` |
|---|---|---|---|---|---|---|---|---|
| **Li-Li** | 18 | `2.7889` | `2.8069` | `2.8051–2.8105` | `+0.01796` | `0.02199` | `+0.02693` (`Li3-Li9`) | `+0.64%` |
| **Li-Co** | 36 | `2.8588` | `2.8777` | `2.7419–2.9376` | `+0.01889` | `0.02641` | `+0.04332` (`Li4-Co9`) | `+0.66%` |
| **Li-O** | 36 | `2.1062` | `2.1291` | `2.0577–2.2715` | `+0.02284` | `0.03596` | `+0.07182` (`Li7-O1`) | `+1.08%` |
| **Co-Co** | 18 | `2.8714` | `2.8689` | `2.8105–2.8981` | `-0.00248` | `0.00304` | `-0.00373` (`Co3-Co9`) | `-0.09%` |
| **Co-O** | 36 | `1.9461` | `1.9441` | `1.8922–2.0265` | `-0.00198` | `0.00986` | `-0.02294` (`Co7-O8`) | `-0.10%` |
| **O-O** | 54 | `2.7897` | `2.7922` | `2.6031–2.9402` | `+0.00247` | `0.02313` | `+0.04204` (`O4-O16`) | `+0.09%` |


### 4b. Moving Surface Atomic Planes (`T`) Breakdown (Top to Bottom)

| Plane | Composition | Mean `z` (A) | Mean `Δz` (A) | RMS `Δr` (A) | Max `Δr` (A) |
|---|---|---|---|---|---|
| Plane 1 | `O12Co6Li6` (24 atoms) | `4.164` | `+0.02623` | `0.04816` | `0.07372` |


### 4c. Individual Moving Atoms (`T`) Displacements

| Atom | `Δx` (A) | `Δy` (A) | `Δz` (A) | Total `Δr` (A) |
|---|---|---|---|---|
| `O1` (#37) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `O2` (#38) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `O3` (#39) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `O4` (#40) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `O5` (#41) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `O6` (#42) | `+0.00000` | `+0.02138` | `+0.07055` | `0.07372` |
| `Co1` (#19) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Co2` (#20) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Co3` (#21) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Co4` (#22) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Co5` (#23) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Co6` (#24) | `+0.00000` | `+0.01861` | `+0.00758` | `0.02009` |
| `Li1` (#1) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `Li2` (#2) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `Li3` (#3) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `Li4` (#4) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `Li5` (#5) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `Li6` (#6) | `+0.00000` | `+0.01742` | `+0.04898` | `0.05199` |
| `O7` (#43) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |
| `O8` (#44) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |
| `O9` (#45) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |
| `O10` (#46) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |
| `O11` (#47) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |
| `O12` (#48) | `+0.00000` | `+0.01556` | `-0.02219` | `0.02710` |


## 5. Magnetism, DFT+U & Charge Analysis

- **Total Cell Magnetization:** `24.0000` mu_B
- **Local Magnetic Moments (`mu_B`):** `Li`: mean `+0.001` (min `+0.000`, max `+0.002`) | `Co`: mean `+1.252` (min `-0.015`, max `+1.893`) | `O`: mean `+0.020` (min `-0.037`, max `+0.129`)
- **Hubbard DFT+U Mapping:** `Co`: `U_eff = 3.20` eV (`U=3.20`, `J=0.00`, `l=2`)

## 6. K-Points & Pseudopotentials

- **KPOINTS:** Gamma | Mesh: 4 3 1 | Shift: 0 0 0 (Irreducible `NKPTS` = `6`)
- **POTCAR (`TITEL`):** `PAW_PBE Li_sv 10Sep2004`, `PAW_PBE Co_pv 23Apr2009`, `PAW_PBE O 08Apr2002`

## 7. Key DFT / INCAR Parameters

| Tag | Value |
|---|---|
| `ALGO` | `Normal` |
| `DIPOL` | `0.5 0.5 0.0935` |
| `EDIFF` | `1E-6` |
| `EDIFFG` | `-0.0103` |
| `ENCUT` | `550 eV (40.42 Ry)` |
| `GGA` | `PE` |
| `IBRION` | `2` |
| `ICHARG` | `2` |
| `IDIPOL` | `3` |
| `ISIF` | `2` |
| `ISMEAR` | `0` |
| `ISPIN` | `2` |
| `ISTART` | `0` |
| `IVDW` | `11` |
| `KPAR` | `2` |
| `LASPH` | `.TRUE.` |
| `LDAU` | `.TRUE.` |
| `LDAUJ` | `0 0 0` |
| `LDAUL` | `-1 2 -1` |
| `LDAUTYPE` | `2` |
| `LDAUU` | `0 3.2 0` |
| `LDIPOL` | `.TRUE.` |
| `LMAXMIX` | `4` |
| `LORBIT` | `11` |
| `LREAL` | `.FALSE.` |
| `MAGMOM` | `18*0.0 18*1.0 36*0.0` |
| `NCORE` | `4` |
| `NELM` | `500` |
| `NSW` | `100` |
| `POTIM` | `0.1` |
| `PREC` | `Accurate` |
| `PSTRESS` | `0` |
| `SIGMA` | `0.13606` |
| `SYSTEM` | `LiCoO2_104_slab_3x2_PBE_U3.2_D3` |

