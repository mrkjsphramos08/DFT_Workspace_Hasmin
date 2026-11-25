# DFT Calculation Report: `Pt1_Oxygen_static`
- **Generated:** 2026-11-20 10:21:53
- **Directory:** `/home/mark/LCO/01_bulk/05_metals_vasp/Pt1/Oxygen_static`
- **System:** 73 atoms (`Pt1` adatom on $\text{LiCoO}_2(104)$)
- **Settings:** `ENCUT = 550 eV`, `ISMEAR = 0`, `SIGMA = 0.13606`, `LDAUU = 0 3.2 0 0`, `LDIPOL = T` (`IDIPOL = 3`)

---

## 1. Energetics & Adsorption Thermodynamics
| Quantity | Value |
| :--- | :--- |
| **$E_0(\text{Pt}_1 + \text{slab})$** | `-413.11577462 eV` |
| **$E_0(\text{clean slab})$** | `-412.13034110 eV` |
| **$E_0(\text{Pt}_{\text{bulk/atom}})$** ($N=4$) | `-6.86231237 eV/atom` |
| **Adsorption Energy ($E_{\text{ads}}$)** | **`+5.8769 eV`** (`+5.87687885 eV`) |
| **Total Magnetization** | `23.9963 μ_B` |

---

## 2. Local Coordination Geometry (`CONTCAR`)
| Rank | Neighbor Atom | Distance |
| :---: | :--- | :--- |
| 1 | `O42` | `1.944 Å` |
| 2 | `Co24` | `2.617 Å` |
| 3 | `Co20` | `2.617 Å` |
| 4 | `O47` | `3.103 Å` |
| 5 | `Li6` | `3.207 Å` |

---

## 3. Electronic Structure (Bader & Work Function)
- **Adatom (`Pt73`):** $q_{\text{Bader}} = 10.0519\text{ e}^-$ ($Z_{\text{val}} = 10.0 \rightarrow \Delta q = \mathbf{-0.0519\text{ e}^-}$)
- **Coordinated Oxygen (`O42`):** $q_{\text{Bader}} = 7.0055\text{ e}^-$ ($Z_{\text{val}} = 6.0 \rightarrow \Delta q = -1.0055\text{ e}^-$)
- **Work Function ($\Phi$):** **`4.5715 eV`** ($V_{\text{vac}} = 2.8854\text{ eV}$, $E_{\text{F}} = -1.6861\text{ eV}$)
