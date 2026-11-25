#!/usr/bin/env python3
import argparse
import csv
import os
import re
from datetime import datetime
import numpy as np
from ase.io import read
from pymatgen.io.vasp.outputs import Locpot, Outcar


def get_e0_and_natoms(outcar_path):
    e0, natoms, mag = None, None, None
    with open(outcar_path) as f:
        for line in f:
            if "NIONS =" in line:
                natoms = int(line.split("NIONS =")[1].split()[0])
            elif "energy  without entropy" in line:
                e0 = float(line.split()[-1])
            elif "number of electron" in line and "magnetization" in line:
                mag = float(line.split("magnetization")[1].split()[0])
    return e0, natoms, mag


def get_incar_tags(outcar_path):
    tags = {}
    patterns = {
        "ENCUT": r"ENCUT\s*=\s*([0-9.]+)",
        "ISMEAR": r"ISMEAR\s*=\s*(-?[0-9]+)",
        "SIGMA": r"SIGMA\s*=\s*([0-9.]+)",
        "LDIPOL": r"LDIPOL\s*=\s*([TF])",
        "IDIPOL": r"IDIPOL\s*=\s*([0-9]+)",
        "LDAUU": r"LDAUU\s*=\s*([0-9.\s]+)",
    }
    with open(outcar_path) as f:
        text = f.read()
    for key, pat in patterns.items():
        m = re.search(pat, text)
        if m:
            tags[key] = m.group(1).strip()
    return tags


def main():
    parser = argparse.ArgumentParser(description="Generate DFT adatom report (MD + CSV).")
    parser.add_argument("--calc-dir", default=".", help="Path to static calculation directory")
    parser.add_argument("--slab-dir", default="/home/mark/LCO/01_bulk/04_slab_vasp_new", help="Path to clean slab directory")
    parser.add_argument("--bulk-dir", required=True, help="Path to bulk metal reference directory")
    parser.add_argument("--label", default=None, help="System label (e.g., Pt1_Oxygen_static)")
    parser.add_argument("--csv", default="/home/mark/LCO/01_bulk/05_metals_vasp/adatom_screening_summary.csv", help="Master CSV output path")
    args = parser.parse_args()

    calc_dir = os.path.abspath(args.calc_dir)
    outcar = os.path.join(calc_dir, "OUTCAR")
    contcar = os.path.join(calc_dir, "CONTCAR")
    potcar = os.path.join(calc_dir, "POTCAR")
    acf_path = os.path.join(calc_dir, "ACF.dat")
    locpot_path = os.path.join(calc_dir, "LOCPOT")

    # Infer label from parent/current folder if not specified
    if args.label is None:
        parts = calc_dir.rstrip("/").split("/")
        args.label = f"{parts[-2]}_{parts[-1]}"

    # 1. Energies & Thermodynamics
    e_tot, natoms_tot, mag_tot = get_e0_and_natoms(outcar)
    e_slab, _, _ = get_e0_and_natoms(os.path.join(args.slab_dir, "OUTCAR"))
    e_bulk_tot, natoms_bulk, _ = get_e0_and_natoms(os.path.join(args.bulk_dir, "OUTCAR"))
    e_bulk_atom = e_bulk_tot / natoms_bulk
    e_ads = e_tot - e_slab - e_bulk_atom
    tags = get_incar_tags(outcar)

    # 2. Local Geometry (ASE)
    atoms = read(contcar)
    ad_idx = len(atoms) - 1
    ad_sym = atoms[ad_idx].symbol
    dists = atoms.get_distances(ad_idx, range(ad_idx), mic=True)
    neighbors = sorted(
        [(float(dists[i]), atoms[i].symbol, i + 1) for i in range(ad_idx)],
        key=lambda x: x[0],
    )
    closest_o = next((n for n in neighbors if n[1] == "O"), None)

    # 3. Bader Charge Analysis
    bader_info = None
    if os.path.exists(acf_path) and os.path.exists(potcar):
        species_order = list(dict.fromkeys(atoms.get_chemical_symbols()))
        with open(potcar) as f:
            zvals = [float(x) for x in re.findall(r"ZVAL\s*=\s*([0-9.]+)", f.read())]
        zval_map = dict(zip(species_order, zvals))

        acf_q = {}
        with open(acf_path) as f:
            for line in f:
                p = line.split()
                if p and p[0].isdigit():
                    acf_q[int(p[0])] = float(p[4])

        ad_num = ad_idx + 1
        q_ad = acf_q[ad_num]
        dq_ad = zval_map[ad_sym] - q_ad

        o_num = closest_o[2] if closest_o else None
        q_o = acf_q.get(o_num)
        dq_o = (zval_map["O"] - q_o) if q_o is not None else None
        bader_info = (ad_num, q_ad, zval_map[ad_sym], dq_ad, o_num, q_o, zval_map["O"], dq_o)

    # 4. Work Function
    wf_info = None
    if os.path.exists(locpot_path):
        loc = Locpot.from_file(locpot_path)
        ef = Outcar(outcar).efermi
        v_vac = float(np.max(loc.get_average_along_axis(2)))
        wf_info = (v_vac - ef, v_vac, ef)

    # 5. Write Detailed Markdown Report
    md_path = os.path.join(calc_dir, f"{args.label}_report.md")
    neighbor_rows = "\n".join(
        [f"| {i+1} | `{sym}{idx}` | `{d:.3f} Å` |" for i, (d, sym, idx) in enumerate(neighbors[:5])]
    )

    md_text = f"""# DFT Calculation Report: `{args.label}`
- **Generated:** {datetime.now().strftime('%Y-%m-%d %H:%M:%S')}
- **Directory:** `{calc_dir}`
- **System:** {natoms_tot} atoms (`{ad_sym}1` adatom on $\\text{{LiCoO}}_2(104)$)
- **Settings:** `ENCUT = {tags.get('ENCUT', 'N/A')} eV`, `ISMEAR = {tags.get('ISMEAR', 'N/A')}`, `SIGMA = {tags.get('SIGMA', 'N/A')}`, `LDAUU = {tags.get('LDAUU', 'N/A')}`, `LDIPOL = {tags.get('LDIPOL', 'N/A')}` (`IDIPOL = {tags.get('IDIPOL', 'N/A')}`)

---

## 1. Energetics & Adsorption Thermodynamics
| Quantity | Value |
| :--- | :--- |
| **$E_0(\\text{{{ad_sym}}}_1 + \\text{{slab}})$** | `{e_tot:.8f} eV` |
| **$E_0(\\text{{clean slab}})$** | `{e_slab:.8f} eV` |
| **$E_0(\\text{{{ad_sym}}}_{{\\text{{bulk/atom}}}})$** ($N={natoms_bulk}$) | `{e_bulk_atom:.8f} eV/atom` |
| **Adsorption Energy ($E_{{\\text{{ads}}}}$)** | **`{e_ads:+.4f} eV`** (`{e_ads:+.8f} eV`) |
| **Total Magnetization** | `{mag_tot:.4f} μ_B` |

---

## 2. Local Coordination Geometry (`CONTCAR`)
| Rank | Neighbor Atom | Distance |
| :---: | :--- | :--- |
{neighbor_rows}

---

## 3. Electronic Structure (Bader & Work Function)
"""
    if bader_info:
        ad_num, q_ad, zv_ad, dq_ad, o_num, q_o, zv_o, dq_o = bader_info
        md_text += f"""- **Adatom (`{ad_sym}{ad_num}`):** $q_{{\\text{{Bader}}}} = {q_ad:.4f}\\text{{ e}}^-$ ($Z_{{\\text{{val}}}} = {zv_ad:.1f} \\rightarrow \\Delta q = \\mathbf{{{dq_ad:+.4f}\\text{{ e}}^-}}$)
- **Coordinated Oxygen (`O{o_num}`):** $q_{{\\text{{Bader}}}} = {q_o:.4f}\\text{{ e}}^-$ ($Z_{{\\text{{val}}}} = {zv_o:.1f} \\rightarrow \\Delta q = {dq_o:+.4f}\\text{{ e}}^-$)
"""
    if wf_info:
        phi, v_vac, ef = wf_info
        md_text += f"""- **Work Function ($\\Phi$):** **`{phi:.4f} eV`** ($V_{{\\text{{vac}}}} = {v_vac:.4f}\\text{{ eV}}$, $E_{{\\text{{F}}}} = {ef:.4f}\\text{{ eV}}$)
"""

    with open(md_path, "w") as f:
        f.write(md_text)

    # 6. Update Master CSV Table (upsert by System label)
    fieldnames = [
        "System", "Adatom", "E0_total_eV", "E_slab_eV", "E_bulk_atom_eV",
        "E_ads_eV", "Mag_muB", "Nearest_O", "d_M_O_A",
        "Bader_q_M_e", "Delta_q_M_e", "Bader_q_O_e", "Delta_q_O_e",
        "Work_Function_eV", "V_vac_eV", "E_fermi_eV"
    ]
    new_row = {
        "System": args.label,
        "Adatom": ad_sym,
        "E0_total_eV": f"{e_tot:.8f}",
        "E_slab_eV": f"{e_slab:.8f}",
        "E_bulk_atom_eV": f"{e_bulk_atom:.8f}",
        "E_ads_eV": f"{e_ads:.6f}",
        "Mag_muB": f"{mag_tot:.4f}" if mag_tot is not None else "",
        "Nearest_O": f"O{closest_o[2]}" if closest_o else "",
        "d_M_O_A": f"{closest_o[0]:.4f}" if closest_o else "",
        "Bader_q_M_e": f"{bader_info[1]:.4f}" if bader_info else "",
        "Delta_q_M_e": f"{bader_info[3]:+.4f}" if bader_info else "",
        "Bader_q_O_e": f"{bader_info[5]:.4f}" if bader_info else "",
        "Delta_q_O_e": f"{bader_info[7]:+.4f}" if bader_info else "",
        "Work_Function_eV": f"{wf_info[0]:.4f}" if wf_info else "",
        "V_vac_eV": f"{wf_info[1]:.4f}" if wf_info else "",
        "E_fermi_eV": f"{wf_info[2]:.4f}" if wf_info else "",
    }

    rows = []
    if os.path.exists(args.csv):
        with open(args.csv, newline="") as f:
            rows = [r for r in csv.DictReader(f) if r["System"] != args.label]
    rows.append(new_row)

    with open(args.csv, "w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Saved Markdown report : {md_path}")
    print(f"Updated master CSV    : {args.csv}")


if __name__ == "__main__":
    main()
