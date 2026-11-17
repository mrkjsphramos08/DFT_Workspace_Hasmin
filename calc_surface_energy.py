import os
import numpy as np

BULK_DIR = "01_bulk_vasp"
SLAB_DIR = "04_slab_vasp_new"
EV_A2_TO_J_M2 = 16.02176634


def parse_outcar(outcar_path):
    energies = []
    n_ions = None
    converged = False

    with open(outcar_path, "r") as f:
        for line in f:
            if "NIONS =" in line:
                n_ions = int(line.split("NIONS =")[1].split()[0])
            elif "energy(sigma->0)" in line:
                val = float(line.split("energy(sigma->0)")[-1].replace("=", "").split()[0])
                energies.append(val)
            elif "reached required accuracy" in line:
                converged = True

    if not energies or n_ions is None:
        raise ValueError(f"Missing energy(sigma->0) or NIONS in {outcar_path}")

    return {
        "e_first": energies[0],
        "e_final": energies[-1],
        "n_ions": n_ions,
        "n_steps": len(energies),
        "converged": converged,
    }


def parse_contcar(contcar_path):
    with open(contcar_path, "r") as f:
        lines = [line.strip() for line in f if line.strip()]

    scale = float(lines[1])
    a = np.array([float(x) for x in lines[2].split()[:3]])
    b = np.array([float(x) for x in lines[3].split()[:3]])
    c = np.array([float(x) for x in lines[4].split()[:3]])

    if scale < 0:
        vol = abs(np.dot(a, np.cross(b, c)))
        scale = (abs(scale) / vol) ** (1.0 / 3.0)

    a, b, c = a * scale, b * scale, c * scale
    area = np.linalg.norm(np.cross(a, b))

    has_fixed_atoms = any(
        line.endswith("F") or " F " in f" {line} "
        for line in lines[7:]
        if len(line.split()) >= 6
    )

    return area, has_fixed_atoms


bulk = parse_outcar(os.path.join(BULK_DIR, "OUTCAR"))
slab = parse_outcar(os.path.join(SLAB_DIR, "OUTCAR"))
area, has_fixed_atoms = parse_contcar(os.path.join(SLAB_DIR, "CONTCAR"))

if not bulk["converged"]:
    print(f"WARNING: {BULK_DIR}/OUTCAR did not report 'reached required accuracy'.")
if not slab["converged"]:
    print(f"WARNING: {SLAB_DIR}/OUTCAR did not report 'reached required accuracy'.")

e_bulk_per_atom = bulk["e_final"] / bulk["n_ions"]

# Symmetric slab (both faces equivalent and relaxed)
gamma_sym_ev = (slab["e_final"] - slab["n_ions"] * e_bulk_per_atom) / (2.0 * area)
gamma_sym_jm2 = gamma_sym_ev * EV_A2_TO_J_M2

# Asymmetric slab (bottom layers frozen at bulk positions; step 1 = unrelaxed slab)
gamma_unrel_ev = (slab["e_first"] - slab["n_ions"] * e_bulk_per_atom) / (2.0 * area)
gamma_asym_ev = gamma_unrel_ev + (slab["e_final"] - slab["e_first"]) / area
gamma_asym_jm2 = gamma_asym_ev * EV_A2_TO_J_M2

print(f"Bulk ({BULK_DIR}): {bulk['n_ions']} atoms | E_bulk = {bulk['e_final']:.6f} eV ({e_bulk_per_atom:.6f} eV/atom)")
print(f"Slab ({SLAB_DIR}): {slab['n_ions']} atoms | {slab['n_steps']} ionic steps | Area = {area:.4f} A^2")
print("-" * 65)
print(f"Symmetric surface energy : {gamma_sym_ev:.4f} eV/A^2  |  {gamma_sym_jm2:.4f} J/m^2")
print(f"Asymmetric surface energy: {gamma_asym_ev:.4f} eV/A^2  |  {gamma_asym_jm2:.4f} J/m^2")
print("-" * 65)
if has_fixed_atoms:
    print("Detected frozen ('F') atoms in CONTCAR -> use the Asymmetric value.")
else:
    print("No frozen ('F') atoms detected in CONTCAR -> use the Symmetric value (if faces are identical).")