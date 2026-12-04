import os
import re
import numpy as np

BULK_DIR = "01_bulk_vasp_final"
SLAB_DIR = "04_slab_vasp_final_3"
# If SLAB_DIR is a restart, point this to the initial unrelaxed run (or a static
# NSW=0 run on the bulk-cleaved slab with matching INCAR/KPOINTS). Set to None
# only if SLAB_DIR started directly from the unrelaxed bulk-cleaved POSCAR.
UNRELAXED_SLAB_DIR = "04_slab_vasp_final_1"

EV_A2_TO_J_M2 = 16.02176634


def parse_outcar(outcar_path):
    energies = []
    n_ions = None
    nsw = None
    ionic_converged = False
    finished = False
    in_ionic_block = False

    with open(outcar_path, "r") as f:
        for line in f:
            if n_ions is None and "NIONS" in line:
                m = re.search(r"NIONS\s*=\s*(\d+)", line)
                if m:
                    n_ions = int(m.group(1))
            elif nsw is None and "NSW" in line:
                m = re.search(r"\bNSW\s*=\s*(\d+)", line)
                if m:
                    nsw = int(m.group(1))
            elif "FREE ENERGIE OF THE ION-ELECTRON SYSTEM" in line:
                in_ionic_block = True
            elif in_ionic_block and "energy(sigma->0)" in line:
                val = float(line.split("energy(sigma->0)")[-1].replace("=", "").split()[0])
                energies.append(val)
                in_ionic_block = False
            elif "reached required accuracy" in line:
                ionic_converged = True
            elif "General timing and accounting informations" in line:
                finished = True

    if not energies or n_ions is None:
        raise ValueError(f"Missing ionic-step energy(sigma->0) or NIONS in {outcar_path}")

    # Static calculations (NSW == 0) never print "reached required accuracy"
    converged = finished if (nsw == 0) else (finished and ionic_converged)

    return {
        "e_first": energies[0],
        "e_final": energies[-1],
        "n_ions": n_ions,
        "n_steps": len(energies),
        "nsw": nsw,
        "converged": converged,
    }


def parse_contcar(contcar_path):
    with open(contcar_path, "r") as f:
        raw_lines = f.readlines()

    scale_tokens = [float(x) for x in raw_lines[1].split()]
    a = np.array([float(x) for x in raw_lines[2].split()[:3]])
    b = np.array([float(x) for x in raw_lines[3].split()[:3]])
    c = np.array([float(x) for x in raw_lines[4].split()[:3]])
    lattice = np.vstack([a, b, c])

    if len(scale_tokens) == 1:
        scale = scale_tokens[0]
        if scale < 0:
            vol = abs(np.linalg.det(lattice))
            scale = (abs(scale) / vol) ** (1.0 / 3.0)
        lattice *= scale
    elif len(scale_tokens) == 3:
        lattice *= np.array(scale_tokens)  # VASP 5/6 per-axis Cartesian scaling
    else:
        raise ValueError(f"Unexpected scaling line in {contcar_path}: {raw_lines[1]}")

    area = np.linalg.norm(np.cross(lattice[0], lattice[1]))

    # Determine where atom counts start (VASP 5 has species names on line 5; VASP 4 has counts)
    idx = 5
    try:
        counts = [int(x) for x in raw_lines[idx].split()]
        idx += 1
    except ValueError:
        idx += 1
        counts = [int(x) for x in raw_lines[idx].split()]
        idx += 1
    n_atoms = sum(counts)

    selective_dynamics = raw_lines[idx].strip().lower().startswith("s")
    if selective_dynamics:
        idx += 1

    coord_mode = raw_lines[idx].strip().lower()
    is_direct = coord_mode.startswith("d")
    idx += 1

    fixed_z, free_z = [], []
    for line in raw_lines[idx : idx + n_atoms]:
        tokens = line.split()
        pos = np.array([float(x) for x in tokens[:3]])
        frac = pos if is_direct else np.linalg.solve(lattice.T, pos)
        z_frac = frac[2] % 1.0

        is_fixed = selective_dynamics and len(tokens) >= 6 and ("F" in tokens[3:6])
        if is_fixed:
            fixed_z.append(z_frac)
        else:
            free_z.append(z_frac)

    if not fixed_z:
        fix_pattern = "none"
    elif free_z and (min(free_z) < min(fixed_z) and max(free_z) > max(fixed_z)):
        fix_pattern = "middle"
    else:
        fix_pattern = "one_side"

    return area, fix_pattern, len(fixed_z)


bulk = parse_outcar(os.path.join(BULK_DIR, "OUTCAR"))
slab = parse_outcar(os.path.join(SLAB_DIR, "OUTCAR"))
area, fix_pattern, n_fixed = parse_contcar(os.path.join(SLAB_DIR, "CONTCAR"))

if UNRELAXED_SLAB_DIR is not None:
    unrel = parse_outcar(os.path.join(UNRELAXED_SLAB_DIR, "OUTCAR"))
    e_unrel = unrel["e_first"]
else:
    e_unrel = slab["e_first"]

if not bulk["converged"]:
    print(f"WARNING: {BULK_DIR}/OUTCAR did not finish/converge cleanly.")
if not slab["converged"]:
    print(f"WARNING: {SLAB_DIR}/OUTCAR did not finish/converge cleanly.")

e_bulk_per_atom = bulk["e_final"] / bulk["n_ions"]

# Symmetric slab (both faces equivalent and relaxed—including middle-frozen slabs)
gamma_sym_ev = (slab["e_final"] - slab["n_ions"] * e_bulk_per_atom) / (2.0 * area)
gamma_sym_jm2 = gamma_sym_ev * EV_A2_TO_J_M2

# One-side-relaxed slab (equivalent unrelaxed faces; one side frozen at bulk positions)
gamma_unrel_ev = (e_unrel - slab["n_ions"] * e_bulk_per_atom) / (2.0 * area)
gamma_asym_ev = gamma_unrel_ev + (slab["e_final"] - e_unrel) / area
gamma_asym_jm2 = gamma_asym_ev * EV_A2_TO_J_M2

print(f"Bulk ({BULK_DIR}): {bulk['n_ions']} atoms | E_bulk = {bulk['e_final']:.6f} eV ({e_bulk_per_atom:.6f} eV/atom)")
print(f"Slab ({SLAB_DIR}): {slab['n_ions']} atoms | {slab['n_steps']} ionic steps | Area = {area:.4f} A^2")
print("-" * 70)
print(f"Unrelaxed surface energy : {gamma_unrel_ev:.4f} eV/A^2  |  {gamma_unrel_ev * EV_A2_TO_J_M2:.4f} J/m^2")
print(f"Symmetric surface energy : {gamma_sym_ev:.4f} eV/A^2  |  {gamma_sym_jm2:.4f} J/m^2")
print(f"Asymmetric surface energy: {gamma_asym_ev:.4f} eV/A^2  |  {gamma_asym_jm2:.4f} J/m^2")
print("-" * 70)

if fix_pattern == "one_side":
    print(f"Detected {n_fixed} one-side frozen atoms -> use the Asymmetric value.")
    if UNRELAXED_SLAB_DIR is None:
        print("NOTE: Verify that SLAB_DIR started from an UNRELAXED POSCAR (not a restart); "
              "otherwise set UNRELAXED_SLAB_DIR.")
elif fix_pattern == "middle":
    print(f"Detected {n_fixed} middle-layer frozen atoms (both faces relaxed) -> use the Symmetric value.")
else:
    print("No frozen atoms detected -> use the Symmetric value (if both faces are equivalent).")