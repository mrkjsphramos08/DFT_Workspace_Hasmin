#!/usr/bin/env python3
import html
import os
import re
import numpy as np

EV_TO_RY = 1.0 / 13.605693122994
TRAPZ = getattr(np, "trapezoid", getattr(np, "trapz", None))


def parse_incar(incar_path="INCAR"):
    tags = {}
    if not os.path.exists(incar_path):
        return tags
    with open(incar_path, "r", errors="ignore") as f:
        for raw_line in f:
            line = re.split(r"[#!]", raw_line)[0].strip()
            if not line:
                continue
            for item in line.split(";"):
                if "=" in item:
                    k, v = item.split("=", 1)
                    tags[k.strip().upper()] = v.strip()
    return tags


def parse_kpoints(kpoints_path="KPOINTS"):
    if not os.path.exists(kpoints_path):
        return "Not found (check KSPACING)"
    with open(kpoints_path, "r", errors="ignore") as f:
        lines = [l.strip() for l in f if l.strip()]
    if len(lines) >= 4:
        mode = lines[2]
        grid = lines[3]
        if len(lines) >= 5 and lines[4]:
            return f"{mode} | Mesh: {grid} | Shift: {lines[4]}"
        return f"{mode} | Mesh: {grid}"
    return "Custom / Non-standard"


def parse_vasp_geom(filepath):
    if not os.path.exists(filepath) or os.path.getsize(filepath) == 0:
        return None

    with open(filepath, "r", errors="ignore") as f:
        lines = [l.rstrip() for l in f if l.strip()]

    title = lines[0].strip()
    scale = float(lines[1].split()[0])
    a = np.array([float(x) for x in lines[2].split()[:3]])
    b = np.array([float(x) for x in lines[3].split()[:3]])
    c = np.array([float(x) for x in lines[4].split()[:3]])

    if scale < 0:
        vol_raw = abs(np.dot(a, np.cross(b, c)))
        scale = (abs(scale) / vol_raw) ** (1.0 / 3.0)

    a, b, c = a * scale, b * scale, c * scale
    lattice = np.vstack([a, b, c])

    len_a = np.linalg.norm(a)
    len_b = np.linalg.norm(b)
    len_c = np.linalg.norm(c)
    volume = abs(np.dot(a, np.cross(b, c)))
    area_ab = np.linalg.norm(np.cross(a, b))
    height_c = volume / area_ab

    alpha = np.degrees(np.arccos(np.clip(np.dot(b, c) / (len_b * len_c), -1.0, 1.0)))
    beta = np.degrees(np.arccos(np.clip(np.dot(a, c) / (len_a * len_c), -1.0, 1.0)))
    gamma = np.degrees(np.arccos(np.clip(np.dot(a, b) / (len_a * len_b), -1.0, 1.0)))

    idx = 5
    tokens = lines[idx].split()
    if all(t.isdigit() for t in tokens):
        species = [f"El{i+1}" for i in range(len(tokens))]
        counts = [int(t) for t in tokens]
        idx += 1
    else:
        species = tokens
        counts = [int(t) for t in lines[idx + 1].split()]
        idx += 2

    total_atoms = sum(counts)
    formula = "".join(f"{s}{n if n > 1 else ''}" for s, n in zip(species, counts))

    atom_labels = []
    atom_species = []
    for sp, cnt in zip(species, counts):
        for i in range(1, cnt + 1):
            atom_labels.append(f"{sp}{i}")
            atom_species.append(sp)

    selective = False
    if idx < len(lines) and lines[idx].lstrip()[0].upper() == "S":
        selective = True
        idx += 1

    coord_mode = lines[idx].strip() if idx < len(lines) else "Direct"
    coord_lines = lines[idx + 1 : idx + 1 + total_atoms]

    raw_coords = []
    is_mobile = []
    for cl in coord_lines:
        parts = cl.split()
        raw_coords.append([float(parts[0]), float(parts[1]), float(parts[2])])
        if selective and len(parts) >= 6:
            flags = [p.upper() for p in parts[3:6]]
            is_mobile.append("T" in flags)
        else:
            is_mobile.append(True)

    raw_coords = np.array(raw_coords, dtype=float)
    is_mobile = np.array(is_mobile, dtype=bool)

    if coord_mode.lstrip()[0].upper() == "D":
        frac_coords = raw_coords
    else:
        cart_coords = raw_coords * scale
        frac_coords = cart_coords @ np.linalg.inv(lattice)

    return {
        "source": filepath,
        "title": title,
        "species": species,
        "counts": counts,
        "formula": formula,
        "atom_labels": atom_labels,
        "atom_species": atom_species,
        "total_atoms": total_atoms,
        "lattice": lattice,
        "a": len_a,
        "b": len_b,
        "c": len_c,
        "height_c": height_c,
        "alpha": alpha,
        "beta": beta,
        "gamma": gamma,
        "volume": volume,
        "vol_per_atom": volume / total_atoms,
        "area_ab": area_ab,
        "selective": selective,
        "coord_mode": coord_mode,
        "frac_coords": frac_coords,
        "is_mobile": is_mobile,
        "free_atoms": int(np.sum(is_mobile)),
        "frozen_atoms": int(np.sum(~is_mobile)),
    }


def compute_deviation(poscar, contcar):
    if not poscar or not contcar:
        return None
    if poscar["total_atoms"] != contcar["total_atoms"]:
        return None

    d_frac = contcar["frac_coords"] - poscar["frac_coords"]
    d_frac -= np.round(d_frac)
    d_cart = d_frac @ contcar["lattice"]
    dists = np.linalg.norm(d_cart, axis=1)
    dists_xy = np.linalg.norm(d_cart[:, :2], axis=1)
    dists_z = np.abs(d_cart[:, 2])

    max_idx = int(np.argmax(dists))
    max_disp = float(dists[max_idx])
    max_atom = f"{contcar['atom_labels'][max_idx]} (atom #{max_idx + 1})"

    rms_all = float(np.sqrt(np.mean(dists ** 2)))
    mean_all = float(np.mean(dists))

    mobile_mask = contcar["is_mobile"]
    if np.any(mobile_mask):
        rms_free = float(np.sqrt(np.mean(dists[mobile_mask] ** 2)))
        mean_free = float(np.mean(dists[mobile_mask]))
        max_xy = float(np.max(dists_xy[mobile_mask]))
        max_z = float(np.max(dists_z[mobile_mask]))
        rms_xy = float(np.sqrt(np.mean(dists_xy[mobile_mask] ** 2)))
        rms_z = float(np.sqrt(np.mean(dists_z[mobile_mask] ** 2)))
    else:
        rms_free = rms_all
        mean_free = mean_all
        max_xy = float(np.max(dists_xy))
        max_z = float(np.max(dists_z))
        rms_xy = float(np.sqrt(np.mean(dists_xy ** 2)))
        rms_z = float(np.sqrt(np.mean(dists_z ** 2)))

    per_species = []
    offset = 0
    for sp, cnt in zip(contcar["species"], contcar["counts"]):
        sub = dists[offset : offset + cnt]
        sub_mob = mobile_mask[offset : offset + cnt]
        sub_target = sub[sub_mob] if np.any(sub_mob) else sub
        per_species.append((sp, float(np.max(sub_target)), float(np.sqrt(np.mean(sub_target ** 2)))))
        offset += cnt

    # Cluster mobile atoms into distinct atomic z-planes (0.20 A tolerance)
    mobile_layers = []
    mobile_atoms_list = []
    if contcar["selective"] and contcar["free_atoms"] > 0:
        cart_final = (contcar["frac_coords"] % 1.0) @ contcar["lattice"]
        mob_indices = np.where(mobile_mask)[0]
        for idx_a in mob_indices:
            mobile_atoms_list.append({
                "idx": int(idx_a) + 1,
                "label": contcar["atom_labels"][idx_a],
                "sp": contcar["atom_species"][idx_a],
                "z_final": float(cart_final[idx_a, 2]),
                "dx": float(d_cart[idx_a, 0]),
                "dy": float(d_cart[idx_a, 1]),
                "dz": float(d_cart[idx_a, 2]),
                "dr": float(dists[idx_a]),
            })

        sorted_mob = sorted(mobile_atoms_list, key=lambda x: x["z_final"], reverse=True)
        clusters = []
        for item in sorted_mob:
            if not clusters or abs(item["z_final"] - np.mean([x["z_final"] for x in clusters[-1]])) > 0.20:
                clusters.append([item])
            else:
                clusters[-1].append(item)

        for layer_num, cl in enumerate(clusters, start=1):
            sp_counts = {}
            for x in cl:
                sp_counts[x["sp"]] = sp_counts.get(x["sp"], 0) + 1
            comp = "".join(f"{k}{v}" for k, v in sp_counts.items())
            drs = np.array([x["dr"] for x in cl])
            dzs = np.array([x["dz"] for x in cl])
            mobile_layers.append({
                "layer": layer_num,
                "comp": comp,
                "n_atoms": len(cl),
                "z_mean": float(np.mean([x["z_final"] for x in cl])),
                "dz_mean": float(np.mean(dzs)),
                "rms_dr": float(np.sqrt(np.mean(drs ** 2))),
                "max_dr": float(np.max(drs)),
            })

    da = contcar["a"] - poscar["a"]
    db = contcar["b"] - poscar["b"]
    dc = contcar["c"] - poscar["c"]
    dv = contcar["volume"] - poscar["volume"]
    dv_pct = (dv / poscar["volume"]) * 100.0

    return {
        "max_disp": max_disp,
        "max_atom": max_atom,
        "rms_all": rms_all,
        "mean_all": mean_all,
        "rms_free": rms_free,
        "mean_free": mean_free,
        "max_xy": max_xy,
        "max_z": max_z,
        "rms_xy": rms_xy,
        "rms_z": rms_z,
        "per_species": per_species,
        "mobile_layers": mobile_layers,
        "mobile_atoms_list": mobile_atoms_list,
        "da": da,
        "db": db,
        "dc": dc,
        "dv": dv,
        "dv_pct": dv_pct,
    }


def analyze_bond_deviations(poscar, contcar):
    """Computes 1st-shell interatomic bond deviations (POSCAR -> CONTCAR) across periodic images."""
    if not poscar or not contcar:
        return None
    if poscar["total_atoms"] != contcar["total_atoms"]:
        return None

    n_atoms = poscar["total_atoms"]
    f_init = poscar["frac_coords"]
    f_final = contcar["frac_coords"]
    lat_init = poscar["lattice"]
    lat_final = contcar["lattice"]
    sp_list = poscar["atom_species"]
    labels = poscar["atom_labels"]
    mobile_mask = contcar["is_mobile"]
    filter_mobile = contcar["selective"] and (0 < contcar["free_atoms"] < n_atoms)

    shifts = np.array(
        [[nx, ny, nz] for nx in (-1, 0, 1) for ny in (-1, 0, 1) for nz in (-1, 0, 1)],
        dtype=float,
    )

    raw_pairs = {}
    for i in range(n_atoms):
        for j in range(i, n_atoms):
            if filter_mobile and not (mobile_mask[i] or mobile_mask[j]):
                continue

            sp1, sp2 = sp_list[i], sp_list[j]
            idx1 = poscar["species"].index(sp1)
            idx2 = poscar["species"].index(sp2)
            pair_name = f"{sp1}-{sp2}" if idx1 <= idx2 else f"{sp2}-{sp1}"

            df0 = f_init[j] - f_init[i]
            base_shift = -np.round(df0)
            all_shifts = shifts + base_shift

            d_vecs_init = (df0 + all_shifts) @ lat_init
            d_init = np.linalg.norm(d_vecs_init, axis=1)

            for s_idx, dist0 in enumerate(d_init):
                if dist0 < 0.4 or dist0 > 3.6:
                    continue
                sh = all_shifts[s_idx]
                if i == j:
                    sh_tuple = (int(round(sh[0])), int(round(sh[1])), int(round(sh[2])))
                    if sh_tuple <= (0, 0, 0):
                        continue

                df0_s = df0 + sh
                dff_s = f_final[j] - f_final[i] + sh
                d_vec_fin = (dff_s - np.round(dff_s - df0_s)) @ lat_final
                dist1 = float(np.linalg.norm(d_vec_fin))
                raw_pairs.setdefault(pair_name, []).append(
                    (float(dist0), dist1, f"{labels[i]}-{labels[j]}")
                )

    if not raw_pairs:
        return None

    ordered_names = []
    sp_order = poscar["species"]
    for a_idx in range(len(sp_order)):
        for b_idx in range(a_idx, len(sp_order)):
            pname = f"{sp_order[a_idx]}-{sp_order[b_idx]}"
            if pname in raw_pairs:
                ordered_names.append(pname)
    for pname in sorted(raw_pairs.keys()):
        if pname not in ordered_names:
            ordered_names.append(pname)

    results = []
    for pname in ordered_names:
        entries = raw_pairs[pname]
        d0_all = np.array([e[0] for e in entries])
        d_min = float(np.min(d0_all))
        shell = [e for e in entries if e[0] <= d_min + 0.35]
        if not shell:
            continue

        d0 = np.array([e[0] for e in shell])
        d1 = np.array([e[1] for e in shell])
        dd = d1 - d0
        abs_dd = np.abs(dd)

        max_i = int(np.argmax(abs_dd))
        mean0 = float(np.mean(d0))
        mean1 = float(np.mean(d1))
        mean_dd = float(np.mean(dd))
        pct_dd = (mean_dd / mean0) * 100.0 if mean0 > 0 else 0.0

        results.append({
            "pair": pname,
            "count": len(shell),
            "mean0": mean0,
            "mean1": mean1,
            "min1": float(np.min(d1)),
            "max1": float(np.max(d1)),
            "mean_dd": mean_dd,
            "rms_dd": float(np.sqrt(np.mean(dd ** 2))),
            "max_abs_dd": float(abs_dd[max_i]),
            "max_signed_dd": float(dd[max_i]),
            "max_pair_label": shell[max_i][2],
            "pct_dd": pct_dd,
        })

    return {"filtered_mobile": filter_mobile, "bonds": results} if results else None


def analyze_slab(struct):
    if not struct or struct["total_atoms"] < 2:
        return None
    z_frac = np.sort(struct["frac_coords"][:, 2] % 1.0)
    gaps = np.diff(z_frac)
    wrap_gap = (z_frac[0] + 1.0) - z_frac[-1]
    all_gaps = np.append(gaps, wrap_gap)

    max_idx = int(np.argmax(all_gaps))
    max_gap_frac = float(all_gaps[max_idx])
    vac_thickness = max_gap_frac * struct["height_c"]

    if vac_thickness < 5.0:
        return None

    slab_thickness = (1.0 - max_gap_frac) * struct["height_c"]
    if max_idx < len(gaps):
        vac_mid_frac = 0.5 * (z_frac[max_idx] + z_frac[max_idx + 1])
    else:
        vac_mid_frac = (0.5 * (z_frac[-1] + z_frac[0] + 1.0)) % 1.0

    return {
        "vac_thickness": vac_thickness,
        "slab_thickness": slab_thickness,
        "vac_mid_frac": vac_mid_frac,
    }


def parse_work_function(slab_info, e_fermi, locpot_path="LOCPOT"):
    if not slab_info or e_fermi is None:
        return None
    if not os.path.exists(locpot_path) or os.path.getsize(locpot_path) == 0:
        return None

    try:
        with open(locpot_path, "r", errors="ignore") as f:
            lines = f.readlines()

        coord_line_idx = None
        for i in range(5, min(15, len(lines))):
            tok = lines[i].strip()
            if tok and tok[0].upper() in ("D", "C") and not tok[0].isdigit():
                coord_line_idx = i
                break
        if coord_line_idx is None:
            return None

        counts_line = lines[coord_line_idx - 1].strip()
        if counts_line[0].upper() == "S":
            counts_line = lines[coord_line_idx - 2].strip()
        n_atoms = sum(int(x) for x in counts_line.split())

        grid_idx = coord_line_idx + 1 + n_atoms
        while grid_idx < len(lines) and not lines[grid_idx].strip():
            grid_idx += 1

        ngx, ngy, ngz = [int(x) for x in lines[grid_idx].split()[:3]]
        n_pts = ngx * ngy * ngz

        raw_blob = "".join(lines[grid_idx + 1 :])
        vals = np.fromstring(raw_blob, sep=" ", count=n_pts)
        if vals.size < n_pts:
            nums = re.findall(r"[-+]?\d*\.\d+(?:[eE][-+]?\d+)?", raw_blob)
            if len(nums) < n_pts:
                return None
            vals = np.array(nums[:n_pts], dtype=float)

        grid_3d = vals.reshape((ngz, ngy, ngx))
        planar_z = np.mean(grid_3d, axis=(1, 2))

        mid_k = int(round(slab_info["vac_mid_frac"] * ngz)) % ngz
        window = [planar_z[(mid_k + dk) % ngz] for dk in (-2, -1, 0, 1, 2)]
        e_vac = float(np.mean(window))
        vac_std = float(np.std(window))
        phi = e_vac - e_fermi

        return {"e_vac": e_vac, "vac_std": vac_std, "phi": phi}
    except Exception:
        return None


def parse_eigenval(eigenval_path="EIGENVAL"):
    if not os.path.exists(eigenval_path) or os.path.getsize(eigenval_path) == 0:
        return None

    try:
        with open(eigenval_path, "r", errors="ignore") as f:
            lines = [l.strip() for l in f if l.strip()]

        if len(lines) < 8:
            return None

        ispin = int(lines[0].split()[3])
        nelect, nkpts, nbands = [int(x) for x in lines[5].split()[:3]]

        energies = np.zeros((ispin, nkpts, nbands), dtype=float)
        occs = np.zeros((ispin, nkpts, nbands), dtype=float)

        idx = 6
        for k in range(nkpts):
            if idx + nbands >= len(lines):
                return None
            idx += 1
            for b in range(nbands):
                parts = lines[idx].split()
                if ispin == 1:
                    energies[0, k, b] = float(parts[1])
                    occs[0, k, b] = float(parts[2])
                else:
                    energies[0, k, b] = float(parts[1])
                    energies[1, k, b] = float(parts[2])
                    occs[0, k, b] = float(parts[3])
                    occs[1, k, b] = float(parts[4])
                idx += 1

        if np.any((occs > 0.05) & (occs < 0.95)):
            return {"is_metal": True, "ispin": ispin, "nelect": nelect, "nbands": nbands}

        spin_results = []
        for s in range(ispin):
            occ_mask = occs[s] >= 0.5
            unocc_mask = occs[s] < 0.5
            if not np.any(occ_mask) or not np.any(unocc_mask):
                return None
            vbm_idx = np.unravel_index(
                np.argmax(np.where(occ_mask, energies[s], -np.inf)), energies[s].shape
            )
            cbm_idx = np.unravel_index(
                np.argmin(np.where(unocc_mask, energies[s], np.inf)), energies[s].shape
            )
            vbm = float(energies[s][vbm_idx])
            cbm = float(energies[s][cbm_idx])
            eg = cbm - vbm
            gap_type = "Direct" if vbm_idx[0] == cbm_idx[0] else f"Indirect (k{vbm_idx[0]+1} -> k{cbm_idx[0]+1})"
            spin_results.append({
                "vbm": vbm,
                "cbm": cbm,
                "eg": eg,
                "type": gap_type,
                "k_vbm": int(vbm_idx[0]) + 1,
                "k_cbm": int(cbm_idx[0]) + 1,
            })

        overall_vbm = max(r["vbm"] for r in spin_results)
        overall_cbm = min(r["cbm"] for r in spin_results)
        overall_eg = overall_cbm - overall_vbm

        if overall_eg <= 1e-4:
            return {"is_metal": True, "ispin": ispin, "nelect": nelect, "nbands": nbands}

        return {
            "is_metal": False,
            "ispin": ispin,
            "nelect": nelect,
            "nbands": nbands,
            "overall_eg": overall_eg,
            "overall_vbm": overall_vbm,
            "overall_cbm": overall_cbm,
            "spins": spin_results,
        }
    except Exception:
        return None


def parse_dband_center(struct, doscar_path="DOSCAR"):
    if not struct or TRAPZ is None:
        return None
    if not os.path.exists(doscar_path) or os.path.getsize(doscar_path) == 0:
        return None

    try:
        with open(doscar_path, "r", errors="ignore") as f:
            lines = f.readlines()

        if len(lines) < 7:
            return None

        nions = int(lines[0].split()[0])
        if nions != struct["total_atoms"]:
            return None

        header6 = lines[5].split()
        nedos = int(float(header6[2]))
        e_fermi = float(header6[3])

        expected_min_lines = 6 + nedos + nions * (1 + nedos)
        if len(lines) < expected_min_lines:
            return None

        species_centers = {sp: [] for sp in struct["species"]}

        for ion_idx in range(nions):
            start = 6 + nedos + ion_idx * (1 + nedos) + 1
            block = np.loadtxt(lines[start : start + nedos])
            if block.ndim != 2:
                return None

            ncols = block.shape[1]
            e_rel = block[:, 0] - e_fermi

            if ncols == 4:
                d_dos = block[:, 3]
            elif ncols == 7:
                d_dos = block[:, 5] + block[:, 6]
            elif ncols in (10, 17):
                d_dos = np.sum(block[:, 5:10], axis=1)
            elif ncols in (19, 33):
                d_dos = np.sum(block[:, 9:19], axis=1)
            else:
                return None

            total_d = float(TRAPZ(d_dos, e_rel))
            if total_d > 0.1:
                center = float(TRAPZ(e_rel * d_dos, e_rel)) / total_d
                sp = struct["atom_species"][ion_idx]
                species_centers[sp].append(center)

        summary = []
        for sp in struct["species"]:
            vals = species_centers[sp]
            if vals:
                summary.append((sp, float(np.mean(vals)), float(np.min(vals)), float(np.max(vals))))

        return summary if summary else None
    except Exception:
        return None


def parse_bader(struct, zvals, acf_path="ACF.dat"):
    if not struct or not zvals or len(zvals) != len(struct["species"]):
        return None
    if not os.path.exists(acf_path) or os.path.getsize(acf_path) == 0:
        return None

    try:
        charges = []
        with open(acf_path, "r", errors="ignore") as f:
            for line in f:
                parts = line.split()
                if len(parts) >= 5 and parts[0].isdigit():
                    charges.append(float(parts[4]))

        if len(charges) != struct["total_atoms"]:
            return None

        results = []
        offset = 0
        for sp, cnt, zv in zip(struct["species"], struct["counts"], zvals):
            sub_q = [zv - c for c in charges[offset : offset + cnt]]
            results.append((sp, zv, float(np.mean(sub_q)), float(np.min(sub_q)), float(np.max(sub_q))))
            offset += cnt
        return results
    except Exception:
        return None


def parse_outcar(outcar_path="OUTCAR"):
    if not os.path.exists(outcar_path):
        return None

    data = {
        "n_ions": None,
        "titels": [],
        "zvals": [],
        "nkpts": None,
        "nelect": None,
        "nbands": None,
        "cores": None,
        "energies_sigma0": [],
        "energies_no_ent": [],
        "totens": [],
        "e_fermi": None,
        "pressure_kb": None,
        "magnetization": None,
        "dipole_moment": None,
        "dipole_corr_ev": None,
        "local_mag_moments": [],
        "max_force": None,
        "rms_force": None,
        "ionic_converged": False,
        "last_elec_converged": False,
        "last_elec_steps": 0,
        "elapsed_sec": None,
        "outcar_tags": {},
    }

    important_keys = {
        "ENCUT", "PREC", "EDIFF", "EDIFFG", "ISMEAR", "SIGMA",
        "IBRION", "ISIF", "NSW", "NELM", "ISPIN", "IVDW",
        "LDAU", "LDAUL", "LDAUU", "LDAUJ", "IDIPOL", "LDIPOL",
        "ALGO", "GGA", "METAGGA", "LASPH", "LREAL", "LORBIT"
    }

    with open(outcar_path, "r", errors="ignore") as f:
        lines = f.readlines()

    curr_elec_steps = 0
    i = 0
    while i < len(lines):
        line = lines[i]
        if "running on" in line and "total cores" in line:
            m = re.search(r"running on\s+(\d+)\s+total cores", line)
            if m:
                data["cores"] = int(m.group(1))
        elif "TITEL  =" in line:
            data["titels"].append(line.split("TITEL  =")[1].strip())
        elif re.match(r"^\s*ZVAL\s*=", line) and not data["zvals"]:
            data["zvals"] = [float(x) for x in line.split("=")[1].split()]
        elif "NIONS =" in line:
            data["n_ions"] = int(line.split("NIONS =")[1].split()[0])
        elif "NKPTS =" in line:
            m = re.search(r"NKPTS\s*=\s*(\d+)", line)
            if m:
                data["nkpts"] = int(m.group(1))
            m_nb = re.search(r"NBANDS\s*=\s*(\d+)", line)
            if m_nb:
                data["nbands"] = int(m_nb.group(1))
        elif "NELECT =" in line:
            m = re.search(r"NELECT\s*=\s*([-\d.]+)", line)
            if m:
                data["nelect"] = float(m.group(1))
        elif "-- Iteration" in line:
            m = re.search(r"Iteration\s+\d+\(\s*(\d+)\)", line)
            if m:
                step_num = int(m.group(1))
                if step_num == 1:
                    data["last_elec_converged"] = False
                curr_elec_steps = step_num
        elif "aborting loop because EDIFF is reached" in line:
            data["last_elec_converged"] = True
            data["last_elec_steps"] = curr_elec_steps
        elif "energy(sigma->0)" in line:
            val = float(line.split("energy(sigma->0)")[-1].replace("=", "").split()[0])
            data["energies_sigma0"].append(val)
            if not data["last_elec_converged"]:
                data["last_elec_steps"] = curr_elec_steps
        elif "energy  without entropy=" in line:
            val = float(line.split("energy  without entropy=")[1].split()[0])
            data["energies_no_ent"].append(val)
        elif "free  energy   TOTEN  =" in line:
            val = float(line.split("TOTEN  =")[1].split()[0])
            data["totens"].append(val)
        elif "E-fermi :" in line:
            data["e_fermi"] = float(line.split("E-fermi :")[1].split()[0])
        elif "external pressure =" in line:
            data["pressure_kb"] = float(line.split("external pressure =")[1].split()[0])
        elif "dipolmoment" in line:
            parts = line.split("dipolmoment")[1].split()
            if len(parts) >= 3:
                data["dipole_moment"] = [float(parts[0]), float(parts[1]), float(parts[2])]
        elif "dipol+quadrupol energy correction" in line:
            m_dc = re.search(r"([-\d.eE+]+)\s*eV", line)
            if m_dc:
                data["dipole_corr_ev"] = float(m_dc.group(1))
        elif "number of electron" in line and "magnetization" in line:
            m = re.search(r"magnetization\s+([-\d.]+)", line)
            if m:
                data["magnetization"] = float(m.group(1))
        elif line.strip() == "magnetization (x)" and data["n_ions"]:
            mags = []
            for j in range(i + 4, min(i + 4 + data["n_ions"], len(lines))):
                parts = lines[j].split()
                if len(parts) >= 5 and parts[0].isdigit():
                    mags.append(float(parts[-1]))
            if len(mags) == data["n_ions"]:
                data["local_mag_moments"] = mags
        elif "FORCES: max atom, RMS" in line:
            parts = line.split("FORCES: max atom, RMS")[1].split()
            if len(parts) >= 2:
                data["max_force"] = float(parts[0])
                data["rms_force"] = float(parts[1])
        elif "reached required accuracy" in line:
            data["ionic_converged"] = True
        elif "Elapsed time (sec):" in line:
            data["elapsed_sec"] = float(line.split("Elapsed time (sec):")[1].strip())
        else:
            for k in important_keys:
                if re.match(rf"^\s*{k}\s*=", line):
                    val = line.split("=", 1)[1].strip()
                    if k in ("LDAUL", "LDAUU", "LDAUJ"):
                        data["outcar_tags"][k] = val
                    else:
                        data["outcar_tags"][k] = val.split()[0]
        i += 1

    return data


def _format_inline_md(text):
    """Converts inline Markdown (`code`, **bold**, *italic*, escaped pipes) into clean HTML."""
    # Unescape markdown-escaped pipes inside table cells before HTML escaping
    text = text.replace(r"\|", "|")
    escaped = html.escape(text)
    escaped = re.sub(r"`([^`]+)`", r"<code>\1</code>", escaped)
    escaped = re.sub(r"\*\*([^*]+)\*\*", r"<strong>\1</strong>", escaped)
    escaped = re.sub(r"\*([^*]+)\*", r"<em>\1</em>", escaped)
    return escaped


def _split_md_row(line):
    """Splits a Markdown table row on unescaped '|' delimiters."""
    placeholder = "\x00PIPE\x00"
    temp = line.strip().strip("|").replace(r"\|", placeholder)
    return [cell.replace(placeholder, r"\|").strip() for cell in temp.split("|")]


def markdown_to_html(md_text, title="VASP Run Specifications"):
    """Converts the generated Markdown report into a standalone, Drive-friendly HTML document."""
    lines = md_text.splitlines()
    html_parts = []
    in_ul = False
    table_rows = []

    def flush_ul():
        nonlocal in_ul
        if in_ul:
            html_parts.append("</ul>")
            in_ul = False

    def flush_table():
        nonlocal table_rows
        if not table_rows:
            return
        html_parts.append('<div class="table-wrap"><table>')
        header_cells = _split_md_row(table_rows[0])
        html_parts.append("<thead><tr>")
        for cell in header_cells:
            html_parts.append(f"<th>{_format_inline_md(cell)}</th>")
        html_parts.append("</tr></thead><tbody>")

        # Skip separator row (index 1) if it matches |---|---|
        start_idx = 2 if len(table_rows) > 1 and re.match(r"^\|?[\s:-]+\|", table_rows[1]) else 1
        for row in table_rows[start_idx:]:
            cells = _split_md_row(row)
            html_parts.append("<tr>")
            for cell in cells:
                html_parts.append(f"<td>{_format_inline_md(cell)}</td>")
            html_parts.append("</tr>")
        html_parts.append("</tbody></table></div>")
        table_rows = []

    for line in lines:
        stripped = line.strip()

        if stripped.startswith("|") and stripped.endswith("|"):
            flush_ul()
            table_rows.append(stripped)
            continue
        else:
            flush_table()

        if not stripped:
            flush_ul()
            continue

        if stripped.startswith("# "):
            flush_ul()
            html_parts.append(f"<h1>{_format_inline_md(stripped[2:])}</h1>")
        elif stripped.startswith("## "):
            flush_ul()
            html_parts.append(f"<h2>{_format_inline_md(stripped[3:])}</h2>")
        elif stripped.startswith("### "):
            flush_ul()
            html_parts.append(f"<h3>{_format_inline_md(stripped[4:])}</h3>")
        elif stripped.startswith("- "):
            if not in_ul:
                html_parts.append("<ul>")
                in_ul = True
            html_parts.append(f"<li>{_format_inline_md(stripped[2:])}</li>")
        else:
            flush_ul()
            html_parts.append(f"<p>{_format_inline_md(stripped)}</p>")

    flush_table()
    flush_ul()

    body_content = "\n".join(html_parts)
    safe_title = html.escape(title)

    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="UTF-8">
<meta name="viewport" content="width=device-width, initial-scale=1.0">
<title>{safe_title}</title>
<style>
  :root {{
    --bg: #f8fafc;
    --card: #ffffff;
    --text: #0f172a;
    --muted: #475569;
    --border: #cbd5e1;
    --accent: #1d4ed8;
    --accent-soft: #eff6ff;
    --code-bg: #f1f5f9;
    --row-alt: #f8fafc;
  }}
  * {{
    box-sizing: border-box;
  }}
  body {{
    margin: 0;
    padding: 24px 16px;
    background-color: var(--bg);
    color: var(--text);
    font-family: -apple-system, BlinkMacSystemFont, "Segoe UI", Roboto, Helvetica, Arial, sans-serif;
    line-height: 1.55;
    font-size: 14px;
  }}
  .container {{
    max-width: 1050px;
    margin: 0 auto;
    background: var(--card);
    padding: 32px 36px;
    border-radius: 10px;
    border: 1px solid var(--border);
    box-shadow: 0 2px 8px rgba(15, 23, 42, 0.05);
  }}
  h1 {{
    margin-top: 0;
    margin-bottom: 20px;
    padding-bottom: 12px;
    border-bottom: 2px solid var(--accent);
    font-size: 1.65rem;
    color: var(--text);
  }}
  h2 {{
    margin-top: 28px;
    margin-bottom: 12px;
    padding: 6px 12px;
    background: var(--accent-soft);
    border-left: 4px solid var(--accent);
    font-size: 1.15rem;
    color: var(--text);
    border-radius: 0 4px 4px 0;
  }}
  h3 {{
    margin-top: 20px;
    margin-bottom: 8px;
    font-size: 1rem;
    color: var(--muted);
  }}
  ul {{
    margin: 8px 0 16px 0;
    padding-left: 22px;
  }}
  li {{
    margin-bottom: 6px;
  }}
  code {{
    font-family: "SFMono-Regular", Consolas, "Liberation Mono", Menlo, monospace;
    font-size: 0.9em;
    background: var(--code-bg);
    padding: 2px 5px;
    border-radius: 4px;
    color: #0f172a;
    border: 1px solid #e2e8f0;
  }}
  .table-wrap {{
    overflow-x: auto;
    margin: 12px 0 18px 0;
  }}
  table {{
    width: 100%;
    border-collapse: collapse;
    font-size: 13px;
  }}
  th, td {{
    border: 1px solid var(--border);
    padding: 8px 11px;
    text-align: left;
    vertical-align: top;
  }}
  th {{
    background: #1e293b;
    color: #ffffff;
    font-weight: 600;
    white-space: nowrap;
  }}
  tbody tr:nth-child(even) {{
    background: var(--row-alt);
  }}
  tbody tr:hover {{
    background: #f1f5f9;
  }}
  @media print {{
    body {{
      background: #ffffff;
      padding: 0;
    }}
    .container {{
      box-shadow: none;
      border: none;
      padding: 0;
      max-width: 100%;
    }}
  }}
</style>
</head>
<body>
  <div class="container">
    {body_content}
  </div>
</body>
</html>
"""


def build_report():
    folder_name = os.path.basename(os.getcwd())
    incar = parse_incar()
    kpts_str = parse_kpoints()
    poscar = parse_vasp_geom("POSCAR")
    contcar = parse_vasp_geom("CONTCAR")
    struct = contcar if contcar else poscar
    dev = compute_deviation(poscar, contcar)
    bond_dev = analyze_bond_deviations(poscar, contcar)
    out = parse_outcar()

    slab_info = analyze_slab(struct)
    wf_info = parse_work_function(slab_info, out["e_fermi"] if out else None)
    eig_info = parse_eigenval()
    dband_info = parse_dband_center(struct)
    bader_info = parse_bader(struct, out["zvals"] if out else [])

    lines = [f"# VASP Run Specifications: `{folder_name}`\n"]

    # 1. Convergence & Status
    lines.append("## 1. Convergence & Run Status\n")
    if out:
        nsw = int(float(incar.get("NSW", out["outcar_tags"].get("NSW", 0))))
        ibrion = int(float(incar.get("IBRION", out["outcar_tags"].get("IBRION", -1))))
        n_ionic = len(out["energies_sigma0"])
        is_static = (nsw == 0 or ibrion == -1)

        if is_static:
            ionic_status = "N/A (Static Single-Point Run)"
        elif out["ionic_converged"]:
            ionic_status = f"CONVERGED ({n_ionic} / {nsw} steps)"
        else:
            ionic_status = f"NOT CONVERGED ({n_ionic} / {nsw} steps)"

        elec_status = (
            f"CONVERGED ({out['last_elec_steps']} SCF steps)"
            if out["last_elec_converged"]
            else f"NOT CONVERGED ({out['last_elec_steps']} SCF steps)"
        )

        runtime_str = (
            f"{out['elapsed_sec']:.1f} s ({out['elapsed_sec']/3600:.2f} hr)"
            if out["elapsed_sec"] is not None
            else "Still running / Incomplete OUTCAR"
        )

        lines.append(f"- **Ionic Relaxation:** {ionic_status}")
        lines.append(f"- **Final Electronic SCF:** {elec_status}")
        if out["max_force"] is not None:
            lines.append(f"- **Final Residual Forces:** Max = `{out['max_force']:.5f}` eV/A | RMS = `{out['rms_force']:.5f}` eV/A")
        if out["pressure_kb"] is not None:
            lines.append(f"- **External Pressure:** `{out['pressure_kb']:.2f}` kB")
        lines.append(f"- **MPI Cores / Wall Time:** `{out['cores'] or 'N/A'}` cores | {runtime_str}")
    else:
        lines.append("- *No `OUTCAR` found in this directory.*")

    # 2. Energies & Electronic Structure (eV and Rydberg)
    lines.append("\n## 2. Energies & Electronic Structure\n")
    if out and out["energies_sigma0"]:
        e_final = out["energies_sigma0"][-1]
        e_first = out["energies_sigma0"][0]
        de_ev = e_final - e_first
        n_atoms = out["n_ions"] or (struct["total_atoms"] if struct else 1)

        lines.append("| Metric | eV | Rydberg (Ry) |")
        lines.append("|---|---|---|")
        lines.append(
            f"| **Final `energy(sigma->0)`** | `{e_final:.6f}` eV (`{e_final / n_atoms:.6f}` eV/atom) | "
            f"`{e_final * EV_TO_RY:.6f}` Ry (`{(e_final / n_atoms) * EV_TO_RY:.6f}` Ry/atom) |"
        )
        if out["energies_no_ent"]:
            e_ne = out["energies_no_ent"][-1]
            lines.append(f"| **Final `energy without entropy`** | `{e_ne:.6f}` eV | `{e_ne * EV_TO_RY:.6f}` Ry |")
        if out["totens"]:
            e_tot = out["totens"][-1]
            lines.append(f"| **Final `TOTEN` (free energy)** | `{e_tot:.6f}` eV | `{e_tot * EV_TO_RY:.6f}` Ry |")
        lines.append(
            f"| **Step 1 `energy(sigma->0)`** | `{e_first:.6f}` eV (`Delta E = {de_ev:+.6f}` eV) | "
            f"`{e_first * EV_TO_RY:.6f}` Ry (`Delta E = {de_ev * EV_TO_RY:+.6f}` Ry) |"
        )
        if out["e_fermi"] is not None:
            ef = out["e_fermi"]
            lines.append(f"| **Fermi Energy (`E-fermi`)** | `{ef:.4f}` eV | `{ef * EV_TO_RY:.5f}` Ry |")
        if wf_info:
            lines.append(
                f"| **Work Function (`LOCPOT`)** | `Phi = {wf_info['phi']:.4f}` eV (`E_vac = {wf_info['e_vac']:.4f}` eV) | "
                f"`Phi = {wf_info['phi'] * EV_TO_RY:.5f}` Ry (`E_vac = {wf_info['e_vac'] * EV_TO_RY:.5f}` Ry) |"
            )
        if out["nelect"] is not None and out["nbands"] is not None:
            lines.append(f"| **Valence Electrons / Bands** | `NELECT = {out['nelect']:.1f}` | `NBANDS = {out['nbands']}` |")

        if eig_info:
            if eig_info["is_metal"]:
                lines.append("| **Bandgap (`EIGENVAL`)** | `0.000 eV` (Metallic) | `0.000 Ry` |")
            else:
                lines.append(
                    f"| **Bandgap (`EIGENVAL`)** | **`{eig_info['overall_eg']:.4f}` eV** (VBM `{eig_info['overall_vbm']:.4f}`, CBM `{eig_info['overall_cbm']:.4f}`) | "
                    f"**`{eig_info['overall_eg'] * EV_TO_RY:.5f}` Ry** |"
                )
                if eig_info["ispin"] == 2:
                    s_up, s_dn = eig_info["spins"]
                    lines.append(
                        f"| **Spin-Resolved Gaps (`EIGENVAL`)** | Up: `{s_up['eg']:.4f}` eV ({s_up['type']}) / Down: `{s_dn['eg']:.4f}` eV ({s_dn['type']}) | "
                        f"Up: `{s_up['eg'] * EV_TO_RY:.5f}` Ry / Down: `{s_dn['eg'] * EV_TO_RY:.5f}` Ry |"
                    )
                else:
                    s0 = eig_info["spins"][0]
                    lines.append(f"| **Gap Character (`EIGENVAL`)** | {s0['type']} | — |")

        if dband_info:
            db_ev = " | ".join(f"`{sp}`: `{avg:+.3f}` eV" for sp, avg, _, _ in dband_info)
            db_ry = " | ".join(f"`{sp}`: `{avg * EV_TO_RY:+.4f}` Ry" for sp, avg, _, _ in dband_info)
            lines.append(f"| **`d`-Band Center (`E - E_F`, `DOSCAR`)** | {db_ev} | {db_ry} |")
        lines.append("")
    else:
        lines.append("- *No energy entries parsed from `OUTCAR`.*")

    # 3. Crystal / Slab Geometry & Surface Diagnostics
    lines.append("\n## 3. Structure & Cell Geometry\n")
    if struct:
        comp_str = ", ".join(f"{s}: {n}" for s, n in zip(struct["species"], struct["counts"]))
        lines.append(f"- **Source File:** `{struct['source']}` (`{struct['title']}`)")
        lines.append(f"- **Formula & Atoms:** `{struct['formula']}` ({struct['total_atoms']} atoms — {comp_str})")
        if struct["selective"]:
            lines.append(f"- **Selective Dynamics:** Enabled (`{struct['free_atoms']}` mobile `T`, `{struct['frozen_atoms']}` frozen `F`)")
        else:
            lines.append("- **Selective Dynamics:** Disabled (all atoms free)")
        lines.append(f"- **Lattice Lengths:** `a = {struct['a']:.6f}` A | `b = {struct['b']:.6f}` A | `c = {struct['c']:.6f}` A")
        lines.append(f"- **Lattice Angles:** `alpha = {struct['alpha']:.2f}` deg | `beta = {struct['beta']:.2f}` deg | `gamma = {struct['gamma']:.2f}` deg")
        lines.append(f"- **Cell Volume:** `{struct['volume']:.4f}` A^3 (`{struct['vol_per_atom']:.4f}` A^3/atom)")
        lines.append(f"- **In-Plane Area (`|a x b|`):** `{struct['area_ab']:.4f}` A^2")

        if slab_info:
            lines.append(
                f"- **Slab & Vacuum Thickness:** Slab = `{slab_info['slab_thickness']:.3f}` A | "
                f"Vacuum = `{slab_info['vac_thickness']:.3f}` A"
            )
        if out and out["dipole_moment"] is not None:
            dx, dy, dz = out["dipole_moment"]
            dip_str = f"`[{dx:+.4f}, {dy:+.4f}, {dz:+.4f}]` e*A"
            if out["dipole_corr_ev"] is not None:
                dip_str += f" (correction = `{out['dipole_corr_ev']:+.6f}` eV / `{out['dipole_corr_ev'] * EV_TO_RY:+.6f}` Ry)"
            lines.append(f"- **Net Dipole Moment:** {dip_str}")
    else:
        lines.append("- *Neither `CONTCAR` nor `POSCAR` found.*")

    # 4. Structural & Bond Deviation (POSCAR -> CONTCAR) — Fully Tabular
    if dev:
        lines.append("\n## 4. Structural & Interatomic Deviation (`POSCAR` -> `CONTCAR`)\n")
        lines.append("| Displacement Metric | Result |")
        lines.append("|---|---|")
        lines.append(f"| **Max Atomic Displacement** | `{dev['max_disp']:.5f}` A (`{dev['max_atom']}`) |")
        if struct["selective"] and struct["frozen_atoms"] > 0:
            lines.append(f"| **Mobile Atoms (`T`) Displacement** | RMS = `{dev['rms_free']:.5f}` A \\| Mean = `{dev['mean_free']:.5f}` A |")
            lines.append(f"| **All Atoms Displacement** | RMS = `{dev['rms_all']:.5f}` A \\| Mean = `{dev['mean_all']:.5f}` A |")
        else:
            lines.append(f"| **All Atoms Displacement** | RMS = `{dev['rms_all']:.5f}` A \\| Mean = `{dev['mean_all']:.5f}` A |")
        if slab_info:
            lines.append(
                f"| **In-Plane vs. Out-of-Plane (`T`)** | Max `d_xy = {dev['max_xy']:.5f}` A (RMS `{dev['rms_xy']:.5f}` A) \\| "
                f"Max `\\|d_z\\| = {dev['max_z']:.5f}` A (RMS `{dev['rms_z']:.5f}` A) |"
            )
        sp_summary = " \\| ".join(
            f"`{sp}`: max `{mx:.4f}` A, RMS `{rms:.4f}` A"
            for sp, mx, rms in dev["per_species"]
        )
        lines.append(f"| **By Species (`T`)** | {sp_summary} |")
        lines.append(
            f"| **Cell Parameter Change** | `da = {dev['da']:+.5f}` A \\| `db = {dev['db']:+.5f}` A \\| "
            f"`dc = {dev['dc']:+.5f}` A \\| `dV = {dev['dv']:+.4f}` A^3 (`{dev['dv_pct']:+.2f}%`) |"
        )
        lines.append("")

        # 4a. First-shell bond length deviations
        if bond_dev:
            scope_note = "involving moving (`T`) layers" if bond_dev["filtered_mobile"] else "all 1st-shell pairs"
            lines.append(f"\n### 4a. Nearest-Neighbor Bond Deviations ({scope_note})\n")
            lines.append("| Pair | Bonds | `POSCAR` Mean (A) | `CONTCAR` Mean (A) | `CONTCAR` Range (A) | Mean `Δd` (A) | RMS `Δd` (A) | Max `Δd` (A) | `% Change` |")
            lines.append("|---|---|---|---|---|---|---|---|---|")
            for b in bond_dev["bonds"]:
                lines.append(
                    f"| **{b['pair']}** | {b['count']} | `{b['mean0']:.4f}` | `{b['mean1']:.4f}` | "
                    f"`{b['min1']:.4f}–{b['max1']:.4f}` | `{b['mean_dd']:+.5f}` | `{b['rms_dd']:.5f}` | "
                    f"`{b['max_signed_dd']:+.5f}` (`{b['max_pair_label']}`) | `{b['pct_dd']:+.2f}%` |"
                )
            lines.append("")

        # 4b. Moving atomic z-planes
        if dev["mobile_layers"]:
            lines.append("\n### 4b. Moving Surface Atomic Planes (`T`) Breakdown (Top to Bottom)\n")
            lines.append("| Plane | Composition | Mean `z` (A) | Mean `Δz` (A) | RMS `Δr` (A) | Max `Δr` (A) |")
            lines.append("|---|---|---|---|---|---|")
            for ml in dev["mobile_layers"]:
                lines.append(
                    f"| Plane {ml['layer']} | `{ml['comp']}` ({ml['n_atoms']} atoms) | `{ml['z_mean']:.3f}` | "
                    f"`{ml['dz_mean']:+.5f}` | `{ml['rms_dr']:.5f}` | `{ml['max_dr']:.5f}` |"
                )
            lines.append("")

        # 4c. Individual moving atoms
        if dev["mobile_atoms_list"] and len(dev["mobile_atoms_list"]) <= 36:
            lines.append("\n### 4c. Individual Moving Atoms (`T`) Displacements\n")
            lines.append("| Atom | `Δx` (A) | `Δy` (A) | `Δz` (A) | Total `Δr` (A) |")
            lines.append("|---|---|---|---|---|")
            for ma in sorted(dev["mobile_atoms_list"], key=lambda x: x["z_final"], reverse=True):
                lines.append(
                    f"| `{ma['label']}` (#{ma['idx']}) | `{ma['dx']:+.5f}` | `{ma['dy']:+.5f}` | "
                    f"`{ma['dz']:+.5f}` | `{ma['dr']:.5f}` |"
                )
            lines.append("")

    # 5. Magnetism, DFT+U & Bader Charges
    has_mag = out and (out["magnetization"] is not None or out["local_mag_moments"])
    ldau_active = str(incar.get("LDAU", out["outcar_tags"].get("LDAU", "F"))).upper().startswith(("T", ".T"))
    has_u = ldau_active and struct is not None
    if has_mag or has_u or bader_info:
        lines.append("\n## 5. Magnetism, DFT+U & Charge Analysis\n")
        if out and out["magnetization"] is not None:
            lines.append(f"- **Total Cell Magnetization:** `{out['magnetization']:.4f}` mu_B")
        if out and out["local_mag_moments"] and struct:
            mag_arr = np.array(out["local_mag_moments"])
            mag_parts = []
            offset = 0
            for sp, cnt in zip(struct["species"], struct["counts"]):
                sub = mag_arr[offset : offset + cnt]
                mag_parts.append(f"`{sp}`: mean `{np.mean(sub):+.3f}` (min `{np.min(sub):+.3f}`, max `{np.max(sub):+.3f}`)")
                offset += cnt
            lines.append("- **Local Magnetic Moments (`mu_B`):** " + " | ".join(mag_parts))
        if has_u:
            raw_u = incar.get("LDAUU", out["outcar_tags"].get("LDAUU", "")).split()
            raw_j = incar.get("LDAUJ", out["outcar_tags"].get("LDAUJ", "")).split()
            raw_l = incar.get("LDAUL", out["outcar_tags"].get("LDAUL", "")).split()
            if len(raw_u) >= len(struct["species"]):
                u_parts = []
                for idx_s, sp in enumerate(struct["species"]):
                    u_val = float(raw_u[idx_s])
                    j_val = float(raw_j[idx_s]) if idx_s < len(raw_j) else 0.0
                    l_val = int(float(raw_l[idx_s])) if idx_s < len(raw_l) else -1
                    if l_val >= 0 or (u_val - j_val) > 0:
                        u_parts.append(f"`{sp}`: `U_eff = {u_val - j_val:.2f}` eV (`U={u_val:.2f}`, `J={j_val:.2f}`, `l={l_val}`)")
                if u_parts:
                    lines.append("- **Hubbard DFT+U Mapping:** " + " | ".join(u_parts))
        if bader_info:
            bader_parts = [
                f"`{sp}` (`ZVAL={zv:.1f}`): mean `{avg:+.3f} e` (range `{mn:+.3f}` to `{mx:+.3f}`)"
                for sp, zv, avg, mn, mx in bader_info
            ]
            lines.append("- **Net Bader Charges (`ACF.dat`):** " + " | ".join(bader_parts))

    # 6. K-Points & Pseudopotentials
    lines.append("\n## 6. K-Points & Pseudopotentials\n")
    nkpts = out["nkpts"] if out and out["nkpts"] else "N/A"
    lines.append(f"- **KPOINTS:** {kpts_str} (Irreducible `NKPTS` = `{nkpts}`)")
    if out and out["titels"]:
        lines.append("- **POTCAR (`TITEL`):** " + ", ".join(f"`{t}`" for t in out["titels"]))

    # 7. Key INCAR Parameters
    lines.append("\n## 7. Key DFT / INCAR Parameters\n")
    merged_tags = {}
    if out:
        merged_tags.update(out["outcar_tags"])
    merged_tags.update(incar)

    if merged_tags:
        lines.append("| Tag | Value |")
        lines.append("|---|---|")
        for k in sorted(merged_tags.keys()):
            val = merged_tags[k]
            if k == "ENCUT":
                try:
                    ev_cut = float(val)
                    val = f"{val} eV ({ev_cut * EV_TO_RY:.2f} Ry)"
                except ValueError:
                    pass
            lines.append(f"| `{k}` | `{val}` |")
        lines.append("")
    else:
        lines.append("- *No `INCAR` tags found.*")

    report_text = "\n".join(lines) + "\n"
    out_md = f"{folder_name}_specs.md"
    with open(out_md, "w", encoding="utf-8") as f:
        f.write(report_text)

    out_html = f"{folder_name}_specs.html"
    html_report = markdown_to_html(report_text, title=f"VASP Run Specifications: {folder_name}")
    with open(out_html, "w", encoding="utf-8") as f:
        f.write(html_report)

    print(report_text)
    print(f"[Saved Markdown report to {os.path.abspath(out_md)}]")
    print(f"[Saved HTML report to {os.path.abspath(out_html)}]")


if __name__ == "__main__":
    build_report()