import sys

poscar = open("POSCAR").readlines()
sd_idx = next(i for i, l in enumerate(poscar) if l.strip().lower().startswith("s"))
n_ions = sum(int(x) for x in poscar[sd_idx - 1].split())
free = [[x == "T" for x in l.split()[3:6]] for l in poscar[sd_idx + 2 : sd_idx + 2 + n_ions]]

blocks = open("OUTCAR").read().split("TOTAL-FORCE (eV/Angst)")[1:]
for step, b in enumerate(blocks, 1):
    rows = [r.split() for r in b.splitlines()[2 : 2 + n_ions] if len(r.split()) >= 6]
    if len(rows) < n_ions:
        continue
    max_f, max_atom = max(
        (abs(float(val)), idx + 1)
        for idx, row in enumerate(rows)
        for val, ok in zip(row[3:6], free[idx])
        if ok
    )
    print(f"Step {step:2d}: max free force = {max_f:.5f} eV/A (atom {max_atom:2d}) | target < 0.01030")