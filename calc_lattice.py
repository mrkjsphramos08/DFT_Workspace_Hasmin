import numpy as np

with open("01_bulk_vasp/CONTCAR", "r") as f:
    lines = [line.strip() for line in f if line.strip()]

scale = float(lines[1])
a = np.array([float(x) for x in lines[2].split()[:3]])
b = np.array([float(x) for x in lines[3].split()[:3]])
c = np.array([float(x) for x in lines[4].split()[:3]])

if scale < 0:
    vol_raw = abs(np.dot(a, np.cross(b, c)))
    scale = (abs(scale) / vol_raw) ** (1.0 / 3.0)

a, b, c = a * scale, b * scale, c * scale

len_a = np.linalg.norm(a)
len_b = np.linalg.norm(b)
len_c = np.linalg.norm(c)
volume = abs(np.dot(a, np.cross(b, c)))

alpha = np.degrees(np.arccos(np.dot(b, c) / (len_b * len_c)))
beta = np.degrees(np.arccos(np.dot(a, c) / (len_a * len_c)))
gamma = np.degrees(np.arccos(np.dot(a, b) / (len_a * len_b)))

print(f"a (A)       : {len_a:.6f}")
print(f"b (A)       : {len_b:.6f}")
print(f"c (A)       : {len_c:.6f}")
print(f"Angles (deg): alpha={alpha:.2f}, beta={beta:.2f}, gamma={gamma:.2f}")
print(f"Volume (A^3): {volume:.6f}")