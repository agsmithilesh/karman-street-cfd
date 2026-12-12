"""
Reads a Fluent .msh file back in and checks it, without needing Fluent:

  * every cell is closed (it has as many faces as corners)
  * every face has c0 on its left and c1 on its right (Fluent's rule), so
    boundary normals point out of the domain
  * total area = rectangle minus the cylinder
  * lists the zones and how many faces each has

    python mesh/check_fluent_mesh.py mesh/cylinder_medium.msh
    python mesh/check_fluent_mesh.py mesh/cylinder_medium.msh --plot results/mesh_zoom.png
"""

import argparse
import re
from collections import defaultdict

import numpy as np


def read_fluent_msh(path):
    text = open(path).read()
    nodes, faces, zone_names = None, [], {}
    # sections look like "(10 (header)(\n body \n))"
    for m in re.finditer(r"\((10|13) \(([0-9a-fA-F ]+)\)\(\n(.*?)\)\)", text, re.S):
        kind, header, body = m.group(1), m.group(2).split(), m.group(3)
        if kind == "10":
            nodes = np.array([[float(v) for v in line.split()] for line in body.strip().splitlines()])
        else:
            zone = int(header[0], 16)
            for line in body.strip().splitlines():
                n0, n1, c0, c1 = (int(v, 16) for v in line.split())
                faces.append((zone, n0, n1, c0, c1))
    for m in re.finditer(r"\(45 \((\w+) ([\w-]+) ([\w-]+)\)\(\)\)", text):
        zone_names[int(m.group(1), 16)] = (m.group(2), m.group(3))
    return nodes, faces, zone_names


def check(path, plot=None):
    nodes, faces, zones = read_fluent_msh(path)
    cell_faces = defaultdict(list)
    for f in faces:
        cell_faces[f[3]].append(f)
        if f[4]:
            cell_faces[f[4]].append(f)

    # cell centroid = mean of its nodes
    cell_nodes = defaultdict(set)
    for _, n0, n1, c0, c1 in faces:
        for c in (c0, c1):
            if c:
                cell_nodes[c].update((n0, n1))
    centroid = {c: nodes[[n - 1 for n in ns]].mean(axis=0) for c, ns in cell_nodes.items()}

    bad_cells = [c for c, fs in cell_faces.items() if c and len(fs) != len(cell_nodes[c])]
    bad_faces = 0
    area = 0.0
    for _, n0, n1, c0, c1 in faces:
        p0, p1 = nodes[n0 - 1], nodes[n1 - 1]
        normal = np.array([p1[1] - p0[1], -(p1[0] - p0[0])])  # r x k: points to the right of n0 -> n1
        mid = 0.5 * (p0 + p1)
        target = centroid[c1] if c1 else mid
        if np.dot(target - centroid[c0], normal) <= 0:
            bad_faces += 1
        # area by the divergence theorem: sum over faces of (x . n)/2, counted from each side
        area += 0.5 * np.dot(mid, normal) * (1 if c1 == 0 else 0)

    expected = 40 * 20 - np.pi * 0.25
    print(f"{path}: {len(nodes)} nodes, {len(cell_nodes)} cells, {len(faces)} faces")
    for zid, (ztype, name) in sorted(zones.items()):
        n = sum(1 for f in faces if f[0] == zid)
        print(f"  zone {zid}: {name:15s} {ztype:16s} {n} faces")
    print(f"  open cells: {len(bad_cells)},  faces with wrong c0/c1 side: {bad_faces}")
    print(f"  area = {area:.4f} m^2 (expected {expected:.4f})")
    ok = not bad_cells and bad_faces == 0 and abs(area - expected) < 0.01
    print("  mesh looks OK" if ok else "  PROBLEM with the mesh")

    if plot:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.collections import LineCollection

        fig, axes = plt.subplots(1, 2, figsize=(14, 4.5), gridspec_kw={"width_ratios": [2, 1]})
        segs = [(nodes[f[1] - 1], nodes[f[2] - 1]) for f in faces]
        for ax, (xl, yl) in zip(axes, [((-10, 30), (-10, 10)), ((-1.2, 1.8), (-1.0, 1.0))]):
            ax.add_collection(LineCollection(segs, linewidths=0.2, colors="k"))
            ax.set_xlim(*xl)
            ax.set_ylim(*yl)
            ax.set_aspect("equal")
        axes[0].set_title("whole domain")
        axes[1].set_title("near the cylinder")
        fig.tight_layout()
        fig.savefig(plot, dpi=200)
        print(f"  picture saved to {plot}")
    return ok


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("msh")
    ap.add_argument("--plot")
    args = ap.parse_args()
    raise SystemExit(0 if check(args.msh, args.plot) else 1)
