"""
Makes the 2D cylinder mesh with Gmsh and saves it in Fluent's own mesh format.

    python mesh/make_mesh.py --level medium            # -> mesh/cylinder_medium.msh
    python mesh/make_mesh.py --level fine --show       # also open the Gmsh window to look at it

Then in Fluent (2D):  File > Read > Mesh...  and pick the .msh file.

Why a converter? Gmsh can't save Fluent's format directly, so this script
asks Gmsh (through its Python package, `pip install gmsh`) for the nodes,
cells and named boundaries, and writes the Fluent file itself. The format is
plain text and documented in the Fluent User's Guide (appendix "Mesh File
Format"). The zones come out named inlet, outlet, top, bottom, cylinder and
fluid, with sensible default types, so Fluent recognises them straight away.

Two Fluent rules the writer has to respect:
  * numbers in the headers and in the face lists are hexadecimal
  * for each face (n0 -> n1) the cell on the left is c0 and the cell on the
    right is c1; on a boundary c1 = 0 (no cell outside the domain)
"""

import argparse
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
LEVELS = {"coarse": 1, "medium": 2, "fine": 3}

# Fluent boundary-condition type codes (Fluent User's Guide, mesh file format)
BC_CODE = {"interior": 2, "wall": 3, "velocity-inlet": 10, "pressure-outlet": 5, "symmetry": 7}
ZONE_TYPE = {"inlet": "velocity-inlet", "outlet": "pressure-outlet", "top": "symmetry",
             "bottom": "symmetry", "cylinder": "wall"}


def mesh_with_gmsh(level, show=False):
    """Run Gmsh on cylinder.geo. Returns node coordinates, cells and boundary edges."""
    import gmsh

    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.parser.setNumber("level", [LEVELS[level]])
    gmsh.merge(str(HERE / "cylinder.geo"))
    gmsh.model.mesh.generate(2)
    if show:
        gmsh.fltk.run()

    tags, coords, _ = gmsh.model.mesh.getNodes()
    xy = coords.reshape(-1, 3)[:, :2]
    node_xy = dict(zip(tags.tolist(), map(tuple, xy)))

    cells = []  # list of node-tag tuples (3 for triangles, 4 for quads)
    types, _, node_lists = gmsh.model.mesh.getElements(dim=2)
    for etype, nodes in zip(types, node_lists):
        n_per = {2: 3, 3: 4}[etype]  # gmsh type 2 = triangle, 3 = quad
        cells += [tuple(c) for c in nodes.reshape(-1, n_per).tolist()]

    boundaries = {}  # name -> list of (node a, node b)
    for dim, tag in gmsh.model.getPhysicalGroups(dim=1):
        name = gmsh.model.getPhysicalName(dim, tag)
        edges = []
        for curve in gmsh.model.getEntitiesForPhysicalGroup(dim, tag):
            _, _, nl = gmsh.model.mesh.getElements(dim=1, tag=curve)
            edges += [tuple(e) for e in nl[0].reshape(-1, 2).tolist()]
        boundaries[name] = edges
    gmsh.finalize()
    return node_xy, cells, boundaries


def build_faces(node_xy, cells, boundaries):
    """Turn cells into Fluent faces with the right c0 / c1 on each side.

    Every cell is first put in counter-clockwise order. Walking round a
    counter-clockwise cell, the cell is always on the LEFT of each edge,
    which is exactly Fluent's c0.
    """
    ccw_cells = []
    for c in cells:
        p = np.array([node_xy[n] for n in c])
        area = 0.5 * np.sum(p[:, 0] * np.roll(p[:, 1], -1) - np.roll(p[:, 0], -1) * p[:, 1])
        ccw_cells.append(c if area > 0 else c[::-1])

    edge_owner = {}  # (a, b) directed edge -> cell index on its left (1-based)
    for i, c in enumerate(ccw_cells, start=1):
        for a, b in zip(c, c[1:] + c[:1]):
            edge_owner[(a, b)] = i

    interior, boundary_edges = [], {}
    for (a, b), left in edge_owner.items():
        right = edge_owner.get((b, a))
        if right is None:
            boundary_edges[frozenset((a, b))] = (a, b, left)
        elif left < right:  # store each interior face once
            interior.append((a, b, left, right))

    zones = {}
    for name, edges in boundaries.items():
        zone_faces = []
        for e in edges:
            a, b, left = boundary_edges.pop(frozenset(e))
            zone_faces.append((a, b, left, 0))
        zones[name] = zone_faces
    if boundary_edges:
        raise RuntimeError(f"{len(boundary_edges)} boundary faces aren't in any named boundary")
    return ccw_cells, interior, zones


def write_fluent_msh(path, node_xy, cells, interior, zones):
    # renumber nodes 1..N in the order Fluent will see them
    used = sorted({n for c in cells for n in c})
    new_id = {old: i for i, old in enumerate(used, start=1)}
    n_nodes, n_cells = len(used), len(cells)
    n_faces = len(interior) + sum(len(f) for f in zones.values())

    lines = [
        '(0 "2D cylinder mesh written by mesh/make_mesh.py from a Gmsh mesh")',
        "(0 \"Dimensions:\")",
        "(2 2)",
        f"(10 (0 1 {n_nodes:x} 0 2))",
        f"(12 (0 1 {n_cells:x} 0))",
        f"(13 (0 1 {n_faces:x} 0))",
        "(0 \"Nodes:\")",
        f"(10 (1 1 {n_nodes:x} 1 2)(",
    ]
    lines += [f"{node_xy[n][0]:.12e} {node_xy[n][1]:.12e}" for n in used]
    lines.append("))")

    # cells: zone 2, element type 0 = mixed, then 1 (triangle) or 3 (quad) per cell
    lines.append(f"(0 \"Cells:\")")
    lines.append(f"(12 (2 1 {n_cells:x} 1 0)(")
    kinds = ["1" if len(c) == 3 else "3" for c in cells]
    lines += [" ".join(kinds[i:i + 40]) for i in range(0, len(kinds), 40)]
    lines.append("))")

    zone_ids = {"fluid": 2, "interior-fluid": 3}
    first = 1
    blocks = [("interior-fluid", "interior", interior)]
    blocks += [(name, ZONE_TYPE.get(name, "wall"), faces) for name, faces in zones.items()]
    lines.append("(0 \"Faces:\")")
    for k, (name, ztype, faces) in enumerate(blocks):
        zid = 3 + k
        zone_ids[name] = zid
        last = first + len(faces) - 1
        # face type 2 = linear (2 nodes per face)
        lines.append(f"(13 ({zid:x} {first:x} {last:x} {BC_CODE[ztype]:x} 2)(")
        lines += [f"{new_id[a]:x} {new_id[b]:x} {c0:x} {c1:x}" for a, b, c0, c1 in faces]
        lines.append("))")
        first = last + 1

    lines.append("(0 \"Zones:\")")
    lines.append("(45 (2 fluid fluid)())")
    for name, ztype, _ in blocks:
        lines.append(f"(45 ({zone_ids[name]:x} {ztype} {name})())")

    Path(path).write_text("\n".join(lines) + "\n")
    return n_nodes, n_cells, n_faces


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--level", choices=LEVELS, default="medium")
    ap.add_argument("--show", action="store_true", help="open the Gmsh window to look at the mesh")
    ap.add_argument("-o", "--output", help="output file (default: mesh/cylinder_<level>.msh)")
    args = ap.parse_args()

    node_xy, cells, boundaries = mesh_with_gmsh(args.level, args.show)
    cells, interior, zones = build_faces(node_xy, cells, boundaries)
    out = Path(args.output) if args.output else HERE / f"cylinder_{args.level}.msh"
    n_nodes, n_cells, n_faces = write_fluent_msh(out, node_xy, cells, interior, zones)

    n_quads = sum(len(c) == 4 for c in cells)
    print(f"{args.level} mesh: {n_cells} cells ({100 * n_quads / n_cells:.0f} % quads), "
          f"{n_nodes} nodes, {n_faces} faces")
    for name, faces in zones.items():
        print(f"  {name:9s} {ZONE_TYPE.get(name, 'wall'):16s} {len(faces)} faces")
    print(f"wrote {out}  ->  in Fluent: File > Read > Mesh")


if __name__ == "__main__":
    main()
