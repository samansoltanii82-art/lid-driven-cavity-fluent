"""Write a structured 2D quad mesh of the unit lid-driven cavity in Fluent ASCII (.msh) format.

Grid: N x N cells on [0,1] x [0,1], with mild tanh clustering towards all four walls
(where the velocity gradients are steepest).

Zones:  2 fluid | 3 interior | 4 wall 'lid' (y = 1) | 5 wall 'walls' (other three sides)

Fluent face rule (2D): each face is written as  n0 n1 c_right c_left ; walking from n0
to n1, c_right lies on the right. Boundary faces have c_left = 0, so every boundary face is
oriented with the fluid cell on its right. All indices are hexadecimal in this format.

Usage:  python make_mesh.py N [beta] [outfile]
"""
import sys
import numpy as np


def stretched(n, beta):
    """n+1 points on [0,1], clustered to both ends (beta = 0 -> uniform)."""
    xi = np.linspace(0.0, 1.0, n + 1)
    if beta <= 0:
        return xi
    return 0.5 * (1.0 + np.tanh(beta * (2.0 * xi - 1.0)) / np.tanh(beta))


def write_mesh(N, beta, path):
    s = stretched(N, beta)
    nn, nc = (N + 1) ** 2, N * N

    node = lambda i, j: j * (N + 1) + i + 1          # 1-based node id
    cell = lambda i, j: j * N + i + 1                # 1-based cell id
    h = lambda k: format(k, "x")

    interior, lid, walls = [], [], []
    # vertical interior faces (x = s[i]), going +y: right cell = (i, j)
    for j in range(N):
        for i in range(1, N):
            interior.append((node(i, j), node(i, j + 1), cell(i, j), cell(i - 1, j)))
    # horizontal interior faces (y = s[j]), going +x: right cell = (i, j-1)
    for j in range(1, N):
        for i in range(N):
            interior.append((node(i, j), node(i + 1, j), cell(i, j - 1), cell(i, j)))
    # lid (y = 1), going +x: right = below
    for i in range(N):
        lid.append((node(i, N), node(i + 1, N), cell(i, N - 1), 0))
    # bottom (y = 0), going -x: right = above
    for i in range(N):
        walls.append((node(i + 1, 0), node(i, 0), cell(i, 0), 0))
    # left (x = 0), going +y: right = +x
    for j in range(N):
        walls.append((node(0, j), node(0, j + 1), cell(0, j), 0))
    # right (x = 1), going -y: right = -x
    for j in range(N):
        walls.append((node(N, j + 1), node(N, j), cell(N - 1, j), 0))

    nf = len(interior) + len(lid) + len(walls)
    with open(path, "w", newline="\n") as f:
        f.write(f'(0 "Lid-driven cavity {N}x{N}, tanh beta={beta}")\n(2 2)\n')
        f.write(f"(10 (0 1 {h(nn)} 0 2))\n(12 (0 1 {h(nc)} 0))\n(13 (0 1 {h(nf)} 0))\n")
        f.write(f"(10 (1 1 {h(nn)} 1 2)(\n")
        for j in range(N + 1):
            for i in range(N + 1):
                f.write(f"{s[i]:.12e} {s[j]:.12e}\n")
        f.write("))\n")
        f.write(f"(12 (2 1 {h(nc)} 1 3))\n")
        start = 1
        for zid, bctype, faces in ((3, 2, interior), (4, 3, lid), (5, 3, walls)):
            end = start + len(faces) - 1
            f.write(f"(13 ({h(zid)} {h(start)} {h(end)} {h(bctype)} 2)(\n")
            # Fluent reads c0 as the cell on the LEFT of n0->n1 (right-hand rule, normal
            # pointing out of c0 towards c1). Our lists use the opposite convention, so swap
            # the two nodes; otherwise every cell gets a negative volume.
            f.writelines(f"{h(fc[1])} {h(fc[0])} {h(fc[2])} {h(fc[3])}\n" for fc in faces)
            f.write("))\n")
            start = end + 1
        f.write("(45 (2 fluid fluid)())\n(45 (3 interior interior-fluid)())\n")
        f.write("(45 (4 wall lid)())\n(45 (5 wall walls)())\n")
    dmin = np.diff(s).min()
    print(f"{path}: {nc} cells, {nn} nodes, {nf} faces, wall spacing {dmin:.2e}, "
          f"centre spacing {np.diff(s).max():.2e}")


if __name__ == "__main__":
    N = int(sys.argv[1])
    beta = float(sys.argv[2]) if len(sys.argv) > 2 else 1.2
    out = sys.argv[3] if len(sys.argv) > 3 else f"cavity_{N}.msh"
    write_mesh(N, beta, out)
