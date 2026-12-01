"""Compare centreline velocities from a Fluent run with Ghia, Ghia & Shin (1982).

Usage:  python compare_ghia.py Re N [N2 N3 ...]     (several N -> mesh study on one plot)
Prints RMS error vs Ghia and writes results/compare_re{Re}.png
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from connect import ROOT


def centrelines(path, n=201):
    d = np.load(path)
    tri = mtri.Triangulation(d["x"], d["y"])
    s = np.linspace(0, 1, n)
    half = np.full(n, 0.5)
    u = np.ma.filled(mtri.LinearTriInterpolator(tri, d["u"])(half, s), np.nan)
    v = np.ma.filled(mtri.LinearTriInterpolator(tri, d["v"])(s, half), np.nan)
    # cell centres don't reach the walls: add the wall values (u = 1 on lid, 0 elsewhere)
    ok_u, ok_v = ~np.isnan(u), ~np.isnan(v)
    su = np.r_[0, s[ok_u], 1]; u = np.r_[0, u[ok_u], 1]
    sv = np.r_[0, s[ok_v], 1]; v = np.r_[0, v[ok_v], 0]
    return su, u, sv, v


if __name__ == "__main__":
    Re = int(sys.argv[1]); Ns = [int(a) for a in sys.argv[2:]]
    gu = pd.read_csv(os.path.join(ROOT, "data", "ghia1982_u_vertical_centerline.csv"))
    gv = pd.read_csv(os.path.join(ROOT, "data", "ghia1982_v_horizontal_centerline.csv"))
    fig, ax = plt.subplots(1, 2, figsize=(10, 4.5))
    for N in Ns:
        su, u, sv, v = centrelines(os.path.join(ROOT, "results", f"re{Re}_n{N}_cells.npz"))
        eu = np.sqrt(np.mean((np.interp(gu["y"], su, u) - gu[f"u_Re{Re}"]) ** 2))
        ev = np.sqrt(np.mean((np.interp(gv["x"], sv, v) - gv[f"v_Re{Re}"]) ** 2))
        print(f"Re={Re} N={N}: RMS error u={eu:.4f}  v={ev:.4f}  (lid speed = 1)")
        ax[0].plot(u, su, label=f"Fluent {N}×{N}")
        ax[1].plot(sv, v, label=f"Fluent {N}×{N}")
    ax[0].plot(gu[f"u_Re{Re}"], gu["y"], "ko", mfc="none", label="Ghia et al. (1982)")
    ax[1].plot(gv["x"], gv[f"v_Re{Re}"], "ko", mfc="none", label="Ghia et al. (1982)")
    ax[0].set(xlabel="u / U", ylabel="y / L", title="u along vertical centreline (x = 0.5)")
    ax[1].set(xlabel="x / L", ylabel="v / U", title="v along horizontal centreline (y = 0.5)")
    for a in ax:
        a.grid(alpha=0.3); a.legend(fontsize=8)
    fig.suptitle(f"Lid-driven cavity, Re = {Re}: Ansys Fluent vs benchmark")
    fig.tight_layout()
    out = os.path.join(ROOT, "results", f"compare_re{Re}.png")
    fig.savefig(out, dpi=200)
    print("saved", out)
