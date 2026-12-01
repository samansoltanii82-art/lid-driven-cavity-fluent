"""Transient spin-up of the cavity from rest, for the animation.

Usage:  python run_transient.py N Re t_end dt steps_per_frame

The lid starts moving impulsively at t = 0 with the fluid at rest; we march in time with
the 2nd-order implicit scheme and save a snapshot of the cell field every few steps to
results/transient_re{Re}_n{N}/frame_####.npz  (x, y, u, v, p, t).
"""
import os
import sys
import numpy as np
from connect import get_solver, ROOT
from run_case import setup, export_cells

if __name__ == "__main__":
    N, Re, t_end, dt, spf = int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]), \
        float(sys.argv[4]), int(sys.argv[5])
    out = os.path.join(ROOT, "results", f"transient_re{int(Re)}_n{N}")
    os.makedirs(out, exist_ok=True)

    s = get_solver()
    st = s.settings
    setup(st, N, Re)                                   # same physics as the steady case
    st.setup.general.solver.time = "unsteady-2nd-order"
    st.solution.run_calculation.transient_controls.time_step_size = dt
    st.solution.initialization.standard_initialize()   # fluid at rest

    n_frames = int(round(t_end / (dt * spf)))
    with open(os.path.join(out, "meta.txt"), "w") as f:
        f.write(f"N={N}\nRe={Re}\ndt={dt}\nframe_dt={dt * spf}\nn_frames={n_frames}\n")
    export_cells(s, os.path.join(out, "frame_0000.npz"))
    for k in range(1, n_frames + 1):
        st.solution.run_calculation.dual_time_iterate(time_step_count=spf, max_iter_per_step=10)
        f = os.path.join(out, f"frame_{k:04d}.npz")
        export_cells(s, f)
        if k % 25 == 0:
            print(f"frame {k}/{n_frames}  t = {k * spf * dt:.2f}", flush=True)
    st.setup.general.solver.time = "steady"            # leave the session as we found it
    print("done ->", out)
