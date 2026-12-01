"""Set up and solve the steady 2D lid-driven cavity in the running Fluent GUI session.

Usage:  python run_case.py N Re [iterations]

Physics (non-dimensional by choice of units):
    L = 1 m, U_lid = 1 m/s, rho = 1 kg/m3  ->  Re = rho*U*L/mu  ->  mu = 1/Re
    Laminar, incompressible, steady (Re <= 1000 is well below the ~8000 where the
    2D cavity stops having a steady solution).
Numerics: pressure-based coupled solver, second-order pressure and momentum.
Output:   results/re{Re}_n{N}.cas.h5/.dat.h5 and results/re{Re}_n{N}_cells.npz
          (cell-centre x, y, u, v, p for post-processing in Python).
"""
import os
import sys
import numpy as np
from connect import get_solver, ROOT


def setup(st, N, Re):
    st.file.read_mesh(file_name=os.path.join(ROOT, "mesh", f"cavity_{N}.msh"))

    # 1. Physics model: laminar flow, no turbulence model
    st.setup.models.viscous.model = "laminar"

    # 2. Fluid: rho = 1, mu = 1/Re  (we change viscosity, not speed, to set Re)
    air = st.setup.materials.fluid["air"]
    air.density.option = "constant"
    air.density.value = 1.0
    air.viscosity.option = "constant"
    air.viscosity.value = 1.0 / Re

    # 3. Boundary conditions: lid slides at 1 m/s in +x; other walls no-slip (default)
    lid = st.setup.boundary_conditions.wall["lid"].momentum
    lid.wall_motion = "Moving Wall"
    lid.relative = False                     # absolute velocity
    lid.velocity_spec = "Translational"      # speed + direction
    lid.speed.value = 1.0
    lid.direction = [1.0, 0.0]

    # 4. Solver: coupled pressure-velocity, 2nd-order space
    m = st.solution.methods
    m.p_v_coupling.flow_scheme = "Coupled"
    m.spatial_discretization.discretization_scheme = {
        "pressure": "second-order", "mom": "second-order-upwind"}
    # Fluent's default pseudo-time stepping (global time step) is kept: fast and robust
    # once the mesh is valid.

    # 5. Convergence: residuals down to 1e-6
    for eq in ("continuity", "x-velocity", "y-velocity"):
        st.solution.monitor.residual.equations[eq].absolute_criteria = 1e-6

    # 6. Start from rest
    st.solution.initialization.initialization_type = "standard"
    st.solution.initialization.standard_initialize()


def export_cells(s, path):
    svd = s.fields.solution_variable_data
    get = lambda v: np.asarray(svd.get_data(variable_name=v, zone_names=["fluid"])["fluid"])
    xy = get("SV_CENTROID").reshape(-1, 2)
    np.savez(path, x=xy[:, 0], y=xy[:, 1], u=get("SV_U"), v=get("SV_V"), p=get("SV_P"))


if __name__ == "__main__":
    N, Re = int(sys.argv[1]), float(sys.argv[2])
    iters = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
    tag = f"re{int(Re)}_n{N}"
    s = get_solver()
    st = s.settings
    setup(st, N, Re)
    print(f"[{tag}] set up, iterating (max {iters}) ...", flush=True)
    st.solution.run_calculation.iterate(iter_count=iters)
    out = os.path.join(ROOT, "results")
    st.file.write_case_data(file_name=os.path.join(out, tag))
    export_cells(s, os.path.join(out, f"{tag}_cells.npz"))
    print(f"[{tag}] done -> results/{tag}.*", flush=True)
