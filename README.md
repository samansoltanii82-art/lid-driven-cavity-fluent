# 2D Lid-Driven Cavity — CFD Validation with Ansys Fluent

![Re = 1000 spin-up from rest](media/cavity_re1000_animation.gif)

*Re = 1000: the lid starts moving at t = 0 and drives the fluid at rest into one large vortex.
Colour = vorticity, white dots = tracer particles. [Full-quality video (MP4)](media/cavity_re1000_animation.mp4)*

## Goal

Before a CFD set-up is trusted on a real problem, it should reproduce a known answer.
This project reproduces the classic benchmark of **Ghia, Ghia & Shin (1982)**: a square cavity
filled with fluid, whose top wall (the lid) slides at constant speed.

## Set-up

| | |
|---|---|
| Solver | Ansys Fluent 2026 R1 (Student), pressure-based, coupled, scripted with PyFluent (Python) |
| Geometry | Unit square, L = 1 m |
| Physics | Incompressible, laminar (the 2D cavity flow stays steady and laminar up to Re ≈ 8000) |
| Reynolds number | Re = ρUL/μ with ρ = 1, U = 1 m/s, so μ = 1/Re → Re = 100, 400, 1000 |
| Boundary conditions | Lid: u = 1 m/s; other three walls: no-slip |
| Numerics | Second-order pressure and second-order upwind momentum; residuals converged to 10⁻⁶ |
| Mesh | Structured quads, tanh-clustered towards the walls, 32² to 256² cells, written by my own Python mesh generator |
| Transient run | Second-order implicit time stepping, Δt = 0.02, t = 0 → 30 (L/U units), 128² mesh |

## Inside Ansys Fluent

The case set up and solved in Ansys Fluent 2026 R1 (Student): outline tree, boundary
conditions (the moving `lid` and the no-slip `walls`) and the velocity field at Re = 1000.

![Fluent window: velocity contour at Re = 1000](figures/fluent_window_contour.png)

Convergence: the scaled residuals fall to about 10⁻⁶ for continuity in about 300 iterations.

![Fluent window: scaled residuals](figures/fluent_window_residuals.png)

Pictures exported directly from Fluent (Re = 1000, 128² mesh):

| Mesh (clustered towards the walls) | Velocity magnitude | Streamlines (stream function) |
|---|---|---|
| ![mesh](figures/fluent_mesh.png) | ![velocity](figures/fluent_velocity_contour.png) | ![streamlines](figures/fluent_streamlines.png) |

## Results

Centreline velocities compared with Ghia et al. (RMS error as a fraction of the lid speed):

| Re | Mesh | u error | v error |
|---|---|---|---|
| 100 | 32² → 256² | 0.2–0.3 % | 0.4–0.5 % |
| 400 | 128², 256² | 0.2 % | 0.3 %* |
| 1000 | 128², 256² | 0.4 % | 0.8–0.9 % |

\*One tabulated Ghia point (Re = 400, x = 0.9063) does not follow the smooth curve through its
neighbouring points; it is excluded here (with it, the v error is 3.7 %).

![Re = 1000 validation](figures/compare_re1000.png)
![Re = 100 mesh study](figures/compare_re100.png)

**Mesh independence:** at Re = 100, all four meshes from 32² to 256² give practically the same
centreline profiles, so the results do not depend on the mesh.

**Spin-up at Re = 1000:** the vortex forms in the top-right corner, grows, and moves towards the
centre. By t = 30 the flow is within about 2 % of the steady solution.

![Snapshots of the spin-up](figures/spinup_snapshots.png)

## A bug worth mentioning

The first runs at Re = 400 and 1000 diverged. Fluent's mesh check reported **non-positive volume
for every cell**: my mesh writer stored each face's two nodes in the opposite order from Fluent's
convention, so all face normals pointed the wrong way. Re = 100 happened to converge anyway, which
hid the problem. After fixing the node order, every case converged with Fluent's default settings
(Re = 1000 in about 300 iterations).

## How the animation was made

Fluent saved the cell-centre velocity field every 0.1 time units (301 snapshots). In Python, each
snapshot is interpolated onto a regular grid, vorticity is computed by finite differences, and
about 2,600 massless tracer particles are advected through the time-interpolated velocity field
with an RK2 scheme. Frames are drawn with matplotlib and encoded with ffmpeg.

## Files

```
scripts/make_mesh.py         structured mesh -> Fluent .msh
scripts/run_case.py          steady case: python run_case.py N Re
scripts/run_transient.py     spin-up: python run_transient.py 128 1000 30 0.02 5
scripts/compare_ghia.py      validation plots and errors
scripts/render_animation.py  animation (MP4 + GIF)
scripts/fluent_pictures.py   mesh, contour and streamline pictures exported from Fluent
data/                        Ghia et al. (1982) centreline data
```

Python scripts were written with AI assistance (Claude); the simulations were run and
checked in Ansys Fluent.

## Reference

U. Ghia, K. N. Ghia, C. T. Shin, *High-Re solutions for incompressible flow using the
Navier–Stokes equations and a multigrid method*, J. Comput. Phys. 48 (1982) 387–411.
