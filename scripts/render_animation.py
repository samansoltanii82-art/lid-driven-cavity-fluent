"""Render the transient frames as a smooth animation: vorticity field + tracer particles.

Usage:  python render_animation.py results/transient_re1000_n128 [sub]

- The Fluent frames are interpolated onto a regular grid (with the wall velocities added).
- Between two Fluent frames the field is blended linearly in time, giving `sub` video
  frames per saved snapshot, so the motion is smooth at 60 fps.
- ~2500 massless tracers are advected with RK2 through the interpolated field and drawn
  with short fading trails.
Writes <dir>/../cavity_re{Re}_animation.mp4 (1080x1080, H.264) and a lighter .gif.
"""
import glob
import os
import shutil
import subprocess
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.tri as mtri
from matplotlib.animation import FFMpegWriter
from matplotlib.collections import LineCollection

FFMPEG = shutil.which("ffmpeg") or r"C:\Users\saman\AppData\Local\Microsoft\WinGet\Packages\Gyan.FFmpeg_Microsoft.Winget.Source_8wekyb3d8bbwe\ffmpeg-9.0.2-full_build\bin\ffmpeg.exe"
plt.rcParams["animation.ffmpeg_path"] = FFMPEG

G = 241                                  # regular grid points per side
xs = np.linspace(0, 1, G)
XX, YY = np.meshgrid(xs, xs)


def read_meta(d):
    m = dict(l.strip().split("=") for l in open(os.path.join(d, "meta.txt")) if "=" in l)
    return float(m["Re"]), float(m["frame_dt"])


def make_gridder(x, y):
    """Triangulation of cell centres + wall points; returns f(u, v) -> (U, V) on the grid."""
    nb = 200
    s = np.linspace(0, 1, nb)
    bx = np.r_[s, s, np.zeros(nb), np.ones(nb)]
    by = np.r_[np.zeros(nb), np.ones(nb), s, s]
    bu = np.r_[np.zeros(nb), np.where((s > 0) & (s < 1), 1.0, 0.0), np.zeros(2 * nb)]
    tri = mtri.Triangulation(np.r_[x, bx], np.r_[y, by])

    def grid(u, v):
        U = mtri.LinearTriInterpolator(tri, np.r_[u, bu])(XX, YY).filled(0.0)
        V = mtri.LinearTriInterpolator(tri, np.r_[v, np.zeros(4 * nb)])(XX, YY).filled(0.0)
        return U, V
    return grid


def bilinear(F, px, py):
    gx = np.clip(px, 0, 1) * (G - 1); gy = np.clip(py, 0, 1) * (G - 1)
    i = np.minimum(gx.astype(int), G - 2); j = np.minimum(gy.astype(int), G - 2)
    fx, fy = gx - i, gy - j
    return (F[j, i] * (1 - fx) * (1 - fy) + F[j, i + 1] * fx * (1 - fy)
            + F[j + 1, i] * (1 - fx) * fy + F[j + 1, i + 1] * fx * fy)


def vorticity(U, V):
    h = xs[1] - xs[0]
    return np.gradient(V, h, axis=1) - np.gradient(U, h, axis=0)


if __name__ == "__main__":
    d = os.path.abspath(sys.argv[1])
    sub = int(sys.argv[2]) if len(sys.argv) > 2 else 3
    Re, fdt = read_meta(d)
    files = sorted(glob.glob(os.path.join(d, "frame_*.npz")))
    f0 = np.load(files[0])
    grid = make_gridder(f0["x"], f0["y"])
    print(f"{len(files)} snapshots, {sub} video frames each")

    # ---- figure: 1080 x 1080, dark, clean
    BG = "#0b0f19"
    fig = plt.figure(figsize=(6, 6), dpi=180, facecolor=BG)
    ax = fig.add_axes([0.10, 0.05, 0.80, 0.77])
    ax.set_facecolor(BG); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.set_aspect("equal")
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_color("#c9d1e0"); sp.set_linewidth(1.2)
    ax.spines["top"].set_color("#ffb347"); ax.spines["top"].set_linewidth(3)
    W = 6.0                                           # vorticity colour range
    img = ax.imshow(np.zeros((G, G)), origin="lower", extent=(0, 1, 0, 1), cmap="RdBu_r",
                    vmin=-W, vmax=W, interpolation="bicubic", alpha=0.85)
    lc = LineCollection([], colors="white", linewidths=0.6)
    ax.add_collection(lc)
    fig.text(0.08, 0.93, "Lid-driven cavity flow", color="white", fontsize=15, weight="bold")
    fig.text(0.08, 0.895, f"Re = {Re:.0f}  ·  Ansys Fluent 2026 R1  ·  laminar, transient spin-up",
             color="#aab4c8", fontsize=8.5)
    ax.annotate("", xy=(0.70, 1.035), xytext=(0.30, 1.035), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-|>", color="#ffb347", lw=1.5))
    ax.text(0.5, 1.055, "moving lid  U", transform=ax.transAxes, ha="center",
            color="#ffb347", fontsize=8)
    ttxt = fig.text(0.92, 0.93, "", color="white", fontsize=11, ha="right", family="monospace")
    fig.text(0.92, 0.025, "colour: vorticity  ·  dots: tracer particles", color="#7c869a",
             fontsize=7, ha="right")

    # ---- particles
    rng = np.random.default_rng(1)
    NP, TRAIL = 2600, 7
    px, py = rng.uniform(0.01, 0.99, NP), rng.uniform(0.01, 0.99, NP)
    hist = np.repeat(np.c_[px, py][None], TRAIL, axis=0)      # (TRAIL, NP, 2)
    fade = np.linspace(0.0, 0.9, TRAIL - 1)

    out_mp4 = os.path.join(os.path.dirname(d), f"cavity_re{Re:.0f}_animation.mp4")
    writer = FFMpegWriter(fps=60, codec="libx264", bitrate=9000,
                          extra_args=["-pix_fmt", "yuv420p", "-preset", "slow"])
    Ua, Va = grid(f0["u"], f0["v"])
    with writer.saving(fig, out_mp4, dpi=180):
        for k in range(1, len(files)):
            fk = np.load(files[k])
            Ub, Vb = grid(fk["u"], fk["v"])
            for m in range(sub):
                a0, a1 = m / sub, (m + 0.5) / sub
                U = (1 - a0) * Ua + a0 * Ub; V = (1 - a0) * Va + a0 * Vb
                Um = (1 - a1) * Ua + a1 * Ub; Vm = (1 - a1) * Va + a1 * Vb
                h = fdt / sub
                # RK2 (midpoint) advection, 2 sub-steps per video frame
                for _ in range(2):
                    hh = h / 2
                    mx = px + 0.5 * hh * bilinear(U, px, py)
                    my = py + 0.5 * hh * bilinear(V, px, py)
                    px = np.clip(px + hh * bilinear(Um, mx, my), 0.002, 0.998)
                    py = np.clip(py + hh * bilinear(Vm, mx, my), 0.002, 0.998)
                hist = np.roll(hist, -1, axis=0); hist[-1] = np.c_[px, py]
                segs = np.stack([hist[:-1], hist[1:]], axis=2).reshape(-1, 2, 2)
                alpha = np.repeat(fade, NP)
                lc.set_segments(segs)
                lc.set_color(np.c_[np.ones((len(alpha), 3)), alpha])
                img.set_data(vorticity(U, V))
                ttxt.set_text(f"t·U/L = {(k - 1 + a0) * fdt:5.1f}")
                writer.grab_frame(facecolor=BG)
            Ua, Va = Ub, Vb
            if k % 25 == 0:
                print(f"  rendered {k}/{len(files) - 1}", flush=True)
    print("saved", out_mp4)

    gif = out_mp4.replace(".mp4", ".gif")
    vf = "fps=30,scale=600:-1:flags=lanczos,split[a][b];[a]palettegen=max_colors=160[p];[b][p]paletteuse=dither=bayer:bayer_scale=4"
    subprocess.run([FFMPEG, "-y", "-loglevel", "error", "-i", out_mp4, "-vf", vf, gif], check=True)
    print("saved", gif)
