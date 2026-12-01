"""Export pictures rendered by Fluent itself (mesh, filled contours, streamlines).

Usage:  python fluent_pictures.py      (with the Re=1000, 128x128 case loaded in the session)
Writes results/fluent_*.png

In 2D the interior face zone is a set of lines, so filled contours are drawn with the
display TUI, which colours the fluid cell zone.
"""
import os
from connect import get_solver, ROOT

OUT = os.path.join(ROOT, "results")


def save(s, name, w=1600, h=1600):
    pic = s.settings.results.graphics.picture
    pic.use_window_resolution = False
    pic.x_resolution = w
    pic.y_resolution = h
    pic.color_mode = "color"
    path = os.path.join(OUT, f"fluent_{name}.png")
    pic.save_picture(file_name=path)
    print("saved", path)


if __name__ == "__main__":
    s = get_solver()
    tui = s.execute_tui

    # 1. mesh (all zones)
    g = s.settings.results.graphics
    g.mesh["mesh"] = {"surfaces_list": ["interior-fluid", "lid", "walls"]}
    g.mesh["mesh"].display()
    save(s, "mesh")

    # 2. velocity magnitude, filled and smooth
    tui("/display/set/contours/node-values? yes")
    tui("/display/set/contours/filled-contours yes")
    tui("/display/set/contours/n-contour 40")
    tui("/display/contour velocity-magnitude , ,")
    save(s, "velocity_contour")

    # 3. pressure, filled
    tui("/display/contour pressure , ,")
    save(s, "pressure_contour")

    # 4. streamlines = lines of constant stream function
    tui("/display/set/contours/filled-contours no")
    tui("/display/set/contours/n-contour 30")
    tui("/display/contour stream-function , ,")
    save(s, "streamlines")
    tui("/display/set/contours/filled-contours yes")
