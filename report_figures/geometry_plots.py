"""Geometry plots for the report (Figures 1 and 2), from the repo's openmc_microPWR.build_model.

Same views as Abdullah's plots (pin cell, 17x17 assembly, core x-y slice, core x-z slice), redrawn with
fixed material colours, readable fonts and print-sized images. All rods inserted (ACI), as in pin_plot.py
and the report's Figure 1 caption. Colours (used in the report captions):
    UO2 red, helium gap yellow, Zircaloy-4 grey, water light blue, B4C black.

Run from the repo root inside the OpenMC container:
    python report_figures/geometry_plots.py
Writes report_figures/{pin_cell,assembly_xy,core_xy,core_xz}.png
"""
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from openmc_microPWR import build_model, PITCH, N  # noqa: E402

plt.rcParams.update({"font.size": 14, "axes.labelsize": 15, "xtick.labelsize": 13, "ytick.labelsize": 13})

model = build_model(state="CZP", rods="ACI", enr=13.0)
by_name = {m.name: m for m in model.materials}
COLOURS = {"UO2": (214, 39, 40), "He gap": (255, 217, 47), "Zircaloy-4": (140, 140, 140),
           "H2O": (158, 202, 225), "B4C": (0, 0, 0)}   # RGB 0-255 (OpenMC plot colours)
colors = {}
for name, mat in by_name.items():
    if name in COLOURS:
        colors[mat] = COLOURS[name]
missing = [n for n, m in by_name.items() if m not in colors]
if missing:
    raise SystemExit(f"no colour for materials: {missing}")

root = model.geometry.root_universe
pin_u = next(u for u in model.geometry.get_all_universes().values() if u.name == "fuel pin")
a_pitch = N * PITCH

views = [
    ("pin_cell.png", pin_u, dict(origin=(0, 0, 0), width=(PITCH, PITCH), pixels=(700, 700), basis="xy")),
    ("assembly_xy.png", root, dict(origin=(0, 0, 0), width=(a_pitch, a_pitch), pixels=(1400, 1400), basis="xy")),
    ("core_xy.png", root, dict(origin=(0, 0, 0), width=(160.0, 160.0), pixels=(2400, 2400), basis="xy")),
    ("core_xz.png", root, dict(origin=(0, 0, 0), width=(160.0, 160.0), pixels=(2000, 2000), basis="xz")),
]
for fname, univ, kw in views:
    fig, ax = plt.subplots(figsize=(4.3, 4.3))
    univ.plot(axes=ax, color_by="material", colors=colors, **kw)
    b = kw["basis"]
    ax.set_xlabel(f"{b[0]} (cm)")
    ax.set_ylabel(f"{b[1]} (cm)")
    ax.set_title("")
    fig.tight_layout()
    out = os.path.join(HERE, fname)
    fig.savefig(out, dpi=300)
    plt.close(fig)
    print("wrote", out)
