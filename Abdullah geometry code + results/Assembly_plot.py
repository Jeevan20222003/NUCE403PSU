# Assembly_plot.py — pin cell + 17x17 assembly geometry (X-Y and X-Z), with legends
import openmc
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from openmc_microPWR import build_model

STATE, RODS, ENR = "CZP", "ACI", 13.00
model = build_model(state=STATE, rods=RODS, enr=ENR)
ru = model.geometry.root_universe

# OpenMC needs RGB tuples (0-255), NOT hex strings
SPEC = [
    ("fuel",(214,39,40)),   ("uo2",(214,39,40)),     # UO2 red
    ("gap",(255,211,32)),   ("heli",(255,211,32)),   # He gap yellow
    ("clad",(153,153,153)), ("zirc",(153,153,153)),  # Zr-4 grey
    ("water",(166,206,227)),("h2o",(166,206,227)),    # water light blue
    ("b4c",(0,0,0)),        ("boron",(0,0,0)),         # B4C black
]
colors = {}
for mat in model.geometry.get_all_materials().values():
    name = (mat.name or "").lower()
    for key, col in SPEC:
        if key in name:
            colors[mat] = col
            break

def legend(ax, items):
    handles = [mpatches.Patch(facecolor=c, edgecolor="black", label=l)
               for c, l in items]
    ax.legend(handles=handles, loc="center left", bbox_to_anchor=(1.02, 0.5),
              frameon=True, fontsize=9, title="Material")

# legend patches use hex (matplotlib accepts hex) — same colors as above
PIN  = [("#d62728","UO\u2082 fuel"), ("#ffd320","He gap"),
        ("#999999","Zircaloy-4 clad"), ("#a6cee3","Water")]
FULL = PIN + [("#000000","B\u2084C control rod")]

span   = 17 * 1.26
height = 160.0

# --- pin cell ---
fig, ax = plt.subplots(figsize=(7.5, 7.5))
ru.plot(origin=(1.26, 0, 0), width=(1.3, 1.3), pixels=(1000, 1000),
        basis="xy", color_by="material", colors=colors, axes=ax)
ax.set_xlabel("X Position (cm)"); ax.set_ylabel("Y Position (cm)")
ax.set_title(f"Micro-PWR Pin Cell: {STATE}, {ENR} wt%")
legend(ax, PIN)
fig.savefig("pin_cell.png", dpi=300, bbox_inches="tight")
print("saved pin_cell.png")

# --- assembly X-Y ---
fig, ax = plt.subplots(figsize=(7.5, 7.5))
ru.plot(origin=(0, 0, 0), width=(span, span), pixels=(1500, 1500),
        basis="xy", color_by="material", colors=colors, axes=ax)
ax.set_xlabel("X Position (cm)"); ax.set_ylabel("Y Position (cm)")
ax.set_title(f"Micro-PWR Assembly (X-Y): {STATE}, rods {RODS}, {ENR} wt%")
legend(ax, FULL)
fig.savefig("assembly_xy.png", dpi=300, bbox_inches="tight")
print("saved assembly_xy.png")

# --- assembly X-Z ---
fig, ax = plt.subplots(figsize=(7.5, 7.5))
ru.plot(origin=(0, 0, 0), width=(160, 160), pixels=(1500, 1500),
        basis="xz", color_by="material", colors=colors, axes=ax)
ax.set_xlabel("X Position (cm)"); ax.set_ylabel("Z Position (cm)")
ax.set_title(f"Micro-PWR Core (X-Z): {STATE}, rods {RODS}, {ENR} wt%")
legend(ax, FULL)
fig.savefig("assembly_xz.png", dpi=300, bbox_inches="tight")
print("saved assembly_xz.png")

print("Color map:", {(m.name or "unnamed"): colors.get(m, "default")
                     for m in model.geometry.get_all_materials().values()})