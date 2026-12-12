# flux_xy.py
# X-Y (top-down) flux map built on the team's openmc_microPWR.py (imported, NOT modified).
# Keep this in the same folder as openmc_microPWR.py and run:
#   /openmc_venv/bin/python flux_xy.py

import openmc
import matplotlib.pyplot as plt
from openmc_microPWR import build_model

STATE, RODS, ENR = "CZP", "ACO", 13.00
PARTICLES, INACTIVE, BATCHES = 20000, 50, 250   

model = build_model(state=STATE, rods=RODS, enr=ENR,
                    particles=PARTICLES, inactive=INACTIVE, batches=BATCHES)

# X-Y flux mesh tally (1 bin in Z -> top-down projection onto the X-Y plane)
flux_mesh = openmc.RegularMesh().from_domain(model.geometry, dimension=[250, 250, 1])
t = openmc.Tally(name="flux_xy")
t.filters = [openmc.MeshFilter(flux_mesh)]
t.scores = ["flux"]
model.tallies.append(t)

sp_path = model.run()
with openmc.StatePoint(sp_path) as s:
    print("k-eff =", s.keff)
    fxy = s.get_tally(name="flux_xy").get_slice(scores=["flux"]).mean
    fxy.shape = (flux_mesh.dimension[1], flux_mesh.dimension[0])  # (ny, nx)

fig, ax = plt.subplots(figsize=(7.5, 7.5))
cax = ax.imshow(fxy, extent=flux_mesh.bounding_box.extent["xy"],
                origin="lower", norm="log")
fig.colorbar(cax, ax=ax, label="Flux (per source particle)")
ax.set_xlabel("X Position (cm)")
ax.set_ylabel("Y Position (cm)")
ax.set_title(f"Micro-PWR Flux (X-Y): {STATE}, rods {RODS}, {ENR} wt%")
plt.savefig("flux(X-Y).png")
print("Saved flux(X-Y).png")