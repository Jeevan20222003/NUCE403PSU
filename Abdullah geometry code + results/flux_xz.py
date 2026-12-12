# flux_xz.py
# X-Z flux map built on openmc_microPWR.py (imported, NOT modified).
# Keep this in the same folder as openmc_microPWR.py and run:
#   /openmc_venv/bin/python flux_xz.py

import openmc
import matplotlib.pyplot as plt
from openmc_microPWR import build_model

# Case + quality (bump PARTICLES/BATCHES for a cleaner final map)
STATE, RODS, ENR = "CZP", "ACO", 13.00
PARTICLES, INACTIVE, BATCHES = 20000, 50, 250

model = build_model(state=STATE, rods=RODS, enr=ENR,
                    particles=PARTICLES, inactive=INACTIVE, batches=BATCHES)

# Add an X-Z flux mesh tally (1 bin in Y -> projection onto the X-Z plane)
flux_mesh = openmc.RegularMesh().from_domain(model.geometry, dimension=[250, 1, 250])
t = openmc.Tally(name="flux_xz")
t.filters = [openmc.MeshFilter(flux_mesh)]
t.scores = ["flux"]
model.tallies.append(t)

sp_path = model.run()
with openmc.StatePoint(sp_path) as s:
    print("k-eff =", s.keff)
    fxz = s.get_tally(name="flux_xz").get_slice(scores=["flux"]).mean
    fxz.shape = (flux_mesh.dimension[2], flux_mesh.dimension[0])  # (nz, nx)

fig, ax = plt.subplots(figsize=(7.5, 7.5))
cax = ax.imshow(fxz, extent=flux_mesh.bounding_box.extent["xz"],
                origin="lower", norm="log")
fig.colorbar(cax, ax=ax, label="Flux (per source particle)")
ax.set_xlabel("X Position (cm)")
ax.set_ylabel("Z Position (cm)")
ax.set_title(f"Micro-PWR Flux (X-Z): {STATE}, rods {RODS}, {ENR} wt%")
plt.savefig("flux(X-Z).png")
print("Saved flux(X-Z).png")