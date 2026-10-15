"""
NUCE 403 final project, first-iteration OpenMC model: HALEU micro-PWR.

  Fuel: UO2, 19.75 wt% U-235 (tune ENR)   Clad: Zircaloy-4
  Coolant/moderator: light water          Reflector: water (radial + axial)
  Controls: B4C rods (90% B-10) in the 25 guide tubes of each 17x17 assembly
  Core: 21 assemblies (5x5 minus corners), active height 120 cm

Usage:  python openmc_microPWR.py CZP ACO
        state = CZP | HFP     rods = ACO | ACI
Requires OpenMC >= 0.15 and a temperature-dependent library (e.g. ENDF/B-VIII.0
from openmc.org, which has 294/600/900 K data). Set OPENMC_CROSS_SECTIONS first.
"""
import sys
import openmc

state = sys.argv[1] if len(sys.argv) > 1 else "CZP"
rods = sys.argv[2] if len(sys.argv) > 2 else "ACO"

ENR = 19.75                     # wt% U-235  <-- primary design knob
H_ACT = 120.0                   # active height, cm
T_AX = 20.0                     # axial water reflector, cm
R_OUT = 80.0                    # outer radius of radial water reflector, cm
PITCH = 1.26                    # pin pitch, cm
N = 17                          # pins per assembly side
A_PITCH = N * PITCH             # 21.42 cm

if state == "CZP":
    T_fuel, T_mod, rho_w = 293.6, 293.6, 0.998
else:                            # HFP: average fuel ~900 K, coolant ~565 K at 15.5 MPa
    T_fuel, T_mod, rho_w = 900.0, 565.0, 0.72

# ---------------- materials ----------------
fuel = openmc.Material(name="UO2")
fuel.add_element("U", 1.0, enrichment=ENR)
fuel.add_element("O", 2.0)
fuel.set_density("g/cm3", 10.4)
fuel.temperature = T_fuel

gap = openmc.Material(name="He gap")
gap.add_element("He", 1.0)
gap.set_density("g/cm3", 0.001)
gap.temperature = T_fuel

clad = openmc.Material(name="Zircaloy-4")
clad.add_element("Zr", 0.9823, "wo")
clad.add_element("Sn", 0.0145, "wo")
clad.add_element("Fe", 0.0021, "wo")
clad.add_element("Cr", 0.0011, "wo")
clad.set_density("g/cm3", 6.56)
clad.temperature = T_mod

water = openmc.Material(name="H2O")
water.add_element("H", 2.0)
water.add_element("O", 1.0)
water.set_density("g/cm3", rho_w)
water.add_s_alpha_beta("c_H_in_H2O")
water.temperature = T_mod

b4c = openmc.Material(name="B4C")
b4c.add_element("B", 4.0, enrichment=90.0, enrichment_target="B10", enrichment_type="ao")
b4c.add_element("C", 1.0)
b4c.set_density("g/cm3", 2.52)
b4c.temperature = T_mod

materials = openmc.Materials([fuel, gap, clad, water, b4c])

# ---------------- pin universes ----------------
fuel_or = openmc.ZCylinder(r=0.4096)
clad_ir = openmc.ZCylinder(r=0.4180)
clad_or = openmc.ZCylinder(r=0.4750)
fuel_pin = openmc.Universe(name="fuel pin", cells=[
    openmc.Cell(fill=fuel, region=-fuel_or),
    openmc.Cell(fill=gap, region=+fuel_or & -clad_ir),
    openmc.Cell(fill=clad, region=+clad_ir & -clad_or),
    openmc.Cell(fill=water, region=+clad_or),
])

rod_or = openmc.ZCylinder(r=0.433)
gt_ir = openmc.ZCylinder(r=0.561)
gt_or = openmc.ZCylinder(r=0.602)
rod_fill = b4c if rods == "ACI" else water
guide_tube = openmc.Universe(name="guide tube", cells=[
    openmc.Cell(fill=rod_fill, region=-rod_or),
    openmc.Cell(fill=water, region=+rod_or & -gt_ir),
    openmc.Cell(fill=clad, region=+gt_ir & -gt_or),
    openmc.Cell(fill=water, region=+gt_or),
])

water_u = openmc.Universe(name="water", cells=[openmc.Cell(fill=water)])

# ---------------- 17x17 assembly ----------------
GT_POS = {(2, 5), (2, 8), (2, 11), (3, 3), (3, 13), (5, 2), (5, 5), (5, 8), (5, 11),
          (5, 14), (8, 2), (8, 5), (8, 8), (8, 11), (8, 14), (11, 2), (11, 5), (11, 8),
          (11, 11), (11, 14), (13, 3), (13, 13), (14, 5), (14, 8), (14, 11)}
asm = openmc.RectLattice(name="17x17 assembly")
asm.pitch = (PITCH, PITCH)
asm.lower_left = (-A_PITCH / 2, -A_PITCH / 2)
asm.universes = [[guide_tube if (i, j) in GT_POS else fuel_pin for j in range(N)]
                 for i in range(N)]
asm.outer = water_u
asm_u = openmc.Universe(name="assembly", cells=[openmc.Cell(fill=asm)])

# ---------------- core: 5x5 minus corners = 21 assemblies ----------------
layout = [[0, 1, 1, 1, 0],
          [1, 1, 1, 1, 1],
          [1, 1, 1, 1, 1],
          [1, 1, 1, 1, 1],
          [0, 1, 1, 1, 0]]
core = openmc.RectLattice(name="core")
core.pitch = (A_PITCH, A_PITCH)
core.lower_left = (-2.5 * A_PITCH, -2.5 * A_PITCH)
core.universes = [[asm_u if v else water_u for v in row] for row in layout]
core.outer = water_u

outer = openmc.ZCylinder(r=R_OUT, boundary_type="vacuum")
z_act_lo = openmc.ZPlane(z0=-H_ACT / 2)
z_act_hi = openmc.ZPlane(z0=H_ACT / 2)
z_lo = openmc.ZPlane(z0=-H_ACT / 2 - T_AX, boundary_type="vacuum")
z_hi = openmc.ZPlane(z0=H_ACT / 2 + T_AX, boundary_type="vacuum")

core_cell = openmc.Cell(name="core", fill=core, region=-outer & +z_act_lo & -z_act_hi)
bot_ref = openmc.Cell(name="bottom reflector", fill=water, region=-outer & +z_lo & -z_act_lo)
top_ref = openmc.Cell(name="top reflector", fill=water, region=-outer & +z_act_hi & -z_hi)
geometry = openmc.Geometry([core_cell, bot_ref, top_ref])

# ---------------- settings ----------------
settings = openmc.Settings()
settings.run_mode = "eigenvalue"
settings.particles = 2000
settings.inactive = 10
settings.batches = 30
settings.temperature = {"method": "interpolation"}
half = 2.5 * A_PITCH
settings.source = openmc.IndependentSource(
    space=openmc.stats.Box([-half, -half, -H_ACT / 2], [half, half, H_ACT / 2]),
    constraints={"fissionable": True})
ent = openmc.RegularMesh()
ent.lower_left = (-half, -half, -H_ACT / 2)
ent.upper_right = (half, half, H_ACT / 2)
ent.dimension = (10, 10, 10)
settings.entropy_mesh = ent

# ---------------- tallies (optional extra-credit items) ----------------
tallies = openmc.Tallies()
asm_mesh = openmc.RegularMesh()
asm_mesh.lower_left = (-half, -half, -H_ACT / 2)
asm_mesh.upper_right = (half, half, H_ACT / 2)
asm_mesh.dimension = (5, 5, 1)
t_pow = openmc.Tally(name="assembly power")
t_pow.filters = [openmc.MeshFilter(asm_mesh)]
t_pow.scores = ["kappa-fission"]
tallies.append(t_pow)

import numpy as np
t_spec = openmc.Tally(name="fuel flux spectrum")
t_spec.filters = [openmc.MaterialFilter([fuel]),
                  openmc.EnergyFilter(np.logspace(-5, np.log10(2e7), 301))]
t_spec.scores = ["flux"]
tallies.append(t_spec)

model = openmc.Model(geometry, materials, settings, tallies)

if __name__ == "__main__":
    geometry.root_universe.plot(origin=(0, 0, 0), width=(2 * R_OUT, 2 * R_OUT),
                                pixels=(800, 800), color_by="material"
                                ).figure.savefig(f"core_xy_{state}_{rods}.png", dpi=200)
    sp = model.run()
    with openmc.StatePoint(sp) as s:
        print(f"{state} {rods}: k_eff = {s.keff.n:.5f} +- {s.keff.s:.5f}")
