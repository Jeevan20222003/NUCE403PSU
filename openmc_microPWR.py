"""
NUCE 403 final project, OpenMC model v2: HALEU micro-PWR.

  Fuel: UO2 (enrichment is a CLI argument)   Clad: Zircaloy-4
  Coolant/moderator: light water             Reflector: water (radial + axial)
  Controls: B4C rods (90% B-10) in the 25 guide tubes of each 17x17 assembly
  Core: 21 assemblies (5x5 minus corners), active height 120 cm

Usage:
  python openmc_microPWR.py --state CZP --rods ACO --enr 19.75
    --state  CZP  : fuel 293.6 K, water 293.6 K, 0.998 g/cc
             HFP  : fuel 900 K,   water 565 K,   0.72 g/cc   (group's hot full power state)
             FUEL : fuel 900 K,   water cold     (isolates fuel Doppler)
             HFP_650 : fuel 650 K, water 565 K, 0.7427 g/cc (alternative examined 2026-11-23)
             MOD  : fuel cold,    water hot      (isolates moderator T + density)
    --rods   ACO | ACI
    --depth  rod insertion from the top of the core in cm, all rods together (overrides --rods)
    --hold   guide-tube groups (GT_GROUPS) held fully inserted; --depth then moves only the rest
    --enr    wt% U-235 (< 19.75)
  Writes keff.json in the run directory.

v2 changes: enrichment is an argument; U-234 set explicitly (0.0089 x U-235 wt%)
instead of add_element's low-enrichment default; FUEL/MOD states for decomposed
coefficients; higher-resolution core + assembly plots; build_model() for depletion.
"""
import argparse
import json
import numpy as np
import openmc

H_ACT = 120.0
T_AX = 20.0
R_OUT = 80.0
PITCH = 1.26
N = 17
A_PITCH = N * PITCH
N_ASM = 21
R_FUEL = 0.4096

GT_POS = {(2, 5), (2, 8), (2, 11), (3, 3), (3, 13), (5, 2), (5, 5), (5, 8), (5, 11),
          (5, 14), (8, 2), (8, 5), (8, 8), (8, 11), (8, 14), (11, 2), (11, 5), (11, 8),
          (11, 11), (11, 14), (13, 3), (13, 13), (14, 5), (14, 8), (14, 11)}
N_FUEL_PINS = N * N - len(GT_POS)

# Guide tubes grouped by the assembly's 8-fold symmetry (row, column offsets from the centre tube),
# used to assign rods to the holding bank. Each group keeps the assembly symmetric.
GT_GROUPS = {
    "center": {(8, 8)},
    "diag3": {(5, 5), (5, 11), (11, 5), (11, 11)},
    "axis3": {(5, 8), (8, 5), (8, 11), (11, 8)},
    "axis6": {(2, 8), (8, 2), (8, 14), (14, 8)},
    "diag5": {(3, 3), (3, 13), (13, 3), (13, 13)},
    "off63": {(2, 5), (2, 11), (5, 2), (11, 2), (5, 14), (11, 14), (14, 5), (14, 11)},
}
assert set().union(*GT_GROUPS.values()) == GT_POS

# HFP: the group's hot full power state, fuel 900 K, water 565 K at 0.72 g/cc, as used in the report and
# slides (decided 2026-12-11). HFP_650 keeps the alternative examined on 2026-11-23: fuel 650 K from a pin
# conduction estimate at this core's 30 W/cm, and 0.7427 g/cc, the IAPWS-IF97 density at 565 K and 15.5 MPa.
STATES = {  # (T_fuel K, T_water K, rho_water g/cc)
    "CZP": (293.6, 293.6, 0.998),
    "HFP": (900.0, 565.0, 0.72),
    "FUEL": (900.0, 293.6, 0.998),
    "MOD": (293.6, 565.0, 0.72),
    "HFP_650": (650.0, 565.0, 0.7427),
}


def make_fuel(enr, T):
    w235 = enr / 100.0
    w234 = 0.0089 * w235
    w238 = 1.0 - w235 - w234
    M_U = 1.0 / (w234 / 234.041 + w235 / 235.044 + w238 / 238.051)
    fU = M_U / (M_U + 2 * 15.999)
    fuel = openmc.Material(name="UO2")
    fuel.add_nuclide("U234", w234 * fU, "wo")
    fuel.add_nuclide("U235", w235 * fU, "wo")
    fuel.add_nuclide("U238", w238 * fU, "wo")
    fuel.add_element("O", 1.0 - fU, "wo")
    fuel.set_density("g/cm3", 10.4)
    fuel.temperature = T
    fuel.volume = np.pi * R_FUEL ** 2 * H_ACT * N_FUEL_PINS * N_ASM  # needed for depletion
    return fuel


def build_model(state="CZP", rods="ACO", enr=19.75, particles=20000, inactive=50, batches=250,
                depth=None, hold=None, pitch=PITCH, factors=False):
    """depth: rod insertion in cm from the top of the active core (0 = all out, H_ACT = all in).
    If depth is None, `rods` (ACO/ACI) sets full in/out.
    hold: GT_GROUPS names forming a holding bank that is fully inserted; the other guide tubes form
    the regulating bank that `depth` (or `rods`) controls. hold=None: all rods move as one bank.
    pitch: pin pitch in cm; factors: tally the six-factor formula."""
    if depth is not None and not 0.0 <= depth <= H_ACT:
        raise ValueError(f"depth must be between 0 and {H_ACT} cm")
    hold_pos = set().union(*(GT_GROUPS[g] for g in hold)) if hold else set()
    T_fuel, T_mod, rho_w = STATES[state]
    # Pin pitch can be varied (fuel-to-moderator ratio study). Pin dimensions stay fixed;
    # the radial water reflector keeps the same thickness as at the 1.26 cm design pitch.
    a_pitch = N * pitch
    r_out = R_OUT + np.hypot(2.5, 1.5) * (a_pitch - A_PITCH)

    fuel = make_fuel(enr, T_fuel)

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

    fuel_or = openmc.ZCylinder(r=R_FUEL)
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
    if depth is None:
        rod_cells = [openmc.Cell(fill=b4c if rods == "ACI" else water, region=-rod_or)]
    else:
        # B4C above the rod tip, water below it (rods enter from the top of the core)
        rod_tip = openmc.ZPlane(z0=H_ACT / 2 - depth)
        rod_cells = [openmc.Cell(fill=b4c, region=-rod_or & +rod_tip),
                     openmc.Cell(fill=water, region=-rod_or & -rod_tip)]
    guide_tube = openmc.Universe(name="guide tube", cells=rod_cells + [
        openmc.Cell(fill=water, region=+rod_or & -gt_ir),
        openmc.Cell(fill=clad, region=+gt_ir & -gt_or),
        openmc.Cell(fill=water, region=+gt_or),
    ])
    if hold_pos:
        guide_tube_hold = openmc.Universe(name="guide tube, holding bank", cells=[
            openmc.Cell(fill=b4c, region=-rod_or),
            openmc.Cell(fill=water, region=+rod_or & -gt_ir),
            openmc.Cell(fill=clad, region=+gt_ir & -gt_or),
            openmc.Cell(fill=water, region=+gt_or),
        ])

    water_u = openmc.Universe(name="water", cells=[openmc.Cell(fill=water)])

    def lattice_universe(i, j):
        if (i, j) in hold_pos:
            return guide_tube_hold
        return guide_tube if (i, j) in GT_POS else fuel_pin

    asm = openmc.RectLattice(name="17x17 assembly")
    asm.pitch = (pitch, pitch)
    asm.lower_left = (-a_pitch / 2, -a_pitch / 2)
    asm.universes = [[lattice_universe(i, j) for j in range(N)] for i in range(N)]
    asm.outer = water_u
    asm_u = openmc.Universe(name="assembly", cells=[openmc.Cell(fill=asm)])

    layout = [[0, 1, 1, 1, 0],
              [1, 1, 1, 1, 1],
              [1, 1, 1, 1, 1],
              [1, 1, 1, 1, 1],
              [0, 1, 1, 1, 0]]
    core = openmc.RectLattice(name="core")
    core.pitch = (a_pitch, a_pitch)
    core.lower_left = (-2.5 * a_pitch, -2.5 * a_pitch)
    core.universes = [[asm_u if v else water_u for v in row] for row in layout]
    core.outer = water_u

    outer = openmc.ZCylinder(r=r_out, boundary_type="vacuum")
    z_act_lo = openmc.ZPlane(z0=-H_ACT / 2)
    z_act_hi = openmc.ZPlane(z0=H_ACT / 2)
    z_lo = openmc.ZPlane(z0=-H_ACT / 2 - T_AX, boundary_type="vacuum")
    z_hi = openmc.ZPlane(z0=H_ACT / 2 + T_AX, boundary_type="vacuum")
    geometry = openmc.Geometry([
        openmc.Cell(name="core", fill=core, region=-outer & +z_act_lo & -z_act_hi),
        openmc.Cell(name="bottom reflector", fill=water, region=-outer & +z_lo & -z_act_lo),
        openmc.Cell(name="top reflector", fill=water, region=-outer & +z_act_hi & -z_hi),
    ])

    settings = openmc.Settings()
    settings.run_mode = "eigenvalue"
    settings.particles = particles
    settings.inactive = inactive
    settings.batches = batches
    settings.temperature = {"method": "interpolation"}
    half = 2.5 * a_pitch
    settings.source = openmc.IndependentSource(
        space=openmc.stats.Box([-half, -half, -H_ACT / 2], [half, half, H_ACT / 2]),
        constraints={"fissionable": True})
    ent = openmc.RegularMesh()
    ent.lower_left = (-half, -half, -H_ACT / 2)
    ent.upper_right = (half, half, H_ACT / 2)
    ent.dimension = (10, 10, 10)
    settings.entropy_mesh = ent

    tallies = openmc.Tallies()
    asm_mesh = openmc.RegularMesh()
    asm_mesh.lower_left = (-half, -half, -H_ACT / 2)
    asm_mesh.upper_right = (half, half, H_ACT / 2)
    asm_mesh.dimension = (5, 5, 1)
    t_pow = openmc.Tally(name="assembly power")
    t_pow.filters = [openmc.MeshFilter(asm_mesh)]
    t_pow.scores = ["kappa-fission"]
    tallies.append(t_pow)
    t_spec = openmc.Tally(name="fuel flux spectrum")
    t_spec.filters = [openmc.MaterialFilter([fuel]),
                      openmc.EnergyFilter(np.logspace(-5, np.log10(2e7), 301))]
    t_spec.scores = ["flux"]
    tallies.append(t_spec)

    if factors:
        # Six-factor tallies, thermal cutoff 0.625 eV. "Core" = the 21 assembly cells of a
        # 5x5x1 mesh over the active height; leakage = net current out of those cells.
        e2 = openmc.EnergyFilter([0.0, 0.625, 2.0e7])
        cmesh = openmc.RegularMesh(name="core mesh")
        cmesh.lower_left = (-half, -half, -H_ACT / 2)
        cmesh.upper_right = (half, half, H_ACT / 2)
        cmesh.dimension = (5, 5, 1)
        t = openmc.Tally(name="6f core"); t.filters = [openmc.MeshFilter(cmesh), e2]
        t.scores = ["absorption", "nu-fission"]; tallies.append(t)
        t = openmc.Tally(name="6f fuel"); t.filters = [openmc.MaterialFilter([fuel]), e2]
        t.scores = ["absorption"]; tallies.append(t)
        t = openmc.Tally(name="6f leak"); t.filters = [openmc.MeshSurfaceFilter(cmesh), e2]
        t.scores = ["current"]; tallies.append(t)

    return openmc.Model(geometry, materials, settings, tallies)


CORNERS = {(1, 1), (1, 5), (5, 1), (5, 5)}  # mesh cells (x, y) that hold no assembly


def six_factors(sp):
    """Six-factor breakdown for the core (21 assemblies), all rates per source neutron.
    Raw tally arrays: the energy filter is last, so row = filter_bin * 2 + (0 thermal, 1 fast)."""
    t = sp.get_tally(name="6f core")
    m = t.mean[:, 0, :].reshape(-1, 2, 2)                     # [mesh cell, energy, score]
    core = np.array([(x, y) not in CORNERS for x, y, _ in t.filters[0].bins])
    abs_th, abs_all = m[core, 0, 0].sum(), m[core, :, 0].sum()
    nf_th, nf_all = m[core, 0, 1].sum(), m[core, :, 1].sum()
    fuel_abs_th = sp.get_tally(name="6f fuel").mean[0, 0, 0]

    # net current out of the core: faces of assembly cells that border a non-assembly cell
    t = sp.get_tally(name="6f leak")
    c = t.mean[:, 0, 0].reshape(-1, 2)                        # [surface bin, energy]
    step = {"x-min": (-1, 0), "x-max": (1, 0), "y-min": (0, -1), "y-max": (0, 1)}
    leak = np.zeros(2)                                        # [thermal, fast]
    for (x, y, _, surf), v in zip(t.filters[0].bins, c):
        if (x, y) in CORNERS:
            continue
        face, direction = surf.split()
        if face in step:
            nx, ny = x + step[face][0], y + step[face][1]
            if 1 <= nx <= 5 and 1 <= ny <= 5 and (nx, ny) not in CORNERS:
                continue  # internal face between two assemblies
        leak += v if direction == "out" else -v
    leak_th, leak_all = leak[0], leak.sum()

    f6 = {
        "eps": nf_all / nf_th,                                   # fast fission factor
        "p": (abs_th + leak_th) / (abs_all + leak_th),           # resonance escape probability
        "f": fuel_abs_th / abs_th,                               # thermal utilization
        "eta": nf_th / fuel_abs_th,                              # reproduction factor
        "P_FNL": (abs_all + leak_th) / (abs_all + leak_all),     # fast non-leakage probability
        "P_TNL": abs_th / (abs_th + leak_th),                    # thermal non-leakage probability
    }
    f6["k_inf_4f"] = f6["eps"] * f6["p"] * f6["f"] * f6["eta"]
    f6["P_NL"] = f6["P_FNL"] * f6["P_TNL"]
    f6["k_6f"] = f6["k_inf_4f"] * f6["P_NL"]
    f6["leak_frac"] = leak_all / (abs_all + leak_all)
    return {k: float(v) for k, v in f6.items()}

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--state", default="CZP", choices=list(STATES))
    ap.add_argument("--rods", default="ACO", choices=["ACO", "ACI"])
    ap.add_argument("--enr", type=float, default=19.75)
    ap.add_argument("--particles", type=int, default=20000)
    ap.add_argument("--depth", type=float, default=None,
                    help="rod insertion from the top of the core, cm (overrides --rods)")
    ap.add_argument("--hold", default=None,
                    help="comma-separated GT_GROUPS fully inserted as a holding bank, e.g. off63,diag3")
    ap.add_argument("--pitch", type=float, default=PITCH, help="pin pitch in cm")
    ap.add_argument("--factors", action="store_true", help="tally the six-factor formula")
    ap.add_argument("--no-plot", action="store_true")
    a = ap.parse_args()
    assert a.enr < 19.75 + 1e-9, "enrichment must be below 19.75 wt%"
    hold = a.hold.split(",") if a.hold else None

    model = build_model(a.state, a.rods, a.enr, particles=a.particles, depth=a.depth, hold=hold,
                        pitch=a.pitch, factors=a.factors)
    if not a.no_plot:
        ru = model.geometry.root_universe
        A_PITCH = N * a.pitch
        R_OUT = R_OUT + np.hypot(2.5, 1.5) * (A_PITCH - N * PITCH)
        ru.plot(origin=(0, 0, 0), width=(2 * R_OUT, 2 * R_OUT), pixels=(4000, 4000),
                color_by="material").figure.savefig("core_xy.png", dpi=300)
        ru.plot(origin=(0, 0, 0), width=(A_PITCH, A_PITCH), pixels=(1500, 1500),
                color_by="material").figure.savefig("assembly_xy.png", dpi=300)
        ru.plot(basis="xz", origin=(0, 0, 0), width=(2 * R_OUT, H_ACT + 2 * T_AX),
                pixels=(2000, 2000), color_by="material").figure.savefig("core_xz.png", dpi=300)
    sp = model.run()
    with openmc.StatePoint(sp) as s:
        out = {"state": a.state, "rods": a.rods if a.depth is None else f"depth {a.depth} cm",
               "hold": a.hold, "enr": a.enr, "pitch": a.pitch, "k": s.keff.n, "sigma": s.keff.s}
        if a.factors:
            out.update(six_factors(s))
    with open("keff.json", "w") as f:
        json.dump(out, f, indent=2)
    print(out)
