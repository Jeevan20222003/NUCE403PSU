"""Fill the BOL + EOL results sections of the NUCE 403 report template (in place, keeping its styles)."""
import json, csv, os, re, shutil
from xml.sax.saxutils import escape
from PIL import Image

S = os.path.dirname(os.path.abspath(__file__))
P = os.path.expanduser("~/nuce403_project")
T = f"{S}/tpl"
doc = open(f"{T}/word/document.xml").read()
rels = re.sub(r'<Relationship Id="rIdRes\d+"[^>]*/>', "", open(f"{T}/word/_rels/document.xml.rels").read())

R = json.load(open(f"{P}/bol_E13.0/bol_results.json"))
C = R["cases"]
k = lambda c: f"{C[c]['k']:.5f} ± {C[c]['sk']:.5f}"
DT_MOD, DT_FUEL = 565.0 - 293.6, 900.0 - 293.6
a_tot = (R["drho_total"][0] / DT_MOD, R["drho_total"][1] / DT_MOD)
a_dop = (R["drho_fuel"][0] / DT_FUEL, R["drho_fuel"][1] / DT_FUEL)
a_mod = (R["drho_mod"][0] / DT_MOD, R["drho_mod"][1] / DT_MOD)
let = list(csv.DictReader(open(f"{P}/deplete_E13.0/letdown.csv")))

# ---------- XML helpers ----------
RPR = '<w:rPr><w:rFonts w:cs="Times New Roman"/>{}</w:rPr>'
def run(t, b=False, i=False, sub=False, sup=False):
    extra = ("<w:b/>" if b else "") + ("<w:i/>" if i else "") + \
            ('<w:vertAlign w:val="subscript"/>' if sub else "") + ('<w:vertAlign w:val="superscript"/>' if sup else "")
    return f'<w:r>{RPR.format(extra)}<w:t xml:space="preserve">{escape(t)}</w:t></w:r>'

def rich(s, bold=False):
    """Inline markup: _{x} subscript, ^{x} superscript, **x** bold, *x* italic."""
    out = []
    for tok in re.split(r"(_\{[^}]*\}|\^\{[^}]*\}|\*\*[^*]+\*\*|\*[^*]+\*)", s):
        if not tok: continue
        if tok.startswith("_{"): out.append(run(tok[2:-1], b=bold, sub=True))
        elif tok.startswith("^{"): out.append(run(tok[2:-1], sup=True))
        elif tok.startswith("**"): out.append(run(tok[2:-2], b=True))
        elif tok.startswith("*"): out.append(run(tok[1:-1], i=True))
        else: out.append(run(tok, b=bold))
    return "".join(out)

def para(s, jc="both", style=None, keep=False):
    ppr = (f'<w:pStyle w:val="{style}"/>' if style else "") + ("<w:keepNext/>" if keep else "") + \
          f'<w:jc w:val="{jc}"/>' + RPR.format("")
    return f"<w:p><w:pPr>{ppr}</w:pPr>{rich(s)}</w:p>"

def eq(s):
    return para(s, jc="center")

blank = "<w:p/>"
bm = [100]
def h1(t):
    bm[0] += 1
    return (f'<w:p><w:pPr><w:pStyle w:val="Heading1"/><w:numPr><w:ilvl w:val="0"/><w:numId w:val="19"/></w:numPr></w:pPr>'
            f'<w:bookmarkStart w:id="{bm[0]}" w:name="_TocRes{bm[0]}"/><w:r><w:t>{escape(t)}</w:t></w:r><w:bookmarkEnd w:id="{bm[0]}"/></w:p>')
def h2(t):
    bm[0] += 1
    return (f'<w:p><w:pPr><w:pStyle w:val="Heading2"/></w:pPr><w:bookmarkStart w:id="{bm[0]}" w:name="_TocRes{bm[0]}"/>'
            f'<w:r><w:t xml:space="preserve">{escape(t)}</w:t></w:r><w:bookmarkEnd w:id="{bm[0]}"/></w:p>')

def caption(kind, n, text, keep=True):
    return (f'<w:p><w:pPr><w:pStyle w:val="Caption"/>{"<w:keepNext/>" if keep else ""}<w:jc w:val="center"/></w:pPr>'
            f'<w:r><w:t xml:space="preserve">{kind} </w:t></w:r><w:r><w:fldChar w:fldCharType="begin"/></w:r>'
            f'<w:r><w:instrText xml:space="preserve"> SEQ {kind} \\* ARABIC </w:instrText></w:r><w:r><w:fldChar w:fldCharType="separate"/></w:r>'
            f'<w:r><w:rPr><w:noProof/></w:rPr><w:t>{n}</w:t></w:r><w:r><w:fldChar w:fldCharType="end"/></w:r>'
            f'<w:r><w:t xml:space="preserve">. {escape(text)}</w:t></w:r></w:p>')

def table(rows, widths, header=True):
    tw = sum(widths)
    g = "".join(f'<w:gridCol w:w="{w}"/>' for w in widths)
    x = (f'<w:tbl><w:tblPr><w:tblStyle w:val="TableGrid"/><w:tblW w:w="{tw}" w:type="dxa"/><w:jc w:val="center"/>'
         f'<w:tblLook w:val="04A0" w:firstRow="1" w:lastRow="0" w:firstColumn="1" w:lastColumn="0" w:noHBand="0" w:noVBand="1"/></w:tblPr><w:tblGrid>{g}</w:tblGrid>')
    for ri, r in enumerate(rows):
        x += "<w:tr>" + ('<w:trPr><w:tblHeader/></w:trPr>' if ri == 0 and header else "")
        for ci, (cell, w) in enumerate(zip(r, widths)):
            shade = '<w:shd w:val="clear" w:color="auto" w:fill="D9E2F3"/>' if ri == 0 and header else ""
            txt = cell
            x += (f'<w:tc><w:tcPr><w:tcW w:w="{w}" w:type="dxa"/>{shade}<w:vAlign w:val="center"/></w:tcPr>'
                  f'<w:p><w:pPr><w:keepNext/><w:jc w:val="{"left" if ci == 0 else "center"}"/>{RPR.format("")}</w:pPr>{rich(txt, bold=(ri == 0 and header))}</w:p></w:tc>')
        x += "</w:tr>"
    return x + "</w:tbl>"

TEXT_W_EMU = 8504 * 635
img_n = [0]
def figure(path, frac=1.0):
    global rels
    img_n[0] += 1
    name = f"res_fig{img_n[0]}.png"
    shutil.copy(path, f"{T}/word/media/{name}")
    rid = f"rIdRes{img_n[0]}"
    rels = rels.replace("</Relationships>",
        f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="media/{name}"/></Relationships>')
    w, h = Image.open(path).size
    cx = int(TEXT_W_EMU * frac); cy = int(cx * h / w)
    pid = 900 + img_n[0]
    return (f'<w:p><w:pPr><w:keepNext/><w:jc w:val="center"/></w:pPr><w:r><w:drawing><wp:inline distT="0" distB="0" distL="0" distR="0">'
            f'<wp:extent cx="{cx}" cy="{cy}"/><wp:docPr id="{pid}" name="Results figure {img_n[0]}"/>'
            f'<wp:cNvGraphicFramePr><a:graphicFrameLocks xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main" noChangeAspect="1"/></wp:cNvGraphicFramePr>'
            f'<a:graphic xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/picture">'
            f'<pic:pic xmlns:pic="http://schemas.openxmlformats.org/drawingml/2006/picture"><pic:nvPicPr><pic:cNvPr id="{pid}" name="{name}"/><pic:cNvPicPr/></pic:nvPicPr>'
            f'<pic:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></pic:blipFill>'
            f'<pic:spPr><a:xfrm><a:off x="0" y="0"/><a:ext cx="{cx}" cy="{cy}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></pic:spPr>'
            f'</pic:pic></a:graphicData></a:graphic></wp:inline></w:drawing></w:r></w:p>')

pm = lambda v, d=2: f"{v[0]:+.{d}f} ± {v[1]:.{d}f}".replace("-", "−")
pcm = lambda v: f"{v[0]:,.0f} ± {v[1]:.0f}".replace("-", "−")
M = lambda s: s.replace("-", "−")

# ---------- content ----------
X = []
X += [h1("Beginning of Life (BOL) Analysis"),
      para("All results in this section are for the fresh core at the selected enrichment of 13.00 wt% U-235 (no xenon, no burnup). "
           "Calculations were run with OpenMC 0.15.3 using the ENDF/B-VIII.0 cross-section library. Every k_{eff} below is the combined estimate "
           "from OpenMC with its 1σ statistical uncertainty."),
      blank,
      para("**Simulation settings.** Each eigenvalue calculation used 20,000 particles per batch and 250 batches, of which the first 50 were "
           "inactive (200 active batches, 4 million active histories). The number of inactive batches was chosen from the Shannon entropy of the "
           "fission source on a 10 × 10 × 10 mesh: in the slowest-converging case the entropy settled by batch 30, leaving 20 batches of margin, "
           "and no case drifted over the active batches by more than its batch-to-batch scatter. These settings give σ(k) of about 45–51 pcm, "
           "which is small compared with every reactivity difference reported below. Each run took about 60–85 s."),
      blank,
      para("The operating states are defined in Table 1. FUEL and MOD are auxiliary states used only to separate the fuel (Doppler) and "
           "moderator contributions to the temperature coefficient."),
      blank,
      caption("Table", 1, "Temperature and water density of each simulated state."),
      table([["State", "Fuel temperature (K)", "Water temperature (K)", "Water density (g/cm³)"],
             ["CZP (cold zero power)", "293.6", "293.6", "0.998"],
             ["HFP (hot full power)", "900", "565", "0.72"],
             ["FUEL (fuel hot only)", "900", "293.6", "0.998"],
             ["MOD (water hot only)", "293.6", "565", "0.72"]], [2600, 1968, 1968, 1968]),
      blank,
      h2("2.1 Effective Multiplication Factor"),
      para("Table 2 gives k_{eff} for the full core at CZP and HFP with all control rods inserted (ACI) and all rods withdrawn (ACO)."),
      blank,
      caption("Table", 2, "Effective multiplication factor at CZP and HFP condition for ACI and ACO configurations (±1σ; 20,000 particles × 250 batches, 50 inactive)."),
      table([["", "CZP", "HFP"],
             ["All Controls In (ACI)", k("CZP_ACI"), k("HFP_ACI")],
             ["All Controls Out (ACO)", k("CZP_ACO"), k("HFP_ACO")]], [2834, 2835, 2835]),
      blank,
      para(f"**Cold shutdown.** With all rods in at CZP, k_{{eff}} = {C['CZP_ACI']['k']:.5f} ± {C['CZP_ACI']['sk']:.5f}, so "
           f"k_{{eff}} + 2σ = {C['CZP_ACI']['k'] + 2 * C['CZP_ACI']['sk']:.5f} ≤ 0.98 and the cold-shutdown requirement is met. "
           "The enrichment of 13.00 wt% was set by this requirement: in the enrichment sweep, k_{eff} at CZP ACI crosses 0.98 at about 13.4 wt%, "
           "and a verification run at 13.25 wt% gave k_{eff} + 2σ = 0.98053, which fails. 13.00 wt% is the highest enrichment tested that passes."),
      blank,
      para("**Excess reactivity and rod worth.** With the rods out the core is strongly supercritical (k_{eff} = 1.500 cold and 1.392 hot). "
           "There is no soluble boron or burnable absorber in the design, so the B₄C rods hold down all of this excess reactivity. "
           "Following the integral rod worth definition in the course notes (ρ_{int} = ρ(inserted) − ρ(withdrawn)), the total rod worth is "
           f"ρ_{{ACI}} − ρ_{{ACO}} = 1/k_{{ACO}} − 1/k_{{ACI}} = {M(pcm((-R['rw_czp'][0], R['rw_czp'][1])))} pcm at CZP and "
           f"{M(pcm((-R['rw_hfp'][0], R['rw_hfp'][1])))} pcm at HFP. "
           "The worth is larger in magnitude at HFP because the hot, less dense water lets thermal neutrons travel further and reach the absorber."),
      blank,
      h2("2.1.1 (Optional) Moderation study: fuel-to-moderator ratio"),
      para("To check where the design sits on the moderation curve, the pin pitch was varied from 1.00 to 2.30 cm with the pin dimensions, "
           "number of pins and enrichment (13.0 wt%) held fixed, which changes the fuel-to-moderator volume ratio V_{f}/V_{m}. Figure 1 shows the "
           "full-core k_{eff} (solid) and the infinite pin-cell k_{∞} (dashed). The design pitch of 1.26 cm (V_{f}/V_{m} ≈ 0.60 for the pin cell) "
           "is on the under-moderated side of the peak: adding water raises k_{eff}, and the CZP ACO curve peaks near a pitch of 1.65 cm. "
           "Being under-moderated is what makes the moderator temperature coefficient negative (Section 2.2): when the water heats up and its "
           "density falls, moderation drops and k_{eff} falls."),
      blank,
      figure(f"{P}/pitch_sweep.png"),
      caption("Figure", 1, "k_eff versus fuel-to-moderator volume ratio (left) and pin pitch (right) at 13.0 wt% U-235. The dotted line marks the design pitch of 1.26 cm.", keep=False),
      para("Note: the core size grows with pitch because the number of pins is fixed, so the full-core curves combine moderation and leakage. "
           "Below a pitch of about 1.20 cm the guide tubes no longer fit in the lattice cell, so those points should be treated with caution."),
      blank,
      h2("2.2 Reactivity Coefficients"),
      para("Reactivity is defined as ρ = 1 − 1/k_{eff}. A temperature coefficient is the change in reactivity per kelvin between a reference "
           "state (CZP, all rods out) and a perturbed state X:"),
      eq("α = Δρ / ΔT = (ρ_{X} − ρ_{CZP}) / (T_{X} − T_{CZP}) = (1/k_{CZP} − 1/k_{X}) / (T_{X} − T_{CZP})   [× 10^{5} pcm]"),
      para("This is the finite-difference form of the reactivity coefficient in the course notes (Kinetics and Dynamics, Eq. 3.1), "
           "Δ[(k − 1)/k]/ΔT. The shorter form (1/k²)·Δk/ΔT assumes the reactor starts near k = 1, and the notes state it must be modified "
           "when k ≠ 1. Here k_{eff} is 1.39–1.50, so that form would give −17.7 or −20.5 pcm/K for the total coefficient depending on which k "
           "is used. The exact difference of 1/k is used instead; it is equivalent to Δk/(k_{CZP} k_{X} ΔT)."),
      blank,
      para("The uncertainty is propagated from the two independent runs as"),
      eq("σ_{Δρ} = √[ (σ_{CZP}/k_{CZP}^{2})^{2} + (σ_{X}/k_{X}^{2})^{2} ],   σ_{α} = σ_{Δρ} / ΔT"),
      para(f"The total coefficient uses X = HFP and the change in water temperature, ΔT = 565 − 293.6 = {DT_MOD:.1f} K. "
           f"The fuel (Doppler) coefficient uses X = FUEL, where only the fuel is heated, with ΔT = 900 − 293.6 = {DT_FUEL:.1f} K. "
           f"The moderator coefficient uses X = MOD, where only the water is heated and expanded, with ΔT = {DT_MOD:.1f} K. "
           "All coefficients are computed with the rods out."),
      blank,
      caption("Table", 3, "Reactivity coefficients and control parameters for the reactor at BOL (ACO, 13.00 wt% U-235)."),
      table([["Coefficient", "Δρ (pcm)", "ΔT (K)", "Value"],
             ["Total temperature coefficient, α_{T} (CZP → HFP)", pcm(R["drho_total"]), f"{DT_MOD:.1f}", M(f"{a_tot[0]:.2f} ± {a_tot[1]:.2f} pcm/K")],
             ["Fuel (Doppler) coefficient, α_{F} (CZP → FUEL)", pcm(R["drho_fuel"]), f"{DT_FUEL:.1f}", M(f"{a_dop[0]:.2f} ± {a_dop[1]:.2f} pcm/K")],
             ["Moderator coefficient, α_{M} (CZP → MOD)", pcm(R["drho_mod"]), f"{DT_MOD:.1f}", M(f"{a_mod[0]:.2f} ± {a_mod[1]:.2f} pcm/K")],
             ["Integral rod worth at CZP (ρ_{ACI} − ρ_{ACO})", "—", "—", M(f"{pcm((-R['rw_czp'][0], R['rw_czp'][1]))} pcm")],
             ["Integral rod worth at HFP (ρ_{ACI} − ρ_{ACO})", "—", "—", M(f"{pcm((-R['rw_hfp'][0], R['rw_hfp'][1]))} pcm")],
             ["Shutdown reactivity at CZP ACI (ρ = 1 − 1/k)", "—", "—",
              M(f"{-R['sdm_czp'][0]:,.0f} ± {R['sdm_czp'][1]:.0f} pcm (subcritical)")]],
            [3404, 1700, 1000, 2400]),
      blank,
      para(f"**All three temperature coefficients are negative**, so the core is self-limiting: a rise in temperature reduces reactivity. "
           f"The total coefficient is {M(f'{a_tot[0]:.2f} ± {a_tot[1]:.2f}')} pcm/K."),
      blank,
      para(f"**The moderator effect dominates.** Heating the water alone removes {abs(R['drho_mod'][0]):,.0f} pcm, about 80 % of the total "
           f"change of {abs(R['drho_total'][0]):,.0f} pcm. Hot water at 0.72 g/cm³ slows neutrons down less effectively than cold water at "
           "0.998 g/cm³, and because the lattice is under-moderated (Figure 1) this loss of moderation lowers k_{eff}. The thermal spectrum also "
           "shifts to higher energy as the water heats up, which further reduces the fission rate in U-235."),
      blank,
      para(f"**The Doppler coefficient is small but negative** ({M(f'{a_dop[0]:.2f}')} pcm/K). Heating the fuel broadens the U-238 capture "
           "resonances, so more neutrons are captured while slowing down. The effect is weaker than in a typical commercial PWR (a few pcm/K) because the fuel is 13 % U-235, so there is less U-238 per unit of fissile material. It is still important for safety "
           "because it acts immediately on the fuel temperature, before heat reaches the water."),
      blank,
      para(f"The course notes describe Doppler as the main contributor to the total temperature coefficient in thermal reactors. In this "
           f"design it is not: from CZP to HFP the fuel effect is {abs(R['drho_fuel'][0]):,.0f} pcm against {abs(R['drho_mod'][0]):,.0f} pcm "
           "for the moderator. Two features of the design cause this. The high enrichment leaves less U-238 to broaden, and the "
           "under-moderated lattice makes the core very sensitive to water density."),
      blank,
      para(f"**The two effects are not exactly additive.** Fuel + moderator gives {abs(R['drho_fuel'][0] + R['drho_mod'][0]):,.0f} pcm, "
           f"{abs(R['residual'][0]):.0f} ± {R['residual'][1]:.0f} pcm less than the combined CZP → HFP change. The difference is about 4σ, so it is "
           "real: with hot, less dense water the spectrum is harder and more neutrons slow down through the U-238 resonances, so the Doppler "
           "effect is slightly stronger when both are heated together."),
      blank,
      para("Note on the shutdown margin: the formula SDM = 1/k_{ACI} − 1 gives +2,429 pcm, which is positive for a subcritical core. "
           "Written as reactivity, ρ = 1 − 1/k = −2,429 ± 54 pcm. Either way, the core is subcritical with all rods in at CZP."),
      blank,
      h2("2.3 (Optional) Flux spectrum per unit lethargy at ACI and ACO"),
      para("Figure 2 shows the neutron flux in the fuel per unit lethargy at HFP with the rods in and out. The flux was tallied in 300 "
           "logarithmically spaced energy groups, divided by the lethargy width of each group, ln(E_{hi}/E_{lo}), and normalised to unit total "
           "fuel flux so the two shapes can be compared directly."),
      blank,
      figure(f"{P}/bol_E13.0/spectrum.png", 0.85),
      caption("Figure", 2, "Fuel flux per unit lethargy at HFP, BOL, for ACO (blue) and ACI (red), normalised to unit total fuel flux.", keep=False),
      para(f"Both spectra show a fast peak between about 0.3 and 3 MeV (the narrow dips there are oxygen resonances), a flat 1/E slowing-down region with dips at the U-238 resonances (about 6.7 eV and "
           f"above), and a thermal peak below 1 eV. Inserting the rods hardens the spectrum: the fraction of fuel flux below 0.625 eV falls from "
           f"{100 * R['thermal_frac_HFP_ACO']:.1f} % (ACO) to {100 * R['thermal_frac_HFP_ACI']:.1f} % (ACI), because the B-10 in the rods "
           "absorbs neutrons most strongly at thermal energies (its cross-section varies as 1/v). The thermal fraction is small in both cases "
           "because the lattice is under-moderated and highly enriched."),
      blank,
      h2("2.4 (Optional) Assembly-wise power density distribution for ACI and ACO"),
      para("Figure 3 shows the fission power in each of the 21 fuel assemblies at HFP, normalised so that the average assembly is 1.0."),
      blank,
      figure(f"{P}/bol_E13.0/assembly_power.png"),
      caption("Figure", 3, "Relative assembly power at HFP, BOL, for ACO (left) and ACI (right). The average over the 21 fuelled assemblies is 1.0.", keep=False),
      para(f"With the rods out the power peaks in the centre assembly at {R['power_HFP_ACO']['peak']:.3f} times the average, and the lowest "
           f"assembly is at {R['power_HFP_ACO']['min']:.3f}. This is the expected shape for a small core: neutrons leak from the "
           f"edge assemblies into the water reflector, so the flux is highest in the centre. With the rods in, the peak falls to {R['power_HFP_ACI']['peak']:.3f} and the minimum rises "
           f"to {R['power_HFP_ACI']['min']:.3f}. The rods absorb most strongly where the flux is highest, which flattens the distribution."),
      blank,
      para("Symmetric assemblies differ by up to about 3 % (ACO) and 4.5 % (ACI), several times the tallied relative error of 0.3–0.4 %. "
           "OpenMC's tally errors ignore the correlation between batches, so the true uncertainty on the assembly powers is larger than the "
           "quoted value."),
      blank,
      h1("End of Life (EOL) Analysis"),
      para("The depletion calculation was run at HFP with all rods out at a constant 20 MWth, using OpenMC's CECM predictor-corrector "
           "integrator with the chain_endfb80_pwr depletion chain and energy-deposition normalisation. Each transport solve used 10,000 particles "
           "per batch for 150 batches (50 inactive). The whole core was treated as one depletable fuel material."),
      blank,
      para("**Time steps.** 0.5, 1.5, 3, 5, 10, 10, 30 and 30 days, then 182.6-day (half-year) steps to 10.25 years: 28 steps in total. "
           "The short early steps resolve the build-up of Xe-135 (equilibrium within a few days) and Sm-149 (tens of days), when k changes quickly. "
           "After that k falls slowly and almost linearly, so half-year steps are enough."),
      blank,
      figure(f"{P}/deplete_E13.0/letdown.png", 0.85),
      caption("Figure", 4, "Letdown curve: k_eff versus effective full-power years (HFP, ACO, 20 MWth).", keep=False),
      blank,
      caption("Table", 4, "k_eff over the life of the core (±1σ ≈ 0.0009 at every point)."),
      table([["EFPY", "k_{eff}", "EFPY", "k_{eff}"]] +
            [[a, b, c, d] for (a, b), (c, d) in zip(
                [("0 (BOL)", "1.39226"), ("0.014 (5 d)", "1.38740"), ("0.082 (30 d)", "1.38585"), ("0.246 (90 d)", "1.38115"),
                 ("1.25", "1.36244"), ("2.25", "1.35011"), ("3.25", "1.33862")],
                [("4.25", "1.32456"), ("5.25", "1.31366"), ("6.25", "1.30409"), ("7.25", "1.29120"),
                 ("8.25", "1.27971"), ("9.25", "1.26969"), ("10.25", "1.25906")])],
            [2126, 2126, 2126, 2126]),
      blank,
      para(f"**Lifetime.** k_{{eff}} drops by about 0.5 % in the first 30 days as Xe-135 and Sm-149 build in, then falls by about 0.012 per "
           f"year. It is still {float(let[-1]['k']):.3f} at 10.25 EFPY (23.3 GWd/tHM), so the reactor never reaches k = 1 within the run and the "
           "lifetime is longer than 10.25 EFPY. This meets the 4 EFPY requirement with a large margin."),
      blank,
      para("**Limitations.** The depletion is zero-dimensional (one fuel material for the whole core, so no spatial burnup), the rods are "
           "out for the whole calculation, and k_{eff} is the uncontrolled value: in operation the rods would be partly inserted to hold the "
           "core critical. The large excess reactivity also means the core could be designed with lower enrichment for lifetime alone; "
           "the enrichment is set by the cold-shutdown limit instead (Section 2.1)."),
      blank]

new = "".join(X)

# replace from BOL heading up to (not including) the Transient heading
b = doc.find("<w:body>")
hb = doc.find("Beginning of Life (BOL) Analysis</w:t></w:r><w:bookmarkEnd")
start = max(doc.rfind("<w:p ", 0, hb), doc.rfind("<w:p>", 0, hb))
t_idx = doc.find(">Transient Analysis<")
end = doc.rfind("<w:p ", 0, t_idx)
assert b < start < end, (start, end)
doc = doc[:start] + new + doc[end:]
open(f"{T}/word/document.xml", "w").write(doc)
open(f"{T}/word/_rels/document.xml.rels", "w").write(rels)
print("ok", len(doc))
