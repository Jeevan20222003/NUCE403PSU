"""Fill results slides 4-6 of the NUCE 403 group-project deck template."""
import json, os, re, shutil
from xml.sax.saxutils import escape
from PIL import Image

D = os.path.dirname(os.path.abspath(__file__))
U = f"{D}/u"
P = os.path.expanduser("~/nuce403_project")
R = json.load(open(f"{P}/bol_E13.0/bol_results.json"))
C = R["cases"]

NAVY, BLUE, TINT, GREY, GREEN = "1E407C", "009CDE", "EAF2FA", "595959", "2E7D32"
X0, XW = 838200, 10515600          # content area from layout 13
YT = 1150000                        # content top
YB = 6000000                        # above the footer band
IN = 914400

nid = [100]
def _id():
    nid[0] += 1
    return nid[0]

def run(t, sz=1600, b=False, color=None, i=False, baseline=None):
    a = f' sz="{sz}"' + (' b="1"' if b else "") + (' i="1"' if i else "") + (f' baseline="{baseline}"' if baseline else "")
    fill = f'<a:solidFill><a:srgbClr val="{color}"/></a:solidFill>' if color else ""
    return f'<a:r><a:rPr lang="en-US"{a} dirty="0">{fill}</a:rPr><a:t>{escape(t)}</a:t></a:r>'

def rich(s, sz=1600, color=None, b=False):
    """_{x} subscript, **x** bold."""
    out = []
    for tok in re.split(r"(_\{[^}]*\}|\*\*[^*]+\*\*)", s):
        if not tok: continue
        if tok.startswith("_{"): out.append(run(tok[2:-1], sz, b, color, baseline="-25000"))
        elif tok.startswith("**"): out.append(run(tok[2:-2], sz, True, color))
        else: out.append(run(tok, sz, b, color))
    return "".join(out)

def para(s, sz=1600, color="262626", b=False, algn="l", bullet=False, after=600):
    bu = '<a:buFont typeface="Arial"/><a:buChar char="&#8226;"/>' if bullet else "<a:buNone/>"
    ind = ' marL="285750" indent="-285750"' if bullet else ' marL="0" indent="0"'
    return (f'<a:p><a:pPr algn="{algn}"{ind}><a:spcAft><a:spcPts val="{after}"/></a:spcAft>{bu}</a:pPr>'
            f'{rich(s, sz, color, b)}</a:p>')

def textbox(name, x, y, w, h, paras, fill=None, anchor="t", inset=91440):
    f = f'<a:solidFill><a:srgbClr val="{fill}"/></a:solidFill>' if fill else "<a:noFill/>"
    geom = "roundRect" if fill else "rect"
    adj = '<a:avLst><a:gd name="adj" fmla="val 6000"/></a:avLst>' if fill else "<a:avLst/>"
    return (f'<p:sp><p:nvSpPr><p:cNvPr id="{_id()}" name="{escape(name)}"/><p:cNvSpPr txBox="1"/><p:nvPr/></p:nvSpPr>'
            f'<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm><a:prstGeom prst="{geom}">{adj}</a:prstGeom>{f}<a:ln><a:noFill/></a:ln></p:spPr>'
            f'<p:txBody><a:bodyPr wrap="square" lIns="{inset}" tIns="{inset}" rIns="{inset}" bIns="{inset}" anchor="{anchor}"><a:normAutofit/></a:bodyPr><a:lstStyle/>{"".join(paras)}</p:txBody></p:sp>')

def picture(slide_rels, name, path, x, y, w, alt):
    k = len(re.findall(r"<Relationship ", slide_rels[0])) + 1
    rid = f"rIdImg{k}"
    media = f"res_{os.path.basename(os.path.dirname(path))}_{os.path.basename(path)}"
    shutil.copy(path, f"{U}/ppt/media/{media}")
    slide_rels[0] = slide_rels[0].replace("</Relationships>",
        f'<Relationship Id="{rid}" Type="http://schemas.openxmlformats.org/officeDocument/2006/relationships/image" Target="../media/{media}"/></Relationships>')
    pw, ph = Image.open(path).size
    h = int(w * ph / pw)
    return (f'<p:pic><p:nvPicPr><p:cNvPr id="{_id()}" name="{escape(name)}" descr="{escape(alt)}"/><p:cNvPicPr><a:picLocks noChangeAspect="1"/></p:cNvPicPr><p:nvPr/></p:nvPicPr>'
            f'<p:blipFill><a:blip r:embed="{rid}"/><a:stretch><a:fillRect/></a:stretch></p:blipFill>'
            f'<p:spPr><a:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{w}" cy="{h}"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom></p:spPr></p:pic>'), h

def table(name, x, y, widths, rows, row_h=420000, sz=1500):
    def cell(t, hdr, first):
        fill = NAVY if hdr else ("F2F2F2" if first else "FFFFFF")
        col = "FFFFFF" if hdr else "262626"
        ln = '<a:lnL w="6350"><a:solidFill><a:srgbClr val="BFBFBF"/></a:solidFill></a:lnL><a:lnR w="6350"><a:solidFill><a:srgbClr val="BFBFBF"/></a:solidFill></a:lnR><a:lnT w="6350"><a:solidFill><a:srgbClr val="BFBFBF"/></a:solidFill></a:lnT><a:lnB w="6350"><a:solidFill><a:srgbClr val="BFBFBF"/></a:solidFill></a:lnB>'
        return (f'<a:tc><a:txBody><a:bodyPr/><a:lstStyle/><a:p><a:pPr algn="{"l" if first else "ctr"}"/>{rich(t, sz, col, hdr or first)}</a:p></a:txBody>'
                f'<a:tcPr marL="91440" marR="91440" marT="45720" marB="45720" anchor="ctr">{ln}<a:solidFill><a:srgbClr val="{fill}"/></a:solidFill></a:tcPr></a:tc>')
    grid = "".join(f'<a:gridCol w="{w}"/>' for w in widths)
    body = "".join(f'<a:tr h="{row_h}">' + "".join(cell(t, ri == 0, ci == 0) for ci, t in enumerate(r)) + "</a:tr>" for ri, r in enumerate(rows))
    return (f'<p:graphicFrame><p:nvGraphicFramePr><p:cNvPr id="{_id()}" name="{escape(name)}"/><p:cNvGraphicFramePr><a:graphicFrameLocks noGrp="1"/></p:cNvGraphicFramePr><p:nvPr/></p:nvGraphicFramePr>'
            f'<p:xfrm><a:off x="{x}" y="{y}"/><a:ext cx="{sum(widths)}" cy="{row_h * len(rows)}"/></p:xfrm>'
            f'<a:graphic><a:graphicData uri="http://schemas.openxmlformats.org/drawingml/2006/table"><a:tbl><a:tblPr firstRow="1" bandRow="0"/><a:tblGrid>{grid}</a:tblGrid>{body}</a:tbl></a:graphicData></a:graphic></p:graphicFrame>')

def fill_slide(n, title, shapes_fn):
    sp = f"{U}/ppt/slides/slide{n}.xml"
    rp = f"{U}/ppt/slides/_rels/slide{n}.xml.rels"
    x = open(sp).read()
    rels = [open(rp).read()]
    # retitle
    x = re.sub(r'(<p:ph type="title"/>.*?<a:t>)[^<]*(</a:t>)', lambda m: m.group(1) + escape(title) + m.group(2), x, count=1, flags=re.S)
    # drop the instruction placeholder (idx=1)
    x = re.sub(r'<p:sp><p:nvSpPr><p:cNvPr id="\d+" name="Content Placeholder[^"]*">.*?</p:sp>', "", x, count=1, flags=re.S)
    x = x.replace("</p:spTree>", shapes_fn(rels) + "</p:spTree>")
    open(sp, "w").write(x)
    open(rp, "w").write(rels[0])

k = lambda c: f"{C[c]['k']:.5f} ± {C[c]['sk']:.5f}"
DT = 565.0 - 293.6
a_tot = (R["drho_total"][0] / DT, R["drho_total"][1] / DT)
a_dop = (R["drho_fuel"][0] / 606.4, R["drho_fuel"][1] / 606.4)
a_mod = (R["drho_mod"][0] / DT, R["drho_mod"][1] / DT)
M = lambda s: s.replace("-", "−")

# ---------- slide 4: k_eff + power ----------
def s4(rels):
    L = 4700000
    out = table("k_eff table", X0, YT + 80000, [1700000, 1500000, 1500000],
                [["", "CZP", "HFP"],
                 ["Rods in (ACI)", f"{C['CZP_ACI']['k']:.5f}", f"{C['HFP_ACI']['k']:.5f}"],
                 ["Rods out (ACO)", f"{C['CZP_ACO']['k']:.5f}", f"{C['HFP_ACO']['k']:.5f}"]], row_h=480000, sz=1600)
    out += textbox("k_eff note", X0, YT + 80000 + 3 * 480000 + 40000, L, 330000,
                   [para("k_{eff} ± 1σ ≈ 0.0005 · 20,000 particles × 250 batches (50 inactive) · 13.00 wt% U-235", 1100, GREY, after=0)], inset=0)
    out += textbox("Shutdown callout", X0, YT + 2050000, L, 1250000,
                   [para("Cold shutdown: met", 1800, NAVY, b=True, after=400),
                    para(f"k_{{eff}} + 2σ = {C['CZP_ACI']['k']:.5f} + 2 × {C['CZP_ACI']['sk']:.5f} = **{C['CZP_ACI']['k'] + 2 * C['CZP_ACI']['sk']:.5f}** ≤ 0.98", 1500, after=300),
                    para("This limit set the enrichment: 13.25 wt% failed (0.98053)", 1300, GREY, after=0)], fill=TINT, inset=137160)
    out += textbox("Rod worth", X0, YT + 3420000, L, 700000,
                   [para(f"Rod worth (ρ_{{ACI}} − ρ_{{ACO}}): **−{R['rw_czp'][0]:,.0f} pcm** cold, **−{R['rw_hfp'][0]:,.0f} pcm** hot", 1500, after=200),
                    para("No soluble boron: the B₄C rods hold all the excess reactivity", 1300, GREY, after=0)], inset=0)
    rx = X0 + L + 300000
    rw = X0 + XW - rx
    pic, h = picture(rels, "Assembly power map", f"{P}/bol_E13.0/assembly_power.png", rx, YT + 250000, rw,
                     "Relative assembly power at HFP for rods out (peak 1.617) and rods in (peak 1.323)")
    out += pic
    out += textbox("Power caption", rx, YT + 250000 + h + 80000, rw, 1000000,
                   [para("Assembly power at HFP (average = 1.0)", 1500, NAVY, b=True, after=300),
                    para(f"Peak in the centre assembly: **{R['power_HFP_ACO']['peak']:.2f}** rods out → **{R['power_HFP_ACI']['peak']:.2f}** rods in. Inserting the rods flattens the power shape.", 1300, after=0)], inset=0)
    return out

# ---------- slide 5: feedback ----------
def s5(rels):
    L = 4300000
    out = textbox("Total coefficient", X0, YT + 80000, L, 1700000,
                  [para("Total temperature coefficient", 1500, GREY, after=200),
                   para(M(f"{a_tot[0]:.2f} ± {a_tot[1]:.2f} pcm/K"), 3600, NAVY, b=True, after=300),
                   para("Negative: the core slows itself down as it heats up", 1500, GREEN, b=True, after=0)],
                  fill=TINT, inset=182880)
    out += table("Coefficient table", X0, YT + 1950000, [2100000, 2200000],
                 [["Component", "Value (pcm/K)"],
                  ["Moderator, α_{M}", M(f"{a_mod[0]:.2f} ± {a_mod[1]:.2f}")],
                  ["Fuel (Doppler), α_{F}", M(f"{a_dop[0]:.2f} ± {a_dop[1]:.2f}")],
                  ["Total, α_{T}", M(f"{a_tot[0]:.2f} ± {a_tot[1]:.2f}")]], row_h=430000, sz=1500)
    out += textbox("Formula", X0, YT + 1950000 + 4 * 430000 + 80000, L, 700000,
                   [para("α = (1/k_{CZP} − 1/k_{X}) / ΔT", 1500, NAVY, b=True, after=200),
                    para("ΔT = 271.4 K (water) for total and moderator, 606.4 K (fuel) for Doppler", 1100, GREY, after=0)], inset=0)
    rx = X0 + L + 400000
    rw = X0 + XW - rx
    out += textbox("Explanation", rx, YT + 80000, rw, YB - YT - 160000,
                   [para("Why it is negative", 2000, NAVY, b=True, after=600),
                    para(f"**Moderator effect dominates (~80%).** Hot water is 28% less dense, so it slows neutrons less. Our lattice is under-moderated, so less moderation means lower k.", 1500, bullet=True, after=900),
                    para(f"**Doppler is small but acts first.** Hot fuel broadens the U-238 capture resonances. It is small because 13% fuel has less U-238 than standard PWR fuel.", 1500, bullet=True, after=900),
                    para(f"**The two effects interact.** Fuel + moderator alone fall {abs(R['residual'][0]):.0f} ± {R['residual'][1]:.0f} pcm short of the combined change: harder spectrum when hot strengthens the Doppler.", 1500, bullet=True, after=900),
                    para("All coefficients at BOL with rods out, from CZP to HFP / FUEL / MOD states", 1200, GREY, after=0)], inset=0)
    return out

# ---------- slide 6: EOL ----------
def s6(rels):
    lw = 6000000
    pic, h = picture(rels, "Letdown curve", f"{P}/deplete_E13.0/letdown.png", X0, YT + 100000, lw,
                     "Letdown curve: k_eff falls from 1.392 at BOL to 1.259 at 10.25 EFPY, never reaching 1.0")
    out = pic
    out += textbox("Letdown caption", X0, YT + 100000 + h + 60000, lw, 400000,
                   [para("HFP, rods out, 20 MWth · 28 depletion steps (0.5 days to 182.6 days) · ±1σ ≈ 0.0009", 1100, GREY, after=0)], inset=0)
    rx = X0 + lw + 350000
    rw = X0 + XW - rx
    out += textbox("Lifetime card", rx, YT + 100000, rw, 1500000,
                   [para("Lifetime", 1500, GREY, after=100),
                    para("> 10.25 EFPY", 3600, NAVY, b=True, after=200),
                    para("Requirement: 4 EFPY · met", 1500, GREEN, b=True, after=0)], fill=TINT, inset=182880)
    out += textbox("k card", rx, YT + 1750000, rw, 1300000,
                   [para("k_{eff}, rods out", 1500, GREY, after=100),
                    para("1.392 → 1.259", 3000, NAVY, b=True, after=200),
                    para("BOL to 10.25 EFPY (23.3 GWd/tHM)", 1300, after=0)], fill=TINT, inset=182880)
    out += textbox("EOL notes", rx, YT + 3200000, rw, 1500000,
                   [para("k never reaches 1.0 in the run, so lifetime is a lower bound", 1300, bullet=True, after=400),
                    para("Xe-135 and Sm-149 take ~0.5% of k in the first 30 days, then k falls ~0.012/year", 1300, bullet=True, after=400),
                    para("Whole core depleted as one material (no spatial burnup)", 1300, bullet=True, after=0)], inset=0)
    return out

fill_slide(4, "Results at BOL: k-eff and power distribution", s4)
fill_slide(5, "Results at BOL: thermal feedback", s5)
fill_slide(6, "Results at EOL: letdown curve and lifetime", s6)
print("ok")
