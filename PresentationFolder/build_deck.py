#!/usr/bin/env python3
"""build_deck.py — assemble the ATP x morphology 'ongoing/future project' deck.

Reads figures from Presentation/figures/ and emits ATP_Morph_ongoing_project.pptx.
Self-contained slide spec; mirrors Presentation/outline.md. Requires python-pptx (+ Pillow if available).
"""
import os
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR

try:
    from PIL import Image
    def img_wh(p):
        with Image.open(p) as im:
            return im.size
except Exception:
    def img_wh(p):
        return (1600, 760)

ROOT = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(ROOT, "figures")
OUT = os.path.join(ROOT, "ATP_Morph_ongoing_project.pptx")

NAVY = RGBColor(0x1A, 0x36, 0x5D)
BLUE = RGBColor(0x2B, 0x6C, 0xB0)
GREY = RGBColor(0x44, 0x44, 0x44)
GREEN = RGBColor(0x1E, 0x6B, 0x3A)
RUST = RGBColor(0xB0, 0x3A, 0x2E)
SW, SH = Inches(13.333), Inches(7.5)

prs = Presentation()
prs.slide_width, prs.slide_height = SW, SH
BLANK = prs.slide_layouts[6]


def slide():
    return prs.slides.add_slide(BLANK)


def title_bar(s, text, sub=None):
    tb = s.shapes.add_textbox(Inches(0.55), Inches(0.28), Inches(12.2), Inches(1.0))
    tf = tb.text_frame; tf.word_wrap = True
    p = tf.paragraphs[0]; r = p.add_run(); r.text = text
    r.font.size = Pt(26); r.font.bold = True; r.font.color.rgb = NAVY
    if sub:
        p2 = tf.add_paragraph(); r2 = p2.add_run(); r2.text = sub
        r2.font.size = Pt(13); r2.font.italic = True; r2.font.color.rgb = GREY
    # accent rule
    ln = s.shapes.add_shape(1, Inches(0.55), Inches(1.28), Inches(12.2), Pt(2.2))
    ln.fill.solid(); ln.fill.fore_color.rgb = BLUE; ln.line.fill.background()


def bullets(s, items, top=1.5, left=0.7, width=12.0, height=5.4, size=17):
    tb = s.shapes.add_textbox(Inches(left), Inches(top), Inches(width), Inches(height))
    tf = tb.text_frame; tf.word_wrap = True
    for i, it in enumerate(items):
        lvl = 0
        if isinstance(it, tuple):
            it, lvl = it
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.level = lvl
        r = p.add_run(); r.text = ("•  " if lvl == 0 else "–  ") + it
        r.font.size = Pt(size - 2 * lvl); r.font.color.rgb = GREY
        p.space_after = Pt(6)


def image(s, name, top=1.55, max_w=11.7, max_h=5.45):
    p = os.path.join(FIG, name)
    w, h = img_wh(p); ar = w / h
    iw, ih = max_w, max_w / ar
    if ih > max_h:
        ih, iw = max_h, max_h * ar
    left = (13.333 - iw) / 2
    s.shapes.add_picture(p, Inches(left), Inches(top), width=Inches(iw), height=Inches(ih))


def cap(s, text, top=7.02):
    tb = s.shapes.add_textbox(Inches(0.55), Inches(top), Inches(12.2), Inches(0.4))
    p = tb.text_frame.paragraphs[0]; r = p.add_run(); r.text = text
    r.font.size = Pt(11); r.font.italic = True; r.font.color.rgb = GREY


# ---- Slide 1: title ----
s = slide()
box = s.shapes.add_textbox(Inches(0.8), Inches(2.4), Inches(11.7), Inches(2.6))
tf = box.text_frame; tf.word_wrap = True
p = tf.paragraphs[0]; r = p.add_run()
r.text = "Single-cell ATP × mitochondrial morphology"
r.font.size = Pt(40); r.font.bold = True; r.font.color.rgb = NAVY
p2 = tf.add_paragraph(); r2 = p2.add_run()
r2.text = "A dose-resolved coupling screen — what we can and cannot yet conclude"
r2.font.size = Pt(22); r2.font.color.rgb = BLUE
p3 = tf.add_paragraph(); r3 = p3.add_run()
r3.text = "ONGOING / FUTURE PROJECT   ·   H. Cheng, Gerencser Lab   ·   2026-06-22"
r3.font.size = Pt(15); r3.font.bold = True; r3.font.color.rgb = GREEN
p3.space_before = Pt(18)

# ---- content slides ----
S = [
    ("The question", None, None, [
        "Beta-cell mitochondrial dysfunction couples ATP and mitochondrial morphology — but which drives which?",
        "Premise: use single-cell heterogeneity in a chronic drug screen to ORDER ATP ↔ morphology, strongest where the dose-response is steep.",
        "Per-cell readouts: ATeam FRET ratio (ATP proxy) and mitochondrial morphology (eccentricity / fibers).",
    ]),
    ("Data & design", None, None, [
        "538,455 cells · 720 wells · 3 plates (DST1/2/3) · 218 conditions.",
        "DMSO control + 9-point dose-responses: FCCP+Oligomycin, MIC-100, COH-SR4, Doxazosin, …",
        "Cross-sectional snapshot (one frame per cell).",
        "BINDING CONSTRAINT: every drug/dose = 3 wells (1/plate); only DMSO_10 has 66 wells. This governs everything.",
    ]),
    ("How we analyzed it — and what we refused to do", None, None, [
        "Nominating screen, NOT confirmatory: with 3 wells/condition no calibrated treatment p exists (sign-test floor p = 0.25).",
        "Evidence = 3 per-plate paired differences + sign-consistency.",
        "Rejected on review: lmer + mediate() (fake precision) and a 3-well cluster bootstrap (degenerate). CIs only for the 66-well control.",
        "Direction non-identifiable (cross-sectional + plausible common ΔΨm driver) → symmetric coupling, never an arrow.",
    ]),
    ("Robust result 1 — the dose-response landscape", None, "fig1_doseresponse_cv.png", [
        "MIC-100 depletes ATP −49% (−7.6 control-SD), correctly signed — confirms the sensor can read ATP loss.",
        "COH-SR4 is dose-ordered: eccentricity collapses by ≤1 µM; median-ATP changes only >1.5 µM. Doxazosin ≈ null.",
    ]),
    ("The heterogeneity rise is real — but on a different metric", None, "fig6_metric_substitution.png", [
        "Cross-cell spread of MEDIAN eccentricity genuinely rises across the COH-SR4 1→3 µM transition and SURVIVES mean-decoupling (logit-SD +15%, MAD +24% over 1→1.5 µM) — not just a CV/mean-collapse artifact.",
        "Caveats: it is NOT the pre-registered fragmentation metric morph_var_ecc (no transition peak there); the 1.5→3 µM increment is survivor-exposed, but the 1→1.5 µM core is survivor-clean (retention flat ~0.74).",
    ]),
    ("Robust result 2 — the coupling is weak", None, "fig4_coupling_shrinkage.png", [
        "The 0.117 control coupling corrected only the ATP side; symmetric mean-correction drops it to r = 0.067 (r² ≈ 0.4%).",
        "Honest read: the ATP↔morphology coupling is at most r ≈ 0.07 — a weak common-driver signal, not a strong mediator path.",
        "At ≤0.5% shared variance, the data cannot separate a weak shared-mito-state coupling from ATP and morphology INDEPENDENTLY tracking dose — a shared upstream state is the hypothesis to test, not a result.",
    ]),
    ("…and un-pinnable exactly where we needed it", None, "fig2_coupling_by_dose.png", [
        "At the 3-well transition doses, per-plate r ranges up to 0.30 — larger than the estimate itself.",
        "The premise (resolve ordering AT the transition) lands on the least-estimable quantity in the dataset.",
    ]),
    ("Direction cannot be resolved here", None, None, [
        "Partial r is symmetric (= √(b_morph·b_atp)); the slope asymmetry (0.038 vs 0.358) is just the variance ratio — no directional content.",
        "The two mediation orderings give OPPOSITE-sign indirect estimates (MIC-100 +1.01 vs −0.09) — the fingerprint of non-identification.",
        "Cross-sectional data carry no temporal precedence to break the tie.",
    ]),
    ("Treatment effects & the ATP-'rise' artifacts (two different cases)", None, "fig5_retention_by_dose.png", [
        "FCCP+Oligomycin ATP 'rise' is the WRONG sign for an uncoupler on a synthase block → likely a pH-sensitive ATeam ratiometric / saturation artifact. NOT survivor-driven: FCCP retains ~0.95 vs its Oligomycin vehicle.",
        "COH-SR4 '>1 µM ATP surge' is a different case: REAL survivor selection (retention 0.74→0.35) + 2.2× ATP-SD inflation → candidate artifact unless an orthogonal readout supports it.",
        "MIC-100's correctly-signed −49% depletion is the sensor sanity check that makes both rises stand out.",
        "Built-in falsification test: FCCP+Oligomycin MUST depolarize ΔΨm — a TMRM channel showing depolarization while ATeam 'rises' would PROVE the ATeam artifact outright (one experiment, clean yes/no).",
    ]),
    ("What's solid vs what isn't", "TABLE", None, None),
    ("Why it's inconclusive — limitations", None, None, [
        "3-well treatment replication caps all treatment inference.",
        "No direct ΔΨm channel → 'uncoupling' and the common-cause DAG T → ΔΨm → {ATP, Morph} are UNFALSIFIABLE here; pH-sensitive ATeam can't substitute.",
        "Cross-sectional → no temporal ordering. Survivor/collider exposure at high doses.",
    ]),
    ("Ongoing / Future directions", None, None, [
        "The single highest-leverage experiment: re-run at ≥8 wells/dose with a TMRM/JC-1 (ΔΨm) + PercevalHR/biochemical ATP co-channel and a pH reporter — one design that gives (i) the orthogonal ATP truth (the FCCP falsification test), (ii) the pH/saturation channels to de-confound atp_var, and (iii) the well replication for treatment-level inference.",
        "Go time-resolved / live to convert co-movement into ORDERING (the original aim).",
        "For now, lead with the well-powered control coupling + the descriptive dose-response landscape.",
        "Status: nominating screen complete; hypotheses + the exact experiments to test them are defined — carried forward as an active project.",
    ]),
    ("Appendix — treatment-effect screen (per-plate)", None, "fig3_treatment_screen.png", [
        "Per-plate standardized drug-vs-baseline differences (orange = mean, grey = per-plate); 3 wells → no CI, consistency is the evidence.",
    ]),
]

for title, special, fig, items in S:
    s = slide()
    title_bar(s, title)
    if special == "TABLE":
        rows = [("Solid (reproduced, plate-robust)", "Soft / not established"),
                ("MIC-100 ATP depletion (sensor sanity)", "the ATP↔morph coupling (≤0.5% variance)"),
                ("dose-response landscape, event ordering & a real (mean-decoupled) median-ecc heterogeneity rise", "heterogeneity = the registered morph_var_ecc metric"),
                ("rigorous, honest, reproducible methodology", "the FCCP / COH ATP 'rises' (artifact-suspect)"),
                ("direction non-identifiable given the measured variables", "any causal arrow (ATP→morph or reverse)")]
        tbl = s.shapes.add_table(len(rows), 2, Inches(0.7), Inches(1.7),
                                 Inches(12.0), Inches(4.6)).table
        tbl.columns[0].width = Inches(6.0); tbl.columns[1].width = Inches(6.0)
        for ri, (a, b) in enumerate(rows):
            for ci, txt in enumerate((a, b)):
                cell = tbl.cell(ri, ci); cell.text = txt
                par = cell.text_frame.paragraphs[0]
                par.runs[0].font.size = Pt(14)
                if ri == 0:
                    par.runs[0].font.bold = True; par.runs[0].font.color.rgb = RGBColor(0xFF, 0xFF, 0xFF)
                    cell.fill.solid(); cell.fill.fore_color.rgb = (GREEN if ci == 0 else RUST)
                else:
                    par.runs[0].font.color.rgb = (GREEN if ci == 0 else RUST)
        continue
    if items:
        bullets(s, items, top=(1.5 if not fig else 1.45),
                height=(5.4 if not fig else 1.35), size=(18 if not fig else 15))
    if fig:
        image(s, fig, top=(2.85 if items else 1.6), max_h=(4.1 if items else 5.4))

prs.save(OUT)
print("wrote", OUT, "with", len(prs.slides._sldIdLst), "slides")
