"""Builds slides 2 and 3 of the STAT 562 talk: the method diagram and the
worked zero-cell tables. Writes docs/slides_2_3.pptx in the repo."""
import sys
from pptx import Presentation
from pptx.util import Inches, Pt
from pptx.dml.color import RGBColor
from pptx.enum.shapes import MSO_SHAPE
from pptx.enum.text import PP_ALIGN, MSO_ANCHOR
from pptx.enum.dml import MSO_LINE_DASH_STYLE

OUT = sys.argv[1]
INK = RGBColor(0x1F, 0x3A, 0x44)      # dark slate: text and titles
MUTED = RGBColor(0x5B, 0x6B, 0x73)
TEAL = RGBColor(0x0F, 0x7C, 0x7A)     # accent
TEAL_LT = RGBColor(0xE3, 0xF1, 0xF0)
CARD = RGBColor(0xF2, 0xF5, 0xF6)
LINE = RGBColor(0xC9, 0xD3, 0xD7)
RED = RGBColor(0xB0, 0x3A, 0x2E)
RED_LT = RGBColor(0xF6, 0xD5, 0xD0)
AMBER = RGBColor(0xB9, 0x77, 0x0E)
GREEN = RGBColor(0x2E, 0x7D, 0x32)
WHITE = RGBColor(0xFF, 0xFF, 0xFF)
HEAD, BODY = "Cambria", "Calibri"

prs = Presentation()
prs.slide_width, prs.slide_height = Inches(13.333), Inches(7.5)
BLANK = prs.slide_layouts[6]


def text(slide, x, y, w, h, runs, size=14, color=INK, bold=False, font=BODY,
         align=PP_ALIGN.LEFT, anchor=MSO_ANCHOR.TOP, italic=False, name=None):
    """runs: a string, or a list of paragraphs, each a string or list of (text, opts)."""
    tb = slide.shapes.add_textbox(Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        tb.name = name
    tf = tb.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = tf.margin_top = tf.margin_bottom = 0
    tf.vertical_anchor = anchor
    paras = runs if isinstance(runs, list) else [runs]
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        if i:
            p.space_before = Pt(4)
        for seg in (para if isinstance(para, list) else [(para, {})]):
            t, o = seg
            r = p.add_run()
            r.text = t
            f = r.font
            f.name = o.get("font", font)
            f.size = Pt(o.get("size", size))
            f.bold = o.get("bold", bold)
            f.italic = o.get("italic", italic)
            f.color.rgb = o.get("color", color)
    return tb


def box(slide, x, y, w, h, fill, line=None, shape=MSO_SHAPE.ROUNDED_RECTANGLE,
        dash=False, name=None):
    s = slide.shapes.add_shape(shape, Inches(x), Inches(y), Inches(w), Inches(h))
    if name:
        s.name = name
    s.shadow.inherit = False
    if fill is None:
        s.fill.background()
    else:
        s.fill.solid()
        s.fill.fore_color.rgb = fill
    if line is None:
        s.line.fill.background()
    else:
        s.line.color.rgb = line
        s.line.width = Pt(1.25)
        if dash:
            s.line.dash_style = MSO_LINE_DASH_STYLE.DASH
    if shape == MSO_SHAPE.ROUNDED_RECTANGLE:
        s.adjustments[0] = 0.12
    return s


def label_in(shape, paras, size=13, color=INK, bold=False, align=PP_ALIGN.CENTER):
    tf = shape.text_frame
    tf.word_wrap = True
    tf.margin_left = tf.margin_right = Inches(0.08)
    tf.margin_top = tf.margin_bottom = Inches(0.04)
    tf.vertical_anchor = MSO_ANCHOR.MIDDLE
    for i, para in enumerate(paras):
        p = tf.paragraphs[0] if i == 0 else tf.add_paragraph()
        p.alignment = align
        for t, o in para:
            r = p.add_run()
            r.text = t
            r.font.name = BODY
            r.font.size = Pt(o.get("size", size))
            r.font.bold = o.get("bold", bold)
            r.font.italic = o.get("italic", False)
            r.font.color.rgb = o.get("color", color)


def title(slide, t, sub):
    text(slide, 0.6, 0.45, 12.1, 0.75, t, size=34, bold=True, font=HEAD, name="Title")
    text(slide, 0.6, 1.2, 12.1, 0.4, sub, size=15, color=MUTED, name="Subtitle")


# ---------------------------------------------------------------- slide 2
s = prs.slides.add_slide(BLANK)
title(s, "Three intervals compete: naive, split and unselected full",
      "Each is a 95% Wald interval for β, the conditional smoker–disease log odds ratio. Split uses ε = 0.5 of people for selection.")

lanes = [
    ("Naive", "Same data, twice", [
        [("All n people", {"bold": True})],
        [("Select model", {"bold": True})], [("backward AIC / BIC, all data", {"size": 12})],
        [("Fit selected model", {"bold": True})], [("on the same data", {"size": 12})],
        [("Wald CI for β", {"bold": True})], [("none if XY was dropped", {"size": 12})],
    ], "Data used twice: the interval ignores selection and is too narrow", False),
    ("Split", "Select on A, fit on B", [
        [("Split people", {"bold": True})], [("at random into halves A, B", {"size": 12})],
        [("Select model", {"bold": True})], [("backward AIC / BIC, half A", {"size": 12})],
        [("Fit that model", {"bold": True})], [("on half B only", {"size": 12})],
        [("Wald CI for β", {"bold": True})], [("none if XY was dropped", {"size": 12})],
    ], "Half the data: about 1.4× wider, and zeros in half B can make β not estimable", False),
    ("Full", "No selection", [
        [("All n people", {"bold": True})],
        [("No selection", {"bold": True, "color": MUTED})], [("always (XY, XZ, YZ)", {"size": 12, "color": MUTED})],
        [("Fit full model", {"bold": True})], [("on all the data", {"size": 12})],
        [("Wald CI for β", {"bold": True})], [("always reported", {"size": 12})],
    ], "Can fail to fit, or be biased upward, when there are many sparse sites", True),
]
# group the flat paragraph list into the four steps (step 1 has 1 or 2 paragraphs)
def steps_of(paras, two_line_first):
    out, i = [], 0
    sizes = [2 if two_line_first else 1, 2, 2, 2]
    for k in sizes:
        out.append(paras[i:i + k]); i += k
    return out

y0, lane_h, gap = 2.0, 1.1, 0.72
bx = [2.95, 5.45, 7.95, 10.45]
bw = 2.2
for li, (name, tag, paras, risk, is_full) in enumerate(lanes):
    y = y0 + li * (lane_h + gap)
    lab = box(s, 0.6, y, 2.05, lane_h, TEAL if name != "Full" else INK, name=f"Lane {name}")
    label_in(lab, [[(name, {"bold": True, "size": 20, "color": WHITE})],
                   [(tag, {"size": 12, "color": WHITE})]])
    steps = steps_of(paras, name == "Split")
    for k, para in enumerate(steps):
        skipped = is_full and k == 1
        b = box(s, bx[k], y, bw, lane_h, WHITE if skipped else CARD,
                line=LINE if skipped else None, dash=skipped, name=f"{name} step {k + 1}")
        label_in(b, para, size=14)
        if k < 3:
            a = s.shapes.add_shape(MSO_SHAPE.RIGHT_ARROW, Inches(bx[k] + bw + 0.04), Inches(y + lane_h / 2 - 0.11),
                                   Inches(0.22), Inches(0.22))
            a.fill.solid(); a.fill.fore_color.rgb = TEAL; a.line.fill.background(); a.shadow.inherit = False
            a.name = f"{name} arrow {k + 1}"
    text(s, bx[0], y + lane_h + 0.08, 9.7, 0.35,
         [[("Risk: ", {"bold": True, "color": RED}), (risk, {"color": INK})]], size=13, name=f"{name} risk")

s.notes_slide.notes_text_frame.text = (
    "All three methods target the same beta and all three report a 95% Wald interval. "
    "Naive is the textbook recipe: select by backward elimination, then report the interval as if the model "
    "had been fixed in advance. Split assigns each person to half A or B at random, selects on A and fits on B, "
    "so the interval is computed on data the selection never saw. Full skips selection and always fits the "
    "homogeneous-association model. Before any interval is reported, the fitted table goes through the "
    "facial-set check on the next slide.")

# ---------------------------------------------------------------- slide 3
s = prs.slides.add_slide(BLANK)
title(s, "Zeros can make β not estimable; glm won't warn you",
      "Three tables, K = 3 sites, all fitted with the full model (XY, XZ, YZ). Red cells lie outside the facial set.")

examples = [
    ("18 people", [1, 3, 2, 0, 0, 1, 2, 4, 2, 2, 1, 0], "111001111110",
     ("NOT ESTIMABLE", RED),
     [[("glm reports an estimate of ", {}), ("−24.8 with SE 53,906", {"bold": True}), (" after 22 iterations, and no error", {})],
      [("Three cells leave the facial set, so β is infinite. The interval is (−∞, ∞) and counts as a ", {}),
       ("failure", {"bold": True})]]),
    ("33 people, site A has no smokers", [3, 0, 2, 0, 4, 3, 5, 6, 2, 4, 1, 3], "101011111111",
     ("BOUNDARY, ESTIMABLE", AMBER),
     [[("No MLE: two cells leave the facial set", {})],
      [("β is still identified, so the model is refitted on the facial set: ", {}),
       ("estimate 0.45, SE 0.81", {"bold": True})],
      [("95% CI (−1.13, 2.03)", {"bold": True})]]),
    ("120 people", [10, 4, 5, 10, 11, 17, 8, 32, 8, 4, 10, 1], "111111111111",
     ("MLE EXISTS", GREEN),
     [[("No zeros, so every cell is in the facial set", {})],
      [("Ordinary fit: ", {}), ("estimate 0.75, SE 0.41", {"bold": True})],
      [("95% CI (−0.06, 1.54)", {"bold": True})]]),
]
col_x, col_w = [0.6, 4.75, 8.9], 3.85
heads = ["Site", "No / No", "Yes / No", "No / Yes", "Yes / Yes"]
for (lab, counts, keep, (status, scol), lines), x in zip(examples, col_x):
    text(s, x, 1.85, col_w, 0.35, lab, size=16, bold=True, name=f"{lab} label")
    text(s, x, 2.2, col_w, 0.3, "Columns: smoker / disease", size=11, color=MUTED, name=f"{lab} key")
    tbl_shape = s.shapes.add_table(4, 5, Inches(x), Inches(2.55), Inches(col_w), Inches(1.6))
    tbl_shape.name = f"{lab} table"
    tbl = tbl_shape.table
    tbl.first_row = True
    widths = [0.65] + [(col_w - 0.65) / 4] * 4
    for j, w in enumerate(widths):
        tbl.columns[j].width = Inches(w)
    for i in range(4):
        tbl.rows[i].height = Inches(0.4)
        for j in range(5):
            c = tbl.cell(i, j)
            if i == 0:
                t, fill, fc, b = heads[j], INK, WHITE, True
            elif j == 0:
                t, fill, fc, b = "ABC"[i - 1], CARD, INK, True
            else:
                idx = (i - 1) * 4 + (j - 1)
                out = keep[idx] == "0"
                t, fill, fc, b = str(counts[idx]), RED_LT if out else WHITE, RED if out else INK, out
            c.fill.solid(); c.fill.fore_color.rgb = fill
            c.margin_left = c.margin_right = Inches(0.04)
            c.vertical_anchor = MSO_ANCHOR.MIDDLE
            p = c.text_frame.paragraphs[0]
            p.alignment = PP_ALIGN.CENTER
            r = p.add_run(); r.text = t
            r.font.name = BODY; r.font.size = Pt(12 if i == 0 else 15); r.font.bold = b; r.font.color.rgb = fc
    pill = box(s, x, 4.4, 2.6, 0.42, scol, name=f"{lab} status")
    label_in(pill, [[(status, {"bold": True, "size": 13, "color": WHITE})]])
    text(s, x, 5.0, col_w, 1.5, lines, size=14, name=f"{lab} result")

text(s, 0.6, 6.75, 12.1, 0.4,
     "Facial set from eMLEloglin::facial_set (Fienberg and Rinaldo 2012); β is estimable if its contrast lies in the row space "
     "of the facial-set design. Tables from main.Rmd.", size=11, color=MUTED, name="Source")

s.notes_slide.notes_text_frame.text = (
    "Left: in this 18-person table, three zero cells leave the facial set and beta goes to minus infinity. "
    "glm does not stop; it reports an estimate of -24.8 with a standard error of 53,906. Without the facial-set "
    "check, a simulation would count that as a valid, very wide interval. We report it as not estimable, a failure. "
    "Middle: site A has no smokers, so two cells leave the facial set, but beta is still identified by the other "
    "sites; we refit on the facial set. Right: the 120-person worked example has no zeros, so the MLE exists.")

prs.save(OUT)
print("saved", OUT)
