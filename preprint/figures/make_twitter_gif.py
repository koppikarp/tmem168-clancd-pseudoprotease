#!/usr/bin/env python3
"""
Generate a clean, minimal, Swiss-editorial animated GIF explaining the TMEM168
12-TM cytosolic Clan CD fold, C-terminal clasp lock, and Brugada R539Q disruption.

Beats (~12.6 s loop):
  Beat 1 (0.0 - 2.4 s): 12-TM blue bundle spans membrane; Clan CD sits in Cytosol (not Lumen)
  Beat 2 (2.4 - 4.8 s): Orange re-entrant loop swings red C-clasp onto Clan CD, locked by R539 (87%)
  Beat 3 (4.8 - 7.6 s): Splits into WT (locked, CRYAB blocked, Nav1.5 intact) vs R539Q (unlatched 28%, core +1.07 A, CRYAB trapped -> Nav1.5 lost)
  Beat 4 (7.6 - 12.1 s): Calm 4.5 s linger, then smooth fade to white before looping
"""
import math
from pathlib import Path
from PIL import Image, ImageDraw, ImageFont

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = REPO / "twitter"
OUT_DIR.mkdir(parents=True, exist_ok=True)
OUT_GIF = OUT_DIR / "tmem168_twitter_announcement.gif"
KEYFRAME_DIR = Path(
    "/Users/pratik/.gemini/antigravity/brain/fee2bc38-9a7e-4ae4-abbc-0a5dba02dce5/scratch/tmem168_gif_keyframes"
)

# 2x supersampled -> crisp 1200x675 (16:9 Twitter native)
W, H = 1200, 675
S = 2
SW, SH = W * S, H * S
FONT_PATH = "/System/Library/Fonts/Helvetica.ttc"

# Pure white + Okabe-Ito + Deep Red palette (zero gray background boxes)
BG = (255, 255, 255)
INK = (17, 24, 39)           # #111827 near-black primary text
SUB_INK = (51, 65, 85)       # #334155 dark slate secondary text
BLUE_FILL = (219, 234, 254)  # #DBEAFE clean sky-cobalt tint
BLUE_LINE = (0, 114, 178)    # #0072B2 Okabe-Ito Blue
ORANGE = (230, 159, 0)       # #E69F00 Okabe-Ito Orange (polybasic re-entrant anchor)
RED = (165, 15, 21)          # #A50F15 Deep Red primary accent (C-clasp / R539Q)
GREEN = (0, 158, 115)        # #009E73 Okabe-Ito Bluish Green (CRYAB / healthy status)
MEM_FILL = (241, 245, 249)   # subtle lipid bilayer band
MEM_RULE = (148, 163, 184)   # bilayer dashed line
WHITE = (255, 255, 255)


def font(size: int, style: str = "regular"):
    idx = {"regular": 0, "bold": 1, "italic": 2, "bold_italic": 3}[style]
    return ImageFont.truetype(FONT_PATH, int(round(size * S)), index=idx)


def ease_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    return 1.0 - (1.0 - t) ** 3


def ease_in_out_cubic(t: float) -> float:
    t = max(0.0, min(1.0, t))
    return 4 * t * t * t if t < 0.5 else 1 - ((-2 * t + 2) ** 3) / 2


def lerp(a: float, b: float, t: float) -> float:
    return a + (b - a) * t


def blend(rgb, alpha: float, bg=BG):
    a = max(0.0, min(1.0, alpha))
    return tuple(int(round(bg[i] * (1.0 - a) + rgb[i] * a)) for i in range(3))


def draw_rrect(draw, x0, y0, x1, y1, r, fill, outline=None, width=0):
    if x1 - x0 < 2 or y1 - y0 < 2:
        return
    rr = min(r, (x1 - x0) / 2.0, (y1 - y0) / 2.0)
    draw.rounded_rectangle(
        [x0 * S, y0 * S, x1 * S, y1 * S],
        radius=rr * S,
        fill=fill,
        outline=outline,
        width=int(round(width * S)) if width else 0,
    )


def draw_circle(draw, cx, cy, r, fill, outline=None, width=0):
    draw.ellipse(
        [(cx - r) * S, (cy - r) * S, (cx + r) * S, (cy + r) * S],
        fill=fill,
        outline=outline,
        width=int(round(width * S)) if width else 0,
    )


def draw_text_centered(draw, cx, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    draw.text((cx * S - tw / 2 - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_text_left(draw, x, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    th = bbox[3] - bbox[1]
    draw.text((x * S - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_text_right(draw, x, cy, text, fnt, fill):
    bbox = draw.textbbox((0, 0), text, font=fnt)
    tw, th = bbox[2] - bbox[0], bbox[3] - bbox[1]
    draw.text((x * S - tw - bbox[0], cy * S - th / 2 - bbox[1]), text, font=fnt, fill=fill)


def draw_dashed_hline(draw, x0, x1, y, color, width=2.0, dash=12.0, gap=8.0):
    x = x0
    while x < x1:
        nx = min(x1, x + dash)
        draw.line([x * S, y * S, nx * S, y * S], fill=color, width=int(round(width * S)))
        x += dash + gap


def draw_bezier(draw, p0, p1, p2, color, width=4.0, steps=28):
    pts = []
    for i in range(steps + 1):
        u = i / steps
        x = (1 - u) ** 2 * p0[0] + 2 * (1 - u) * u * p1[0] + u ** 2 * p2[0]
        y = (1 - u) ** 2 * p0[1] + 2 * (1 - u) * u * p1[1] + u ** 2 * p2[1]
        pts.append((x * S, y * S))
    draw.line(pts, fill=color, width=int(round(width * S)), joint="curve")


def main():
    KEYFRAME_DIR.mkdir(parents=True, exist_ok=True)

    F_COL_HEAD = font(26, "bold")
    F_SUB = font(15, "bold")
    F_MOD = font(18, "bold")
    F_SMALL = font(14, "bold")
    F_TINY = font(13, "regular")
    F_STAT = font(22, "bold")
    F_STAT_SUB = font(15, "bold")

    def draw_tmem168_unit(
        draw,
        cx: float,
        mem_y: float,
        scale: float,
        alpha: float,
        clasp_open: float,      # 0.0 = tightly locked to R539, 1.0 = unlatched outward
        core_drift: float,      # 0.0 = compact, 1.0 = loosened/drifted (+1.07 A)
        cryab_cx: float,
        cryab_cy: float,
        cryab_alpha: float,
        staple_label: str,      # "R539" or "Q539"
        staple_col: tuple,
        mem_x0: float,
        mem_x1: float,
        show_compartment: bool = True,
        clasp_alpha: float = 1.0,
    ):
        if alpha <= 0.01:
            return

        # Lipid bilayer band centered at mem_y
        mh = 58.0 * scale
        draw.rectangle(
            [mem_x0 * S, (mem_y - mh) * S, mem_x1 * S, (mem_y + mh) * S],
            fill=blend(MEM_FILL, alpha),
        )
        draw_dashed_hline(draw, mem_x0, mem_x1, mem_y - mh, blend(MEM_RULE, alpha), width=1.8 * scale)
        draw_dashed_hline(draw, mem_x0, mem_x1, mem_y + mh, blend(MEM_RULE, alpha), width=1.8 * scale)

        if show_compartment:
            draw_text_left(draw, mem_x0 + 8, mem_y - mh - 18, "Cytosol", font(13, "bold"), blend(SUB_INK, alpha))
            draw_text_left(draw, mem_x0 + 8, mem_y + mh + 18, "Lumen", font(13, "regular"), blend(SUB_INK, alpha))

        # 12-TM bundle (5 clean vertical helices spanning the bilayer)
        tm_w = 18.0 * scale
        tm_h = 136.0 * scale
        tm_xs = [cx - 48 * scale, cx - 24 * scale, cx, cx + 24 * scale, cx + 48 * scale]
        for tx in tm_xs:
            draw_rrect(
                draw,
                tx - tm_w / 2, mem_y - tm_h / 2,
                tx + tm_w / 2, mem_y + tm_h / 2,
                7 * scale,
                fill=blend(BLUE_FILL, alpha),
                outline=blend(BLUE_LINE, alpha),
                width=2.0 * scale,
            )
        draw_rrect(draw, cx - 32 * scale, mem_y - 13 * scale, cx + 32 * scale, mem_y + 13 * scale,
                   6 * scale, fill=blend(WHITE, alpha * 0.92), outline=blend(BLUE_LINE, alpha), width=1.2 * scale)
        draw_text_centered(draw, cx, mem_y, "12-TM", font(13 * scale, "bold"), blend(BLUE_LINE, alpha))

        # Cytosolic Clan CD domain perched above 12-TM
        cd_w = (156.0 + 18.0 * core_drift) * scale
        cd_h = (98.0 + 10.0 * core_drift) * scale
        cd_cy = mem_y - mh - 96.0 * scale
        cd_cx = cx - 4.0 * scale + 5.0 * core_drift * scale
        cd_x0, cd_x1 = cd_cx - cd_w / 2, cd_cx + cd_w / 2
        cd_y0, cd_y1 = cd_cy - cd_h / 2, cd_cy + cd_h / 2

        # Short linker from TM12 top to Clan CD
        draw.line(
            [(tm_xs[-1]) * S, (mem_y - tm_h / 2) * S, (cd_cx + 15 * scale) * S, cd_y1 * S],
            fill=blend(BLUE_LINE, alpha),
            width=int(round(3.5 * scale * S)),
        )

        # Clan CD box (dashed/jittered outline when core drifts)
        draw_rrect(
            draw, cd_x0, cd_y0, cd_x1, cd_y1, 18 * scale,
            fill=blend(BLUE_FILL, alpha * (0.65 if core_drift > 0.3 else 1.0)),
            outline=blend(RED if core_drift > 0.5 else BLUE_LINE, alpha),
            width=(2.8 if core_drift > 0.5 else 2.4) * scale,
        )
        draw_text_centered(draw, cd_cx - 12 * scale, cd_cy - 6 * scale, "Clan CD", font(19 * scale, "bold"), blend(BLUE_LINE, alpha))
        draw_text_centered(draw, cd_cx - 12 * scale, cd_cy + 18 * scale, "pseudoprotease", font(12 * scale, "bold"), blend(SUB_INK, alpha))

        # Orange re-entrant anchor + deep-red C-terminal clasp
        if clasp_alpha > 0.01:
            ca = alpha * clasp_alpha
            # Re-entrant loop arcs out of Clan CD bottom-right along cytosolic bilayer top
            anc_p0 = (cd_x1 - 24 * scale, cd_y1)
            anc_p1 = (cd_x1 + 42 * scale, mem_y - mh + 10 * scale)
            anc_p2 = (cd_x1 + 52 * scale, mem_y - mh - 24 * scale)
            draw_bezier(draw, anc_p0, anc_p1, anc_p2, blend(ORANGE, ca), width=5.5 * scale)

            # C-clasp bar angles between docked (right face of Clan CD) and unlatched (tilted outward)
            dock_top = (cd_x1 - 4 * scale, cd_y0 + 18 * scale)
            open_top = (cd_x1 + 36 * scale, cd_y0 + 26 * scale)
            cl_top = (lerp(dock_top[0], open_top[0], clasp_open), lerp(dock_top[1], open_top[1], clasp_open))
            cl_bot = anc_p2

            # Red clasp tether from anchor to clasp bar bottom + clasp bar itself
            draw.line(
                [cl_bot[0] * S, cl_bot[1] * S, cl_top[0] * S, cl_top[1] * S],
                fill=blend(RED, ca),
                width=int(round(13.0 * scale * S)),
            )
            draw_circle(draw, cl_bot[0], cl_bot[1], 6.5 * scale, fill=blend(RED, ca))
            draw_circle(draw, cl_top[0], cl_top[1], 6.5 * scale, fill=blend(RED, ca))
            mid_cl_x = 0.5 * (cl_bot[0] + cl_top[0]) + (26 if clasp_open > 0.3 else 22) * scale
            mid_cl_y = 0.5 * (cl_bot[1] + cl_top[1]) + 8 * scale
            draw_text_left(draw, mid_cl_x - 8 * scale, mid_cl_y, "C-clasp", font(13 * scale, "bold"), blend(RED, ca))

            # Staple badge on right edge of Clan CD (R539 vs Q539)
            st_x = cd_x1 - 6 * scale
            st_y = cd_y0 + 36 * scale
            draw_circle(draw, st_x, st_y, 8.5 * scale, fill=blend(staple_col, ca), outline=blend(WHITE, ca), width=2.0 * scale)
            draw_text_right(draw, st_x - 13 * scale, st_y, staple_label, font(13 * scale, "bold"), blend(staple_col, ca))

            # H-bond dotted connection if closed
            if clasp_open < 0.35:
                draw.line(
                    [(st_x + 7 * scale) * S, st_y * S, (cl_top[0] - 4 * scale) * S, (st_y - 2 * scale) * S],
                    fill=blend(INK, ca * (1.0 - clasp_open / 0.35)),
                    width=int(round(2.5 * scale * S)),
                )

        # Cytosolic CRYAB chaperone
        if cryab_alpha > 0.01:
            cr = 34.0 * scale
            draw_circle(
                draw, cryab_cx, cryab_cy, cr,
                fill=blend(GREEN, alpha * cryab_alpha),
                outline=blend(WHITE, alpha * cryab_alpha),
                width=2.5 * scale,
            )
            draw_text_centered(draw, cryab_cx, cryab_cy, "CRYAB", font(14 * scale, "bold"), blend(WHITE, alpha * cryab_alpha))

    def render_frame(t: float) -> Image.Image:
        img = Image.new("RGB", (SW, SH), BG)
        draw = ImageDraw.Draw(img)

        if t >= 12.5:
            return img.resize((W, H), Image.Resampling.LANCZOS)
        g_fade = 1.0 if t < 12.0 else max(0.0, 1.0 - (t - 12.0) / 0.5)

        if t < 4.8:
            # BEATS 1 & 2: Single centered TMEM168 sliding into place & snapping C-clasp
            a_intro = ease_out_cubic(t / 0.65) * g_fade
            clasp_appear = ease_out_cubic((t - 2.0) / 0.55)
            clasp_close = ease_in_out_cubic((t - 2.6) / 0.95)  # 0 -> 1 means 1-clasp_close: open -> closed
            clasp_open = 1.0 - clasp_close

            cx = lerp(600.0, 310.0, ease_in_out_cubic((t - 4.2) / 0.6)) if t >= 4.2 else 600.0
            draw_tmem168_unit(
                draw,
                cx=cx,
                mem_y=450.0,
                scale=1.18,
                alpha=a_intro,
                clasp_open=clasp_open,
                core_drift=0.0,
                cryab_cx=0, cryab_cy=0, cryab_alpha=0.0,
                staple_label="R539",
                staple_col=BLUE_LINE,
                mem_x0=cx - 250, mem_x1=cx + 250,
                show_compartment=True,
                clasp_alpha=clasp_appear,
            )
            if t < 2.3:
                draw_text_centered(draw, 600.0, 74.0, "TMEM168: 12-TM cytosolic Clan CD fold", F_COL_HEAD, blend(INK, a_intro))
                draw_text_centered(draw, 600.0, 108.0, "Revised out of ER lumen so Arg539 faces the cytosol", F_SUB, blend(BLUE_LINE, a_intro))
            else:
                a2 = ease_out_cubic((t - 2.3) / 0.4) * (1.0 - max(0.0, (t - 4.3) / 0.5))
                draw_text_centered(draw, 600.0, 74.0, "Arg539 staples the C-clasp onto the Clan CD fold", F_COL_HEAD, blend(INK, a2))
                if clasp_close > 0.7:
                    a_lock = ease_out_cubic((clasp_close - 0.7) / 0.3) * a2
                    draw_text_centered(draw, 600.0, 108.0, "Wild-type latch locked 87% across 3.0 µs MD", F_SUB, blend(BLUE_LINE, a_lock))
        else:
            # BEATS 3 & 4: Clean two-column WT vs Brugada R539Q comparison
            u = ease_in_out_cubic((t - 4.8) / 0.75)
            # Left column (WT): x=300; Right column (Brugada R539Q): x=900
            a_left = 1.0 * g_fade
            a_right = u * g_fade

            # Subtle center divider hairline
            draw.line([600 * S, 48 * S, 600 * S, 635 * S], fill=blend((226, 232, 240), u * g_fade), width=int(2 * S))

            # Left: WT
            draw_text_centered(draw, 300.0, 60.0, "Wild-type (WT)", F_COL_HEAD, blend(INK, a_left))
            draw_text_centered(draw, 300.0, 92.0, "R539 keeps C-clasp locked (87%)", F_SUB, blend(BLUE_LINE, a_left))

            # CRYAB approaches WT around t=5.4..6.2 and deflects cleanly away to x=515
            if t < 5.3:
                cry_wt_x = 520.0
                cry_wt_a = 0.0
            elif t < 6.1:
                p = ease_out_cubic((t - 5.3) / 0.8)
                cry_wt_x = lerp(520.0, 422.0, p)
                cry_wt_a = p
            elif t < 7.0:
                p = ease_in_out_cubic((t - 6.1) / 0.9)
                cry_wt_x = lerp(422.0, 510.0, p)
                cry_wt_a = 1.0
            else:
                cry_wt_x = 510.0
                cry_wt_a = 1.0

            draw_tmem168_unit(
                draw,
                cx=260.0,
                mem_y=420.0,
                scale=0.95,
                alpha=a_left,
                clasp_open=0.0,
                core_drift=0.0,
                cryab_cx=cry_wt_x,
                cryab_cy=248.0,
                cryab_alpha=cry_wt_a * g_fade,
                staple_label="R539",
                staple_col=BLUE_LINE,
                mem_x0=75.0, mem_x1=525.0,
                show_compartment=True,
                clasp_alpha=1.0,
            )

            # Right: Brugada R539Q
            draw_text_centered(draw, 900.0, 60.0, "Brugada p.Arg539Gln", F_COL_HEAD, blend(RED, a_right))
            draw_text_centered(draw, 900.0, 92.0, "Latch drops to 28% + core drifts +1.07 Å", F_SUB, blend(RED, a_right))

            unlatch = ease_in_out_cubic((t - 5.2) / 1.1)
            if t < 5.5:
                cry_mut_x = 1110.0
                cry_mut_a = 0.0
            elif t < 6.9:
                p = ease_out_cubic((t - 5.5) / 1.4)
                cry_mut_x = lerp(1110.0, 976.0, p)
                cry_mut_a = min(1.0, p * 1.4)
            else:
                cry_mut_x = 976.0
                cry_mut_a = 1.0

            draw_tmem168_unit(
                draw,
                cx=865.0,
                mem_y=420.0,
                scale=0.95,
                alpha=a_right,
                clasp_open=unlatch,
                core_drift=unlatch,
                cryab_cx=cry_mut_x,
                cryab_cy=248.0,
                cryab_alpha=cry_mut_a * g_fade,
                staple_label="Q539",
                staple_col=RED,
                mem_x0=675.0, mem_x1=1125.0,
                show_compartment=True,
                clasp_alpha=1.0,
            )

            # Bottom outcome callouts
            a_out = ease_out_cubic((t - 6.8) / 0.6) * g_fade
            if a_out > 0.01:
                draw_text_centered(draw, 300.0, 580.0, "Core tight (2.33 Å) · CRYAB deflected", F_STAT, blend(GREEN, a_out))
                draw_text_centered(draw, 300.0, 612.0, "Nav1.5 channel stays at cell surface", F_STAT_SUB, blend(SUB_INK, a_out))

                draw_text_centered(draw, 900.0, 580.0, "Traps cytosolic CRYAB at nucleus", F_STAT, blend(RED, a_out))
                draw_text_centered(draw, 900.0, 612.0, "Nedd4-2 degrades cardiac Nav1.5", F_STAT_SUB, blend(SUB_INK, a_out))

        return img.resize((W, H), Image.Resampling.LANCZOS)

    # Render ~18 fps for 12.6 s -> crisp, smooth loop
    dt = 1.0 / 18.0
    times = [i * dt for i in range(int(12.6 / dt) + 1)]
    frames = [render_frame(t) for t in times]
    durations = [int(round(dt * 1000))] * len(frames)

    frames[0].save(
        OUT_GIF,
        save_all=True,
        append_images=frames[1:],
        duration=durations,
        loop=0,
        optimize=True,
    )
    print(f"Wrote {OUT_GIF} ({OUT_GIF.stat().st_size / 1024:.1f} KB, {len(frames)} frames)")

    for kt in (1.5, 3.8, 6.2, 9.5):
        kf = render_frame(kt)
        kp = KEYFRAME_DIR / f"keyframe_{kt:.1f}s.png"
        kf.save(kp)
        print(f"Saved keyframe {kp}")


if __name__ == "__main__":
    main()
