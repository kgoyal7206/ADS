"""Zoomed-in look at demo 6 (real raw messages) to see the filters working.

Usage (after running build/demo6_real_raw.exe):
    python demos/plot_zoom.py                    # the turn, around 215-265 s
    python demos/plot_zoom.py --start 400 --end 440
Writes build/demos/demo6_zoom.png

Three views of the same stretch of flight, in a frame lined up with the
aircraft's direction of travel at the start of the window:
  A. Map at true scale for a few seconds: each new position, where each method
     predicted it would be, and the filter's estimate afterwards.
  B. Along the track: how far each position is ahead of / behind a smooth path.
     Raw positions jump around (their timestamps are only whole seconds); the
     filters smooth that out.
  C. Sideways: the turn itself. Raw positions are precise sideways; the IMM
     follows them, the straight-only Kalman lags behind the turn.
"""
import argparse
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt

DIR = Path("build/demos")
TRUTH, RAW, KALMAN, IMM = "#666666", "#f47230", "#257de0", "#00b894"
TEXT, MUTED = "#191919", "#e6e6e6"


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, fontsize=11, color=TEXT, loc="left")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.grid(True, color=MUTED, linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8, colors="#666666")


def polyfit2(x, y):
    """Least-squares fit y = a + b x + c x^2 (no numpy needed)."""
    n = len(x)
    sx = [sum(v ** k for v in x) for k in range(5)]
    sy = [sum(yy * v ** k for v, yy in zip(x, y)) for k in range(3)]
    A = [[sx[i + j] for j in range(3)] for i in range(3)]
    # solve A c = sy by Gaussian elimination
    M = [row[:] + [sy[i]] for i, row in enumerate(A)]
    for i in range(3):
        p = max(range(i, 3), key=lambda r: abs(M[r][i]))
        M[i], M[p] = M[p], M[i]
        for r in range(3):
            if r != i:
                f = M[r][i] / M[i][i]
                M[r] = [a - f * b for a, b in zip(M[r], M[i])]
    c = [M[i][3] / M[i][i] for i in range(3)]
    return lambda v: c[0] + c[1] * v + c[2] * v * v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--start", type=float, default=215)
    ap.add_argument("--end", type=float, default=265)
    ap.add_argument("--map-seconds", type=float, default=8, help="length of the map close-up")
    args = ap.parse_args()

    with open(DIR / "demo6.csv", newline="") as f:
        rows = [r for r in csv.DictReader(f) if args.start <= float(r["t"]) <= args.end]
    if len(rows) < 5:
        print("Not enough positions in that window; run build/demo6_real_raw.exe first or widen it")
        return
    g = lambda k: [float(r[k]) for r in rows]
    t = g("t")

    # Frame lined up with the direction of travel at the window start
    e0, n0 = float(rows[0]["raw_e"]), float(rows[0]["raw_n"])
    ue, un = float(rows[0]["dir_e"]), float(rows[0]["dir_n"])
    def along(e, n): return [(x - e0) * ue + (y - n0) * un for x, y in zip(e, n)]
    def side(e, n): return [(x - e0) * un - (y - n0) * ue for x, y in zip(e, n)]   # + = right

    raw_a, raw_s = along(g("raw_e"), g("raw_n")), side(g("raw_e"), g("raw_n"))
    kf_a, kf_s = along(g("kf_est_e"), g("kf_est_n")), side(g("kf_est_e"), g("kf_est_n"))
    imm_a, imm_s = along(g("imm_est_e"), g("imm_est_n")), side(g("imm_est_e"), g("imm_est_n"))
    smooth = polyfit2(t, raw_a)   # smooth path through the raw along-track positions

    fig = plt.figure(figsize=(15, 9))
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.4], hspace=0.35, wspace=0.2)
    ax_map = fig.add_subplot(grid[:, 0])
    ax_al = fig.add_subplot(grid[0, 1])
    ax_si = fig.add_subplot(grid[1, 1], sharex=ax_al)
    fig.suptitle(f"Demo 6 zoomed in: real raw messages, {args.start:.0f}-{args.end:.0f} s "
                 "(aircraft 406B90, gentle right turn)", fontsize=13, color=TEXT, x=0.01, ha="left")

    # ---- A. Map close-up at true scale ---------------------------------------
    mid = (args.start + args.end) / 2
    m0, m1 = mid - args.map_seconds / 2, mid + args.map_seconds / 2
    idx = [i for i, ti in enumerate(t) if m0 <= ti <= m1]
    # rotate so the aircraft flies "up" the page: x = sideways, y = along
    A = lambda a: [a[i] for i in idx]
    pa, ps = along(g("imm_e"), g("imm_n")), side(g("imm_e"), g("imm_n"))
    ka, ks = along(g("kf_e"), g("kf_n")), side(g("kf_e"), g("kf_n"))
    for i in idx:   # error lines: prediction -> what arrived
        ax_map.plot([ps[i], raw_s[i]], [pa[i], raw_a[i]], "-", color=IMM, lw=0.8, alpha=0.6)
    ax_map.plot(A(raw_s), A(raw_a), "o", color=RAW, ms=8, mec="white", zorder=3, label="position received")
    ax_map.plot(A(ks), A(ka), "s", color=KALMAN, ms=6, mfc="none", mew=1.4, label="Kalman prediction (before)")
    ax_map.plot(A(ps), A(pa), "D", color=IMM, ms=6, mfc="none", mew=1.4, label="IMM prediction (before)")
    ax_map.plot(A(imm_s), A(imm_a), "-", color=IMM, lw=2.5, label="IMM estimate (after)")
    ax_map.plot(A(kf_s), A(kf_a), "-", color=KALMAN, lw=1.8, label="Kalman estimate (after)")
    for i in idx[::2]:
        ax_map.annotate(f"{t[i]:.1f}s", (raw_s[i], raw_a[i]), xytext=(8, 0), textcoords="offset points",
                        fontsize=7, color="#666666", va="center")
    ax_map.set_aspect("equal", adjustable="datalim")
    style(ax_map, f"A. Close-up, true scale ({m0:.0f}-{m1:.0f} s)\naircraft flying up the page",
          "sideways (m, + = right)", "along the track (m)")
    ax_map.legend(fontsize=8, frameon=False, loc="upper left")

    # ---- B. Along the track: jumps vs smooth ----------------------------------
    dev = lambda a: [x - smooth(ti) for x, ti in zip(a, t)]
    ax_al.axhline(0, color="#bbbbbb", lw=0.8)
    ax_al.plot(t, dev(raw_a), "o", color=RAW, ms=5, mec="white", label="raw positions")
    ax_al.plot(t, dev(kf_a), "-", color=KALMAN, lw=1.8, label="Kalman estimate")
    ax_al.plot(t, dev(imm_a), "-", color=IMM, lw=2.5, label="IMM estimate")
    ax_al.axvspan(m0, m1, color="#f2f2f2", zorder=0)
    style(ax_al, "B. Along the track: ahead (+) / behind (-) a smooth path through the data",
          "", "metres")
    ax_al.text(0.995, 0.03, "raw jumps come from the 1 s timestamps; the filters smooth them out",
               transform=ax_al.transAxes, fontsize=8, color="#666666", ha="right")
    ax_al.legend(fontsize=8.5, frameon=False, loc="upper left", ncol=3)
    plt.setp(ax_al.get_xticklabels(), visible=False)

    # ---- C. Sideways: the turn ----------------------------------------------
    ax_si.axhline(0, color="#bbbbbb", lw=0.8)
    ax_si.plot(t, raw_s, "o", color=RAW, ms=5, mec="white", label="raw positions")
    ax_si.plot(t, kf_s, "-", color=KALMAN, lw=1.8, label="Kalman estimate (straight only)")
    ax_si.plot(t, imm_s, "-", color=IMM, lw=2.5, label="IMM estimate")
    ax_si.axvspan(m0, m1, color="#f2f2f2", zorder=0)
    style(ax_si, "C. Sideways: drift away from the starting direction (the turn)", "time (s)",
          "metres right of start direction")
    ax_si.legend(fontsize=8.5, frameon=False, loc="upper left")
    ax_si.text(0.995, 0.03, "shaded = close-up shown in A", transform=ax_si.transAxes,
               fontsize=8, color="#666666", ha="right")

    out = DIR / "demo6_zoom.png"
    fig.savefig(out, dpi=110, facecolor="white", bbox_inches="tight")
    print("wrote", out)


if __name__ == "__main__":
    main()
