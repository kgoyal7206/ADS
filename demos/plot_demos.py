"""Plot the demos: one PNG per demo, each with the same two main panels.

  Left:  the path seen from above (true path, raw positions, filter estimates)
  Right: how far each one is from the true position over time
  Demo 4 also gets a strip showing which motion the IMM believes in.

Usage (from the project folder, after running the demo programs):
    python demos/plot_demos.py
Reads build/demos/demoN_fixes.csv (+ demoN_track.csv), writes build/demos/demoN.png
"""
import csv
import math
from pathlib import Path

import matplotlib.pyplot as plt

DIR = Path("build/demos")
TRUTH, RAW, KALMAN, IMM = "#666666", "#f47230", "#257de0", "#00b894"
TEXT, MUTED = "#191919", "#e6e6e6"

# name: (title, turn start or None, show Kalman, show IMM, whose rejections to mark)
DEMOS = {
    "demo1": ("Demo 1: flying straight, no Kalman filter", None, False, False, None),
    "demo2": ("Demo 2: flying straight, with Kalman filter", None, True, False, "kf"),
    "demo3": ("Demo 3: gentle turn (1.5°/s from t = 5 s), with Kalman filter", 5, True, False, "kf"),
    "demo4": ("Demo 4: same turn, Kalman vs IMM", 5, True, True, "imm"),
}


def read(path):
    if not path.exists():
        return None
    with open(path, newline="") as f:
        rows = list(csv.DictReader(f))
    return {k: [r[k] for r in rows] for k in rows[0]}


def nums(d, key):
    return [float(x) for x in d[key]]


def errors(xs, ys, tx, ty):
    return [math.hypot(x - a, y - b) for x, y, a, b in zip(xs, ys, tx, ty)]


def rms(v):
    return (sum(x * x for x in v) / len(v)) ** 0.5


def median(v):
    v = sorted(v)
    k = len(v) // 2
    return v[k] if len(v) % 2 else 0.5 * (v[k - 1] + v[k])


def stats(v):
    """Legend text: RMS and median of a list of errors"""
    return f"RMS {rms(v):.0f} m, median {median(v):.0f} m"


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, fontsize=11, color=TEXT, loc="left")
    ax.set_xlabel(xlabel, fontsize=9)
    ax.set_ylabel(ylabel, fontsize=9)
    ax.grid(True, color=MUTED, linewidth=0.6)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    ax.tick_params(labelsize=8, colors="#666666")


def shade_turn(ax, start, end, label=True):
    ax.axvspan(start, end, color="#f2f2f2", zorder=0)
    if label:
        ax.text(end - 0.2, 0.97, "aircraft turning", transform=ax.get_xaxis_transform(),
                fontsize=9, color="#666666", va="top", ha="right")


def plot(name, title, turn_start, show_kf, show_imm, mark):
    fixes = read(DIR / f"{name}_fixes.csv")
    if fixes is None:
        print(f"skipped {name}: run its demo program first")
        return
    track = read(DIR / f"{name}_track.csv")

    t = nums(fixes, "t")
    raw_e, raw_n = nums(fixes, "raw_e"), nums(fixes, "raw_n")
    raw_err = errors(raw_e, raw_n, nums(fixes, "true_e"), nums(fixes, "true_n"))
    t_end = max(t) + 1

    fig = plt.figure(figsize=(14, 6.5))
    if show_imm:   # extra strip under the error panel for the model probabilities
        grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.3], height_ratios=[3, 1])
        left = fig.add_subplot(grid[:, 0])
        right = fig.add_subplot(grid[0, 1])
        strip = fig.add_subplot(grid[1, 1], sharex=right)
    else:
        left, right = fig.subplots(1, 2, gridspec_kw={"width_ratios": [1, 1.3]})
    fig.suptitle(f"{title}   (simulated data, 10 m position noise)", fontsize=13, color=TEXT,
                 x=0.01, ha="left")

    # ---- Left: path from above -------------------------------------------
    path_t = track if track else fixes
    left.plot(nums(path_t, "true_e"), nums(path_t, "true_n"), "--", color=TRUTH, lw=1.5, label="true path")
    left.plot(raw_e, raw_n, "o-", color=RAW, lw=1.2, ms=5, mec="white", label="raw decoded positions")
    if show_kf:
        left.plot(nums(track, "kf_e"), nums(track, "kf_n"), "-", color=KALMAN, lw=2,
                  label="Kalman (straight only)")
    if show_imm:
        left.plot(nums(track, "imm_e"), nums(track, "imm_n"), "-", color=IMM, lw=2.5,
                  label="IMM (straight + turns)")
    if mark:
        who = "Kalman" if mark == "kf" else "IMM"
        for kind, marker in (("rejected", "x"), ("reset", "s")):
            idx = [i for i, d in enumerate(fixes[f"{mark}_decision"]) if d == kind]
            if idx:
                left.plot([raw_e[i] for i in idx], [raw_n[i] for i in idx], marker, color=TEXT, ms=8,
                          mew=1.5, mfc="none", label=f"{kind} by {who}")
    style(left, "Path seen from above (east axis stretched to show the differences)", "east (m)", "north (m)")
    if turn_start is None:
        left.set_xlim(-40, 40)
    left.legend(fontsize=8, frameon=False, loc="upper left")

    # ---- Right: error over time --------------------------------------------
    right.plot(t, raw_err, "o-", color=RAW, lw=1.2, ms=5, mec="white", label=f"raw: {stats(raw_err)}")
    if track:
        kt = nums(track, "t")
        te, tn = nums(track, "true_e"), nums(track, "true_n")
        if show_imm and "dr_e" in track:   # demo 4: also dead reckoning (no filter)
            rows = [i for i, v in enumerate(track["dr_e"]) if v not in ("", "nan")]
            e = errors([float(track["dr_e"][i]) for i in rows], [float(track["dr_n"][i]) for i in rows],
                       [te[i] for i in rows], [tn[i] for i in rows])
            right.plot([kt[i] for i in rows], e, "-", color=TRUTH, lw=1, label=f"dead reckoning: {stats(e)}")
        if show_kf:
            e = errors(nums(track, "kf_e"), nums(track, "kf_n"), te, tn)
            right.plot(kt, e, "-", color=KALMAN, lw=2, label=f"Kalman: {stats(e)}")
        if show_imm:
            e = errors(nums(track, "imm_e"), nums(track, "imm_n"), te, tn)
            right.plot(kt, e, "-", color=IMM, lw=2.5, label=f"IMM: {stats(e)}")
    if turn_start is not None:
        shade_turn(right, turn_start, t_end)
    style(right, "Distance from the true position", "" if show_imm else "time (s)", "error (m)")
    right.set_ylim(bottom=0)
    right.legend(fontsize=9, frameon=False, loc="upper left")

    # ---- Strip: what the IMM believes ------------------------------------------
    if show_imm:
        kt = nums(track, "t")
        p_turn_right = nums(track, "p_right")
        strip.plot(kt, p_turn_right, "-", color=IMM, lw=2)
        strip.fill_between(kt, p_turn_right, color=IMM, alpha=0.15)
        if turn_start is not None:
            shade_turn(strip, turn_start, t_end, label=False)
        style(strip, "IMM: probability the aircraft is turning right", "time (s)", "probability")
        strip.set_ylim(0, 1.05)
        plt.setp(right.get_xticklabels(), visible=False)

    fig.tight_layout(rect=(0, 0, 1, 0.94))
    out = DIR / f"{name}.png"
    fig.savefig(out, dpi=110, facecolor="white")
    plt.close(fig)
    print("wrote", out)


RECORDED = {
    "demo5": dict(title="Demo 5: a real recorded flight (adsb.lol): how well does each method predict "
                        "the next position?",
                  turn_label="reported by the aircraft", run="build/demo5_recorded_flight.exe <recording>"),
    "demo6": dict(title="Demo 6: real raw ADS-B messages (aircraft 406B90, pyModeS sample, 2016) "
                        "through our decoder and filters",
                  turn_label="from the velocity messages (change of track)", run="build/demo6_real_raw.exe"),
    "demo6a": dict(title="Demo 6a: same real messages as demo 6, with whole-second times (not spread "
                         "within each second)",
                   turn_label="from the velocity messages (change of track)",
                   run="build/demo6a_whole_seconds.exe"),
}
NO_FIX = "#9b59b6"   # IMM without the long-gap rules (demo 4a)


def plot_recorded(name, title, turn_label, run):
    """Demos 5 and 6: real flights. There is no true path, so we judge
    PREDICTIONS: where each method expected the aircraft just before each new
    position arrived, compared with the position that then arrived."""
    d = read(DIR / f"{name}.csv")
    if d is None:
        print(f"skipped {name}: run {run} first")
        return

    LONG_GAP = 15.0   # seconds without a position that we call a "long gap"
    t = nums(d, "t")
    raw_e, raw_n = nums(d, "raw_e"), nums(d, "raw_n")
    gaps = [None] + [b - a for a, b in zip(t, t[1:])]
    methods = (("dr", TRUTH, "o", "dead reckoning (no filter)"),
               ("kf", KALMAN, "s", "Kalman, straight only"),
               ("imm", IMM, "D", "IMM, straight + turns"))
    err = {k: errors(nums(d, f"{k}_e"), nums(d, f"{k}_n"), raw_e, raw_n) for k, *_ in methods}

    fig = plt.figure(figsize=(15, 9.5))
    grid = fig.add_gridspec(2, 2, width_ratios=[1, 1.35], height_ratios=[1.5, 1], hspace=0.38, wspace=0.18)
    ax_path = fig.add_subplot(grid[0, 0])
    ax_err = fig.add_subplot(grid[0, 1])
    ax_turn = fig.add_subplot(grid[1, 0])
    ax_gap = fig.add_subplot(grid[1, 1])
    fig.suptitle(title, fontsize=13, color=TEXT, x=0.01, ha="left")

    # ---- 1. Path: solid where data is regular, dashed across long gaps ----------
    km = lambda v: v / 1000
    for i in range(1, len(t)):
        long = gaps[i] > LONG_GAP
        ax_path.plot([km(raw_e[i - 1]), km(raw_e[i])], [km(raw_n[i - 1]), km(raw_n[i])],
                     "--" if long else "-", color=RAW if not long else "#bbbbbb", lw=1.5, zorder=1)
    ax_path.plot([km(x) for x in raw_e], [km(y) for y in raw_n], "o", color=RAW,
                 ms=2.5 if len(t) > 200 else 4, mec="none" if len(t) > 200 else "white",
                 zorder=2, label="reported positions")
    any_gap = any(g and g > LONG_GAP for g in gaps)
    if any_gap:
        ax_path.plot([], [], "--", color="#bbbbbb", lw=1.5, label=f"no data for over {LONG_GAP:.0f} s")
    ax_path.plot(km(raw_e[0]), km(raw_n[0]), "o", color=TEXT, ms=8, zorder=3, label="start")
    if name == "demo5":
        ax_path.annotate("right turn", xy=(12.5, 23), xytext=(17, 18), fontsize=9, color="#666666",
                         arrowprops=dict(arrowstyle="->", color="#999999"))
    ax_path.set_aspect("equal", adjustable="datalim")
    style(ax_path, "1. The flight, seen from above", "east (km)", "north (km)")
    ax_path.legend(fontsize=8, frameon=False, loc="lower right")

    # ---- 2. Prediction error of every position ------------------------------------
    for i in range(1, len(t)):
        if gaps[i] > LONG_GAP:
            ax_err.axvspan(t[i - 1], t[i], color="#f2f2f2", zorder=0)
    if any_gap:
        ax_err.text(0.995, 0.97, "shaded = no data for over 15 s", transform=ax_err.transAxes,
                    fontsize=8, color="#666666", ha="right", va="top")
    dense = len(t) > 200
    for k, color, marker, label in methods:
        if dense:   # too many dots to read: show the RMS over a sliding 30 s window instead
            roll = []
            for i, ti in enumerate(t):
                win = [err[k][j] for j in range(i, -1, -1) if ti - t[j] <= 30]
                roll.append(rms(win))
            ax_err.plot(t, roll, "-", color=color, lw=2, label=f"{label}: {stats(err[k])}")
        else:
            ax_err.plot(t, err[k], marker, color=color, ms=5, mec="white",
                        mew=0.6, alpha=0.9, linestyle="none", label=f"{label}: {stats(err[k])}")
    ax_err.set_ylim(bottom=0)
    style(ax_err, "2. Prediction error, RMS over the last 30 s" if dense else
          "2. Error of each prediction (one dot per position received)", "time (s)", "error (m)")
    ax_err.legend(fontsize=8.5, frameon=False, loc="upper left")

    # ---- 3. Turn rate: aircraft's report vs IMM's belief ---------------------
    rep = [float(x) if x not in ("", "nan") else math.nan for x in d["reported_turn_dps"]]
    valid = [r if abs(r) <= 6 else math.nan for r in rep]   # |rate| > 6 deg/s is a bad value from the feed
    hidden = sum(1 for r in rep if not math.isnan(r) and abs(r) > 6)
    ax_turn.axhline(0, color="#bbbbbb", lw=0.8)
    ax_turn.plot(t, valid, "o", color=TRUTH, ms=3 if len(t) > 200 else 4, label=turn_label, zorder=2)
    ax_turn.step(t, nums(d, "imm_turn_dps"), where="post", color=IMM, lw=1.2 if len(t) > 200 else 2,
                 label="IMM's estimate", zorder=1)
    ax_turn.set_ylim(-3.5, 3.5)
    style(ax_turn, "3. Turn rate (+ = turning right)", "time (s)", "deg/s")
    if name == "demo5":
        note = f" ({hidden} invalid reports of -8°/s hidden)" if hidden else ""
        ax_turn.text(0.0, -0.32, "Reported values are often missing from the feed" + note,
                     transform=ax_turn.transAxes, fontsize=8, color="#666666")
    ax_turn.legend(fontsize=8.5, frameon=False, loc="upper left")

    # ---- 4. Summary ---------------------------------------------------------------
    if "dir_e" in d:
        summary_along_sideways(ax_gap, d, methods)
    else:
        summary_by_gap(ax_gap, t, gaps, err, methods, LONG_GAP)

    fig.text(0.01, 0.01, "Each method predicts where the aircraft will be just BEFORE a new position arrives; "
             "the error is the distance to the position that then arrives. Real data has no 'true path', "
             "so this is how we judge a tracker.", fontsize=8.5, color="#666666")
    out = DIR / f"{name}.png"
    fig.savefig(out, dpi=110, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


def dot_rows(ax, rows, methods):
    """One row per category, one marker per method, value labels: a dot plot (linear axis).
    values[k] is (RMS, median); the marker is at the RMS."""
    top = max(v[0] for _, values, _ in rows for v in values.values())
    pad = 0.02 * top
    for row, (_, values, note) in enumerate(rows):
        ax.axhline(row, color=MUTED, lw=1, zorder=0)
        for off, (k, color, marker, _) in zip((-0.2, 0, 0.2), methods):
            r, m = values[k]
            ax.plot(r, row + off, marker, color=color, ms=9, mec="white", mew=1)
            ax.text(r + pad, row + off, f"{r:.0f} m (median {m:.0f})", va="center", fontsize=8, color=TEXT)
        if note:
            ax.text(pad, row + 0.4, note, fontsize=8, color="#666666", va="center")
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([r[0] for r in rows], fontsize=9)
    ax.set_ylim(len(rows) - 0.5, -0.6)
    ax.set_xlim(0, top * 1.45)   # room for the value labels
    ax.grid(axis="y", visible=False)


def summary_along_sideways(ax, d, methods):
    raw_e, raw_n = nums(d, "raw_e"), nums(d, "raw_n")
    ue, un = nums(d, "dir_e"), nums(d, "dir_n")
    rows = []
    for label, along in (("along the track\n(limited by 1 s timestamps)", True),
                         ("sideways\n(shows turn following)", False)):
        vals = {}
        for k, *_ in methods:
            ex = [a - b for a, b in zip(nums(d, f"{k}_e"), raw_e)]
            ey = [a - b for a, b in zip(nums(d, f"{k}_n"), raw_n)]
            comp = [x * u + y * v if along else x * v - y * u for x, y, u, v in zip(ex, ey, ue, un)]
            vals[k] = (rms(comp), median([abs(c) for c in comp]))
        rows.append((label, vals, None))
    dot_rows(ax, rows, methods)
    style(ax, "4. Error split by direction (marker = RMS)", "error (m)", "")


def summary_by_gap(ax, t, gaps, err, methods, LONG_GAP):
    buckets = (("gap under 3 s", lambda g: g < 3), ("gap 3 to 15 s", lambda g: 3 <= g <= LONG_GAP),
               (f"gap over {LONG_GAP:.0f} s", lambda g: g > LONG_GAP))
    rows = []
    for label, test in buckets:
        idx = [i for i in range(1, len(t)) if test(gaps[i])]
        if idx:
            rows.append((label, {k: (rms([err[k][i] for i in idx]), median([err[k][i] for i in idx]))
                                 for k, *_ in methods}, f"{len(idx)} positions"))
    dot_rows(ax, rows, methods)
    style(ax, "4. Error grouped by time since the previous position (marker = RMS)", "error (m)", "")


def plot_gap_demo(name="demo4a", gap=(15, 45), turn=(5, 17)):
    """Demo 4a: a turn, then 30 s without messages. Raw, dead reckoning, Kalman,
    and the IMM with and without the long-gap rules, against the true path."""
    fixes, track = read(DIR / f"{name}_fixes.csv"), read(DIR / f"{name}_track.csv")
    nofix = read(DIR / f"{name}_nogap_track.csv")
    if fixes is None or track is None or nofix is None:
        print(f"skipped {name}: run build/demo4a_turn_gap.exe first")
        return
    fig, (left, right) = plt.subplots(1, 2, figsize=(15, 6.5), gridspec_kw={"width_ratios": [1, 1.4]})
    fig.suptitle("Demo 4a: turn (1.5°/s for 12 s), then 30 s without messages: "
                 "IMM with and without the long-gap fix", fontsize=13, color=TEXT, x=0.01, ha="left")
    km = lambda v: [x / 1000 for x in v]
    te, tn = nums(track, "true_e"), nums(track, "true_n")
    kt = nums(track, "t")
    dr_rows = [i for i, v in enumerate(track["dr_e"]) if v not in ("", "nan")]
    lines = (  # label, color, width, east, north, times, truth east, truth north
        ("dead reckoning", TRUTH, 1, [float(track["dr_e"][i]) for i in dr_rows],
         [float(track["dr_n"][i]) for i in dr_rows], [kt[i] for i in dr_rows],
         [te[i] for i in dr_rows], [tn[i] for i in dr_rows]),
        ("Kalman (straight only)", KALMAN, 2, nums(track, "kf_e"), nums(track, "kf_n"), kt, te, tn),
        ("IMM without gap fix", NO_FIX, 2, nums(nofix, "imm_e"), nums(nofix, "imm_n"), kt, te, tn),
        ("IMM with gap fix", IMM, 2.5, nums(track, "imm_e"), nums(track, "imm_n"), kt, te, tn),
    )

    # ---- Left: path from above ----------------------------------------------
    left.plot(km(te), km(tn), "--", color=TRUTH, lw=1.5, label="true path")
    left.plot(km(nums(fixes, "raw_e")), km(nums(fixes, "raw_n")), "o", color=RAW, ms=4, mec="white",
              label="raw decoded positions")
    for label, color, lw, e, n, *_ in lines[1:]:
        left.plot(km(e), km(n), "-", color=color, lw=lw, label=label)
    i0 = min(range(len(kt)), key=lambda i: abs(kt[i] - gap[0]))
    left.annotate("messages stop", xy=(te[i0] / 1000, tn[i0] / 1000), xytext=(te[i0] / 1000 + 0.8, tn[i0] / 1000 - 1),
                  fontsize=9, color="#666666", arrowprops=dict(arrowstyle="->", color="#999999"))
    left.set_aspect("equal", adjustable="datalim")
    style(left, "Path seen from above (true scale)", "east (km)", "north (km)")
    left.legend(fontsize=8, frameon=False, loc="upper left")

    # ---- Right: error over time ---------------------------------------------
    right.axvspan(*gap, color="#f2f2f2", zorder=0)
    right.text(sum(gap) / 2, 0.97, "no messages", transform=right.get_xaxis_transform(), fontsize=9,
               color="#666666", ha="center", va="top")
    right.axvspan(*turn, ymax=0.03, color=RAW, alpha=0.4, lw=0)
    right.text(turn[0], 0.04, "turning", transform=right.get_xaxis_transform(), fontsize=8, color="#666666")
    raw_err = errors(nums(fixes, "raw_e"), nums(fixes, "raw_n"), nums(fixes, "true_e"), nums(fixes, "true_n"))
    right.plot(nums(fixes, "t"), raw_err, "o", color=RAW, ms=4, mec="white", label=f"raw: {stats(raw_err)}")
    for label, color, lw, e, n, tt, ae, an in lines:
        err = errors(e, n, ae, an)
        right.plot(tt, err, "-", color=color, lw=lw, label=f"{label}: {stats(err)}")
    right.set_ylim(bottom=0)
    style(right, "Distance from the true position", "time (s)", "error (m)")
    right.legend(fontsize=8.5, frameon=False, loc="upper left")
    fig.text(0.01, 0.01, "The fix assumes a turn has ended after 10 s without data. Here it has (the turn ends "
             "2 s into the gap). If the aircraft were still turning, the IMM without the fix would do better: "
             "see the second table printed by the demo.", fontsize=8.5, color="#666666")
    out = DIR / f"{name}.png"
    fig.savefig(out, dpi=110, facecolor="white", bbox_inches="tight")
    plt.close(fig)
    print("wrote", out)


if __name__ == "__main__":
    for name, settings in DEMOS.items():
        plot(name, *settings)
    plot_gap_demo()
    for name, settings in RECORDED.items():
        plot_recorded(name, **settings)
