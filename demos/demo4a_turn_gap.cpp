// demo4a_turn_gap.cpp
//
// DEMO 4a: demo 4's turn, but the messages stop for 30 s
//
// What we're showing: the IMM's long-gap fix. The aircraft flies north, turns
// right at 1.5 deg/s from t = 5 s to t = 17 s (an 18 deg turn), then flies
// straight. Messages stop from t = 15 s to t = 45 s, so the tracker last sees
// the aircraft mid-turn and has to guess for 30 s.
//
// The same messages go through:
//   raw            - the decoded positions themselves (none during the gap)
//   dead reckoning - last position + last velocity x time (no filter)
//   Kalman         - straight-only filter
//   IMM, no gap handling - as before the fix: it keeps turning through the gap
//   IMM            - with the fix: after 10 s without data it assumes the
//                    aircraft is most likely (99%) flying straight again
//
// Real turns are short (an 18 deg turn takes 12 s here) and data gaps can be
// much longer, so "probably straight by now" is usually right. It is NOT right
// if the aircraft really is still turning when the data comes back: the
// second table runs that case too, so both sides of the trade-off are shown.
//
// Run from the project folder:  ./build/demo4a_turn_gap.exe
// Then plot:                    python demos/plot_demos.py
#include "sim.hpp"

static void row(const char* label, const sim::Summary& with, const sim::Summary& without) {
    std::printf("  %-26s %5.1f / %5.1f %6.1f / %6.1f %6.1f / %6.1f %6.1f / %6.1f %6.1f / %6.1f\n", label,
                with.raw_rms, with.raw_median, with.dr.rms, with.dr.median, with.kf.rms, with.kf.median,
                without.imm.rms, without.imm.median, with.imm.rms, with.imm.median);
}

int main() {
    std::printf("DEMO 4a: turn, then 30 s without messages\n\n");
    sim::Flight f;
    f.turn_rate_dps = 1.5;
    f.turn_start_s = 5;
    f.turn_end_s = 17;
    f.n_positions = 55;
    f.dropout_start_s = 15;
    f.dropout_end_s = 45;

    sim::Filters with{true, true, true}, without{true, true, false};
    sim::Summary a = sim::run("demo4a", f, with);
    sim::Summary b = sim::run("demo4a_nogap", f, without);

    std::printf("Error from the true position, RMS / median (m). Raw = the decoded positions\n"
                "(not counted during the gap: there are none); the others every 0.1 s.\n");
    std::printf("  %-26s %13s %15s %15s %15s %15s\n", "", "raw", "dead reckon.", "Kalman",
                "IMM no gap fix", "IMM");
    row("turn ends during the gap", a, b);

    sim::Flight g = f;
    g.turn_end_s = 1e9;   // keeps turning: the case where the fix guesses wrong
    row("still turning after it", sim::run("", g, with), sim::run("", g, without));
    std::printf("\nCSV written to build/demos/. Plot: python demos/plot_demos.py\n");
    return 0;
}
