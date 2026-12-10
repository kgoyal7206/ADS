// demo4_turn_imm.cpp
//
// DEMO 4: the same gentle turn as demo 3, now with an IMM
//
// What we're showing: demo 3's turn (north for 5 s, then right at 1.5 deg/s,
// same 10 m noise), run through BOTH filters on exactly the same messages:
//   Kalman - our straight-only filter from demo 3
//   IMM    - 5 models side by side: straight, and turns of 1.5 and 3 deg/s
//            to the right and to the left. It works out which model fits
//            the data best and blends them.
//
// Expect: on the straight part the IMM is as good as the Kalman filter;
// once the turn starts its "turning right" probability rises and it follows
// the curve, with no rejections or resets.
//
// The 1.5 deg/s turn exactly matches one of the IMM's models, which flatters
// it. So we also run turns that DON'T match a model (2.2 deg/s right and left)
// and a 3 deg/s left turn, and print their errors, without plotting them.
//
// Run from the project folder:  ./build/demo4_turn_imm.exe
// Then plot:                    python demos/plot_demos.py
#include "sim.hpp"

int main() {
    std::printf("DEMO 4: gentle turn (1.5 deg/s), Kalman vs IMM\n\n");
    sim::Filters both{true, true};

    sim::Flight turn;
    turn.turn_rate_dps = 1.5;
    sim::print_summary(sim::run("demo4", turn, both), both);

    std::printf("\nOther turns (not plotted), error in metres, RMS / median:\n");
    std::printf("  %-34s %13s %13s %13s\n", "turn", "dead reckon.", "Kalman", "IMM");
    for (double rate : {0.0, 1.5, 2.2, -3.0, -2.2}) {
        sim::Flight f;
        f.turn_rate_dps = rate;
        sim::Summary s = sim::run("", f, both);
        char label[40];
        if (rate == 0) std::snprintf(label, sizeof label, "none (straight)");
        else std::snprintf(label, sizeof label, "%.1f deg/s %s%s", std::fabs(rate), rate > 0 ? "right" : "left",
                           (rate == 1.5 || rate == -3.0) ? " (matches a model)" : "");
        std::printf("  %-34s %5.1f / %5.1f %5.1f / %5.1f %5.1f / %5.1f\n", label, s.dr.rms, s.dr.median,
                    s.kf.rms, s.kf.median, s.imm.rms, s.imm.median);
    }
    std::printf("\nCSV written to build/demos/. Plot: python demos/plot_demos.py\n");
    return 0;
}
