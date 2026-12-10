// demo6a_whole_seconds.cpp
//
// DEMO 6a: demo 6 again, but WITHOUT spreading the timestamps
//
// The pyModeS sample only has whole-second timestamps. Demo 6 spread the
// messages within each second evenly over that second. The investigation
// (investigate_demo6) found that this makes predictions WORSE: dead reckoning
// 147 m RMS with spread times vs 118 m with whole-second times. The messages
// within a second are evidently not evenly spaced, so spreading adds error
// instead of removing it.
//
// So here every message keeps its whole second, placed at the middle of it
// (true time = that second +-0.5 s, std dev 1/sqrt(12) = 0.29 s, which is the
// timing uncertainty the IMM is already told about). Everything else is the
// same as demo 6.
//
// Run:   ./build/demo6a_whole_seconds.exe [file]
// Plot:  python demos/plot_demos.py
#include "demo6_common.hpp"

int main(int argc, char** argv) {
    return demo6::run(argc, argv, false, "demo6a", "DEMO 6a: real raw messages, whole-second times (not spread)");
}
