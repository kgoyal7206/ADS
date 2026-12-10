// demo6_real_raw.cpp
//
// DEMO 6: REAL raw ADS-B messages from one aircraft, through our whole pipeline
//
// What we're showing: 12 minutes of real messages from aircraft 406B90
// (EZY85MH), recorded by a ground receiver in March 2016. The file is the
// sample data shipped with the pyModeS project (GPL-3.0):
//   https://github.com/junzis/pyModeS/blob/master/tests/data/sample_data_adsb.csv
// Download it to data/raw/pymodes/sample_data_adsb.csv.
//
// Every message goes through OUR code, exactly like live data would:
//   hex -> CRC check (bad ones discarded) -> decode -> even/odd CPR pairing
//   -> Kalman filter and IMM
// and, like demo 5, each method predicts the next position before it arrives.
//
// One weakness of this file: timestamps are whole seconds, so several messages
// share one. We spread the messages within each second evenly, which is the
// usual workaround (the receiver got them in that order).
//
// The "true" turn rate is worked out from the velocity messages: how fast the
// reported track angle changes (smoothed over 5 s).
//
// Run:   ./build/demo6_real_raw.exe [file]     (default: the path above)
// Plot:  python demos/plot_demos.py
#include "demo6_common.hpp"

int main(int argc, char** argv) {
    return demo6::run(argc, argv, true, "demo6", "DEMO 6: real raw messages, times spread within each second");
}
