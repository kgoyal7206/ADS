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
#include "decode.hpp"
#include "hex.hpp"
#include "imm.hpp"
#include "kalman1d.hpp"
#include "position_decode_pair.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>

static constexpr double PI         = 3.14159265358979323846;
static constexpr double M_PER_DEG  = 111195.0;
static constexpr double MPS_PER_KT = 0.514444;

struct Line { double t; std::string hex; };

// Accepts either 'timestamp,"hex",...' (pyModeS CSV) or 'timestamp hex' per line
static std::vector<Line> read_messages(const char* path) {
    std::ifstream in(path);
    if (!in) {
        std::printf("Cannot open %s\nDownload it from https://github.com/junzis/pyModeS/blob/master/"
                    "tests/data/sample_data_adsb.csv\n", path);
        std::exit(1);
    }
    std::vector<Line> out;
    std::string line;
    while (std::getline(in, line)) {
        for (char& c : line) if (c == ',' || c == '"') c = ' ';
        std::istringstream ss(line);
        Line l;
        if (ss >> l.t >> l.hex) out.push_back(l);
    }
    // Spread messages that share a whole-second timestamp evenly over that second
    for (size_t i = 0; i < out.size();) {
        size_t j = i;
        while (j < out.size() && out[j].t == out[i].t) ++j;
        for (size_t k = i; k < j; ++k) out[k].t += (k - i + 0.5) / double(j - i);
        i = j;
    }
    return out;
}

static double rms(const std::vector<double>& v) {
    double s = 0; for (double x : v) s += x * x;
    return v.empty() ? 0 : std::sqrt(s / v.size());
}

int main(int argc, char** argv) {
    const char* path = argc > 1 ? argv[1] : "data/raw/pymodes/sample_data_adsb.csv";
    std::vector<Line> lines = read_messages(path);
    if (lines.empty()) { std::printf("No messages in %s\n", path); return 1; }

    // Noise: the positions themselves are accurate to a few metres, but the
    // whole-second timestamps make each one's TIME uncertain (spread evenly over
    // the second, so std dev = 1/sqrt(12) = 0.29 s). At 250 m/s that is ~70 m
    // of error ALONG the track, and almost none sideways.
    //  - The straight-only Kalman runs east and north separately, so it can only
    //    take one noise level for every direction: we give it 100 m.
    //  - The IMM is 2D, so it is told the real shape: 5 m in every direction plus
    //    the timing error along the direction of travel.
    //  - Velocity: tuned on this file to 3 m/s (default 1). Velocities are rounded
    //    to 1 kt per direction and also have uncertain times; trusting them too
    //    much makes the estimate slowly wander along the track (1 m/s: up to
    //    67 m; 3 m/s: 27 m), trusting them too little is worse again (5 m/s).
    const double TIME_STD = 1.0 / std::sqrt(12.0);
    const double VEL_NOISE = 3.0;
    Kalman1D::Config kcfg;
    kcfg.pos_noise_m = 100.0;
    kcfg.vel_noise_mps = VEL_NOISE;
    Kalman1D kf_e(kcfg), kf_n(kcfg);
    Imm::Config icfg;
    icfg.pos_noise_m = 5.0;
    icfg.vel_noise_mps = VEL_NOISE;
    Imm imm(icfg);
    PositionPairDecoder pairs;

    // Track angle history, to work out the real turn rate
    struct TrackSample { double t, deg; };
    std::vector<TrackSample> tracks;
    auto turn_rate_now = [&](double t) -> double {
        // change in track over the last ~5 s, in deg/s (positive = right)
        const TrackSample* old = nullptr;
        for (auto it = tracks.rbegin(); it != tracks.rend(); ++it)
            if (t - it->t >= 5.0) { old = &*it; break; }
        if (!old || tracks.empty()) return NAN;
        double d = tracks.back().deg - old->deg;
        d = std::fmod(d + 540.0, 360.0) - 180.0;   // wrap into -180..180
        return d / (tracks.back().t - old->t);
    };

    FILE* out = std::fopen("build/demos/demo6.csv", "w");
    if (!out) { std::printf("Cannot write build/demos/demo6.csv (create build/demos)\n"); return 1; }
    std::fprintf(out, "t,raw_e,raw_n,hold_e,hold_n,dr_e,dr_n,kf_e,kf_n,imm_e,imm_n,"
                      "kf_decision,imm_decision,imm_turn_dps,reported_turn_dps,dir_e,dir_n,"
                      "kf_est_e,kf_est_n,imm_est_e,imm_est_n\n");

    bool have_origin = false, have_pos = false, have_vel = false;
    double lat0 = 0, lon0 = 0, m_per_deg_lon = 0, t0 = lines[0].t;
    double prev_e = 0, prev_n = 0, prev_t = 0, vel_e = 0, vel_n = 0;
    int bad_hex = 0, bad_crc = 0, other = 0, n_vel = 0, n_pos_frames = 0;
    std::vector<double> err_hold, err_dr, err_kf, err_imm;
    // Errors split into along the direction of travel / sideways (+ = right of track)
    std::vector<double> along[3], side[3];   // [0] dead reckoning, [1] Kalman, [2] IMM
    int kf_rej = 0, imm_rej = 0;
    auto name = [](int r) { return r == 3 ? "rejected" : r == 4 ? "reset" : "accepted"; };

    for (const Line& l : lines) {
        double t = l.t - t0;
        auto m = parse_hex(l.hex);
        if (!m) { ++bad_hex; continue; }
        if (!crc_ok(*m)) { ++bad_crc; continue; }   // corrupted: discard

        if (auto v = get_velocity(*m)) {
            if (v->is_airspeed) { ++other; continue; }
            double s = v->speed_kt * MPS_PER_KT, a = v->angle_deg * PI / 180;
            vel_e = s * std::sin(a); vel_n = s * std::cos(a); have_vel = true;
            kf_e.update_velocity(vel_e, t);
            kf_n.update_velocity(vel_n, t);
            imm.update_velocity(vel_e, vel_n, t);
            tracks.push_back({t, v->angle_deg});
            ++n_vel;
            continue;
        }
        if (!get_cpr_format(*m)) { ++other; continue; }   // identification etc.
        ++n_pos_frames;

        auto p = pairs.add(*m, t);   // needs an even/odd pair
        if (!p) continue;
        if (!have_origin) {
            lat0 = p->lat_deg; lon0 = p->lon_deg;
            m_per_deg_lon = M_PER_DEG * std::cos(lat0 * PI / 180);
            have_origin = true;
        }
        double e = (p->lon_deg - lon0) * m_per_deg_lon, n = (p->lat_deg - lat0) * M_PER_DEG;

        // Predictions made BEFORE seeing this position
        bool ready = have_pos && have_vel && kf_e.initialised() && imm.initialised();
        double de = prev_e + vel_e * (t - prev_t), dn = prev_n + vel_n * (t - prev_t);
        double ke = kf_e.predicted_position(t), kn = kf_n.predicted_position(t);
        double ie = 0, in = 0;
        imm.predicted_position(t, ie, in);

        int kd = std::max(int(kf_e.update_position(e, t)), int(kf_n.update_position(n, t)));
        int id = int(imm.update_position(e, n, t, TIME_STD));
        double turn = 0;
        for (int i = 0; i < imm.model_count(); ++i) turn += imm.probabilities()[i] * imm.rate_dps(i);

        if (ready) {
            err_hold.push_back(std::hypot(prev_e - e, prev_n - n));
            err_dr.push_back(std::hypot(de - e, dn - n));
            err_kf.push_back(std::hypot(ke - e, kn - n));
            err_imm.push_back(std::hypot(ie - e, in - n));
            kf_rej += kd >= 3;
            imm_rej += id >= 3;

            double sp = std::hypot(vel_e, vel_n);
            double ue = vel_e / sp, un = vel_n / sp;   // unit vector, direction of travel
            const double pe[3] = {de, ke, ie}, pn[3] = {dn, kn, in};
            for (int k = 0; k < 3; ++k) {
                double ex = pe[k] - e, ey = pn[k] - n;
                along[k].push_back(ex * ue + ey * un);
                side[k].push_back(ex * un - ey * ue);
            }
            Imm::Vec4 est = imm.state();   // estimates AFTER taking in this position
            std::fprintf(out, "%.3f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%s,%s,%.3f,%.3f,%.4f,%.4f,"
                              "%.1f,%.1f,%.1f,%.1f\n",
                         t, e, n, prev_e, prev_n, de, dn, ke, kn, ie, in, name(kd), name(id),
                         turn, turn_rate_now(t), ue, un,
                         kf_e.position(), kf_n.position(), est(0, 0), est(1, 0));
        }
        prev_e = e; prev_n = n; prev_t = t; have_pos = true;
    }
    std::fclose(out);

    std::printf("DEMO 6: real raw messages from %s\n\n", path);
    std::printf("%zu messages: %d bad hex, %d failed CRC (discarded), %d velocity, %d position frames, %d other\n",
                lines.size(), bad_hex, bad_crc, n_vel, n_pos_frames, other);
    std::printf("%zu positions decoded and predicted, over %.0f s\n\n", err_imm.size(), lines.back().t - t0);
    std::printf("How far each method's prediction was from the next real position (RMS):\n");
    std::printf("  hold (repeat last position)   %7.1f m\n", rms(err_hold));
    std::printf("  dead reckoning (no filter)    %7.1f m\n", rms(err_dr));
    std::printf("  Kalman, straight only         %7.1f m   (%d positions rejected/reset)\n", rms(err_kf), kf_rej);
    std::printf("  IMM, straight + turns         %7.1f m   (%d positions rejected/reset)\n", rms(err_imm), imm_rej);
    std::printf("\nSplit by direction (RMS). Along-track is limited by the 1 s timestamps;\n"
                "sideways is not, and shows how well turns are followed:\n");
    std::printf("  %-28s %10s %10s\n", "", "along", "sideways");
    const char* labels[3] = {"dead reckoning (no filter)", "Kalman, straight only", "IMM, straight + turns"};
    for (int k = 0; k < 3; ++k)
        std::printf("  %-28s %8.1f m %8.1f m\n", labels[k], rms(along[k]), rms(side[k]));
    std::printf("\nCSV written to build/demos/demo6.csv. Plot: python demos/plot_demos.py\n");
    return 0;
}
