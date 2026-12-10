// sim.hpp - shared code for the demos: a simulated flight, turned into real
// ADS-B messages, decoded, and optionally run through the Kalman filter.
//
// The aircraft flies at 230 m/s starting at 40.0 N, 75.0 W (= 0 m east, 0 m north).
// Every second it sends a position message (alternating even/odd CPR) with
// 10 m of GPS-like noise, and half a second later a ground-speed message.
// The messages are encoded with valid CRCs and decoded by our own decoder,
// exactly like received ones.
//
// Output (for demos/plot_demos.py), in build/demos/:
//   <name>_fixes.csv  one row per decoded position: truth, raw, filter decision
//   <name>_track.csv  every 0.1 s: truth, dead reckoning and the filter estimates
//                     (only with a filter)
//
// Errors are reported as RMS and median. Dead reckoning (no filter) = latest
// decoded position + latest decoded velocity x time since that position.
#pragma once
#include "decode.hpp"
#include "encode.hpp"
#include "imm.hpp"
#include "kalman1d.hpp"
#include "position_decode_pair.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <string>
#include <vector>

namespace sim {

constexpr double PI         = 3.14159265358979323846;
constexpr double M_PER_DEG  = 111195.0;
constexpr double MPS_PER_KT = 0.514444;
constexpr double LAT0 = 40.0, LON0 = -75.0;
constexpr uint32_t ICAO = 0xABC123;
constexpr double SPEED = 230.0;        // m/s
constexpr double NOISE = 10.0;         // m, std dev of position noise (each direction)

// Metres east/north of the start point <-> latitude/longitude
inline double to_lat(double n) { return LAT0 + n / M_PER_DEG; }
inline double to_lon(double e) { return LON0 + e / (M_PER_DEG * std::cos(LAT0 * PI / 180)); }
inline double to_n(double lat) { return (lat - LAT0) * M_PER_DEG; }
inline double to_e(double lon) { return (lon - LON0) * M_PER_DEG * std::cos(LAT0 * PI / 180); }

// The true flight: straight north, then (optionally) a steady turn, then
// (optionally) straight again. Messages can be cut off for a while (dropout).
struct Flight {
    double turn_rate_dps = 0.0;   // 0 = straight, + = right
    double turn_start_s  = 5.0;
    double turn_end_s    = 1e9;   // default: keeps turning
    int    n_positions   = 20;    // position messages, one per second from t = 1 s
    double dropout_start_s = -1, dropout_end_s = -1;   // no messages in [start, end)

    bool dropped(double t) const { return t >= dropout_start_s && t < dropout_end_s; }

    struct State { double e, n, ve, vn; };

    double heading(double t) const {   // radians, 0 = north, clockwise
        double turning_s = std::clamp(t, turn_start_s, turn_end_s) - turn_start_s;
        return turning_s * turn_rate_dps * PI / 180;
    }
    State at(double t) const {
        const double dt = 0.001;       // integrate in small steps
        double e = 0, n = 0;
        for (double s = 0; s < t - 1e-9; s += dt) {
            e += SPEED * std::sin(heading(s)) * dt;
            n += SPEED * std::cos(heading(s)) * dt;
        }
        return {e, n, SPEED * std::sin(heading(t)), SPEED * std::cos(heading(t))};
    }
};

// What a filter did with a position: the worse of the east and north results
inline const char* decision(Kalman1D::Result e, Kalman1D::Result n) {
    using R = Kalman1D::Result;
    if (e == R::Reset || n == R::Reset)       return "reset";
    if (e == R::Rejected || n == R::Rejected) return "rejected";
    return "accepted";
}
inline const char* decision(Imm::Result r) {
    if (r == Imm::Result::Reset)    return "reset";
    if (r == Imm::Result::Rejected) return "rejected";
    return "accepted";
}

// Which filters to run on the same messages
struct Filters {
    bool kalman = false;
    bool imm = false;
    bool imm_gap_handling = true;   // false = IMM without the long-gap rules (as before the fix)
};

struct Stats { double rms = 0, median = 0; int rejected = 0, resets = 0; };
struct Summary { double raw_rms = 0, raw_median = 0; int positions = 0; Stats dr, kf, imm; };

inline void finish(Stats& st, std::vector<double> err) {
    if (err.empty()) return;
    double sq = 0;
    for (double x : err) sq += x * x;
    st.rms = std::sqrt(sq / err.size());
    std::sort(err.begin(), err.end());
    size_t k = err.size() / 2;
    st.median = err.size() % 2 ? err[k] : 0.5 * (err[k - 1] + err[k]);
}

inline FILE* open_csv(const std::string& name) {
    std::string path = "build/demos/" + name;
    FILE* f = std::fopen(path.c_str(), "w");
    if (!f) { std::printf("Cannot write %s: run from the project folder, and create build/demos\n", path.c_str()); std::exit(1); }
    return f;
}

// Run one simulated flight through the chosen filters.
// name = "" runs it without writing any CSV files.
inline Summary run(const std::string& name, const Flight& flight, Filters use) {
    // Fixed seeds: the same noise every run and in every demo. Separate generators,
    // so the position noise is identical whether or not velocities are used.
    std::mt19937 rng(42), vel_rng(7);
    std::normal_distribution<double> pos_noise(0.0, NOISE);
    std::normal_distribution<double> vel_noise(0.0, 0.5);
    bool any_filter = use.kalman || use.imm;

    Kalman1D::Config cfg;
    cfg.pos_noise_m = NOISE;
    Kalman1D kf_e(cfg), kf_n(cfg);   // current filter: one 1D filter per direction
    Imm::Config icfg;
    icfg.pos_noise_m = NOISE;
    if (!use.imm_gap_handling) icfg.gap_reset_s = icfg.gap_reinit_s = 1e9;   // never triggers
    Imm imm(icfg);                   // IMM: straight + turn models
    PositionPairDecoder pairs;

    FILE* fixes = name.empty() ? nullptr : open_csv(name + "_fixes.csv");
    FILE* track = (name.empty() || !any_filter) ? nullptr : open_csv(name + "_track.csv");
    if (fixes) std::fprintf(fixes, "t,true_e,true_n,raw_e,raw_n,kf_decision,imm_decision\n");
    if (track) std::fprintf(track, "t,true_e,true_n,kf_e,kf_n,imm_e,imm_n,p_straight,p_right,p_left,dr_e,dr_n\n");

    Summary sum;
    std::vector<double> raw_err, dr_err, kf_err, imm_err;
    bool have_raw = false, have_vel = false;   // for dead reckoning
    double last_e = 0, last_n = 0, last_t = 0, last_ve = 0, last_vn = 0;

    // Walk through time in 0.1 s ticks; messages arrive at whole and half seconds
    for (int tick = 10; tick <= (flight.n_positions + 1) * 10; ++tick) {
        double t = tick / 10.0;
        Flight::State s = flight.at(t);

        if (tick % 10 == 0 && tick / 10 <= flight.n_positions && !flight.dropped(t)) {
            // Position message, with noise
            CprFormat fmt = ((tick / 10) % 2 == 1) ? CprFormat::Even : CprFormat::Odd;
            double ne = s.e + pos_noise(rng), nn = s.n + pos_noise(rng);
            Msg msg = encode_position(ICAO, to_lat(nn), to_lon(ne), 35000, fmt);

            if (crc_ok(msg)) if (auto p = pairs.add(msg, t)) {   // needs an even/odd pair
                double re = to_e(p->lon_deg), rn = to_n(p->lat_deg);
                const char* kd = "none";
                const char* id = "none";
                if (use.kalman) kd = decision(kf_e.update_position(re, t), kf_n.update_position(rn, t));
                if (use.imm)    id = decision(imm.update_position(re, rn, t));
                if (fixes) std::fprintf(fixes, "%.1f,%.2f,%.2f,%.2f,%.2f,%s,%s\n", t, s.e, s.n, re, rn, kd, id);

                raw_err.push_back(std::hypot(re - s.e, rn - s.n));
                last_e = re; last_n = rn; last_t = t; have_raw = true;
                sum.kf.rejected  += std::string(kd) == "rejected";
                sum.kf.resets    += std::string(kd) == "reset";
                sum.imm.rejected += std::string(id) == "rejected";
                sum.imm.resets   += std::string(id) == "reset";
            }
        }

        if (any_filter && tick % 10 == 5 && !flight.dropped(t)) {
            // Ground-speed message
            double ve = (s.ve + vel_noise(vel_rng)) / MPS_PER_KT;
            double vn = (s.vn + vel_noise(vel_rng)) / MPS_PER_KT;
            Msg msg = encode_velocity(ICAO, ve, vn, 0);
            if (auto v = get_velocity(msg)) {
                double a = v->angle_deg * PI / 180, spd = v->speed_kt * MPS_PER_KT;
                double east = spd * std::sin(a), north = spd * std::cos(a);
                last_ve = east; last_vn = north; have_vel = true;
                if (use.kalman) { kf_e.update_velocity(east, t); kf_n.update_velocity(north, t); }
                if (use.imm)    imm.update_velocity(east, north, t);
            }
        }

        // Each filter's estimate right now (predicted forward from its last update)
        bool ready = (!use.kalman || kf_e.initialised()) && (!use.imm || imm.initialised());
        if (any_filter && ready) {
            double ke = NAN, kn = NAN, ie = NAN, in = NAN;
            double ps = NAN, pr = NAN, pl = NAN, de = NAN, dn = NAN;
            if (have_raw && have_vel) {
                de = last_e + last_ve * (t - last_t);
                dn = last_n + last_vn * (t - last_t);
                dr_err.push_back(std::hypot(de - s.e, dn - s.n));
            }
            if (use.kalman) {
                ke = kf_e.predicted_position(t);
                kn = kf_n.predicted_position(t);
                kf_err.push_back(std::hypot(ke - s.e, kn - s.n));
            }
            if (use.imm) {
                imm.predicted_position(t, ie, in);
                imm_err.push_back(std::hypot(ie - s.e, in - s.n));
                ps = pr = pl = 0;
                for (int i = 0; i < imm.model_count(); ++i) {
                    double r = imm.rate_dps(i), p = imm.probabilities()[i];
                    (r == 0 ? ps : r > 0 ? pr : pl) += p;
                }
            }
            if (track) std::fprintf(track, "%.1f,%.2f,%.2f,%.2f,%.2f,%.2f,%.2f,%.3f,%.3f,%.3f,%.2f,%.2f\n",
                                    t, s.e, s.n, ke, kn, ie, in, ps, pr, pl, de, dn);
        }
    }
    if (fixes) std::fclose(fixes);
    if (track) std::fclose(track);

    Stats raw;
    finish(raw, raw_err);
    sum.raw_rms = raw.rms;
    sum.raw_median = raw.median;
    sum.positions = int(raw_err.size());
    finish(sum.dr, dr_err);
    finish(sum.kf, kf_err);
    finish(sum.imm, imm_err);
    return sum;
}

inline void print_summary(const Summary& s, Filters use) {
    std::printf("Raw decoded positions:  error RMS %5.1f m, median %5.1f m (%d positions)\n",
                s.raw_rms, s.raw_median, s.positions);
    if (use.kalman || use.imm)
        std::printf("Dead reckoning:         error RMS %5.1f m, median %5.1f m\n", s.dr.rms, s.dr.median);
    if (use.kalman)
        std::printf("Kalman (straight only): error RMS %5.1f m, median %5.1f m   rejected %d, resets %d\n",
                    s.kf.rms, s.kf.median, s.kf.rejected, s.kf.resets);
    if (use.imm)
        std::printf("IMM (straight + turns): error RMS %5.1f m, median %5.1f m   rejected %d, resets %d\n",
                    s.imm.rms, s.imm.median, s.imm.rejected, s.imm.resets);
}

}  // namespace sim
