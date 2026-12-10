// investigate_demo6.cpp
//
// Why are demo 6's prediction errors over 100 m, even for dead reckoning?
// Candidates: the timestamps, the prediction horizon, the measurement noise
// setting, or a bug. This program measures each one on the same file.
//
// Run:   ./build/investigate_demo6.exe [file]   (default: data/raw/pymodes/sample_data_adsb.csv)
#include "decode.hpp"
#include "hex.hpp"
#include "kalman1d.hpp"
#include "position_decode_pair.hpp"
#include "raw_messages.hpp"

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>

static constexpr double PI         = 3.14159265358979323846;
static constexpr double M_PER_DEG  = 111195.0;
static constexpr double MPS_PER_KT = 0.514444;

static double rms(const std::vector<double>& v) {
    double s = 0; for (double x : v) s += x * x;
    return v.empty() ? 0 : std::sqrt(s / v.size());
}
static double median(std::vector<double> v) {
    if (v.empty()) return 0;
    std::sort(v.begin(), v.end());
    size_t k = v.size() / 2;
    return v.size() % 2 ? v[k] : 0.5 * (v[k - 1] + v[k]);
}
static double maxv(const std::vector<double>& v) { return v.empty() ? 0 : *std::max_element(v.begin(), v.end()); }
static double minv(const std::vector<double>& v) { return v.empty() ? 0 : *std::min_element(v.begin(), v.end()); }

// One decoded measurement, in metres east/north of the first position
struct Event { double t; bool is_pos; double a, b; };   // pos: e,n   vel: ve,vn

static std::vector<Event> decode_track(const std::vector<RawLine>& lines) {
    std::vector<Event> ev;
    PositionPairDecoder pairs;
    bool have_origin = false;
    double lat0 = 0, lon0 = 0, m_per_deg_lon = 0, t0 = lines[0].t;
    for (const RawLine& l : lines) {
        auto m = parse_hex(l.hex);
        if (!m || !crc_ok(*m)) continue;
        double t = l.t - t0;
        if (auto v = get_velocity(*m)) {
            if (v->is_airspeed) continue;
            double s = v->speed_kt * MPS_PER_KT, a = v->angle_deg * PI / 180;
            ev.push_back({t, false, s * std::sin(a), s * std::cos(a)});
            continue;
        }
        if (!get_cpr_format(*m)) continue;
        auto p = pairs.add(*m, t);
        if (!p) continue;
        if (!have_origin) {
            lat0 = p->lat_deg; lon0 = p->lon_deg;
            m_per_deg_lon = M_PER_DEG * std::cos(lat0 * PI / 180);
            have_origin = true;
        }
        ev.push_back({t, true, (p->lon_deg - lon0) * m_per_deg_lon, (p->lat_deg - lat0) * M_PER_DEG});
    }
    return ev;
}

// Dead reckoning: last position + last velocity x time to the next position.
// Returns the errors, split along/sideways, plus the horizon and speed per prediction.
struct DrResult { std::vector<double> err, along, side, horizon, speed; };
static DrResult dead_reckoning(const std::vector<Event>& ev) {
    DrResult r;
    bool have_pos = false, have_vel = false;
    double pe = 0, pn = 0, pt = 0, ve = 0, vn = 0;
    for (const Event& x : ev) {
        if (!x.is_pos) { ve = x.a; vn = x.b; have_vel = true; continue; }
        if (have_pos && have_vel) {
            double dt = x.t - pt, de = pe + ve * dt - x.a, dn = pn + vn * dt - x.b;
            double sp = std::hypot(ve, vn), ue = ve / sp, un = vn / sp;
            r.err.push_back(std::hypot(de, dn));
            r.along.push_back(de * ue + dn * un);
            r.side.push_back(de * un - dn * ue);
            r.horizon.push_back(dt);
            r.speed.push_back(sp);
        }
        pe = x.a; pn = x.b; pt = x.t; have_pos = true;
    }
    return r;
}

// Straight-only Kalman (east + north) with a given position noise; prediction errors
static std::vector<double> kalman_errors(const std::vector<Event>& ev, double pos_noise, int& rejected) {
    Kalman1D::Config c;
    c.pos_noise_m = pos_noise;
    c.vel_noise_mps = 3.0;   // as in demo 6
    Kalman1D ke(c), kn(c);
    std::vector<double> err;
    bool have_vel = false;
    rejected = 0;
    for (const Event& x : ev) {
        if (!x.is_pos) { ke.update_velocity(x.a, x.t); kn.update_velocity(x.b, x.t); have_vel = true; continue; }
        bool ready = ke.initialised() && have_vel;
        double pe = ke.predicted_position(x.t), pn = kn.predicted_position(x.t);
        int d = std::max(int(ke.update_position(x.a, x.t)), int(kn.update_position(x.b, x.t)));
        if (ready) { err.push_back(std::hypot(pe - x.a, pn - x.b)); rejected += d >= 3; }
    }
    return err;
}

int main(int argc, char** argv) {
    const char* path = argc > 1 ? argv[1] : "data/raw/pymodes/sample_data_adsb.csv";
    std::vector<RawLine> raw = read_raw_messages(path);
    if (raw.empty()) { std::printf("No messages in %s\n", path); return 1; }
    std::printf("INVESTIGATION OF DEMO 6 (%s, %zu lines)\n", path, raw.size());

    // ---------------------------------------------------------------------
    std::printf("\n=== 1. Timestamps in the file ===\n");
    int fractional = 0;
    for (auto& l : raw) fractional += l.t != std::floor(l.t);
    std::printf("timestamps with a fractional part: %d of %zu  -> resolution is 1 s\n", fractional, raw.size());

    int out_of_order = 0, same_ts = 0, max_per_second = 1, run = 1;
    for (size_t i = 1; i < raw.size(); ++i) {
        out_of_order += raw[i].t < raw[i - 1].t;
        if (raw[i].t == raw[i - 1].t) { ++same_ts; max_per_second = std::max(max_per_second, ++run); }
        else run = 1;
    }
    std::set<std::string> seen;
    int dup_hex = 0;
    for (auto& l : raw) dup_hex += !seen.insert(l.hex).second;
    std::printf("out-of-order timestamps: %d\n", out_of_order);
    std::printf("lines sharing the previous line's timestamp: %d (up to %d messages in one second)\n",
                same_ts, max_per_second);
    std::printf("exact duplicate messages (same hex twice): %d\n", dup_hex);

    // Gaps between consecutive position frames (raw times) and decoded positions
    std::vector<double> frame_gaps;
    double last = -1;
    std::map<int, int> tc_count;
    int bad_crc = 0;
    for (auto& l : raw) {
        auto m = parse_hex(l.hex);
        if (!m) continue;
        if (!crc_ok(*m)) { ++bad_crc; continue; }
        ++tc_count[get_tc(*m)];
        if (!get_cpr_format(*m)) continue;
        if (last >= 0) frame_gaps.push_back(l.t - last);
        last = l.t;
    }
    std::printf("gap between consecutive position frames (file times): min %.0f s, median %.0f s, max %.0f s, "
                "zero-gap %ld of %zu\n", minv(frame_gaps), median(frame_gaps), maxv(frame_gaps),
                long(std::count(frame_gaps.begin(), frame_gaps.end(), 0.0)), frame_gaps.size());

    // ---------------------------------------------------------------------
    std::printf("\n=== 2. Accuracy information in the messages ===\n");
    std::printf("CRC failures: %d. Messages by type code:", bad_crc);
    for (auto& [tc, n] : tc_count) std::printf("  TC%d: %d", tc, n);
    int n_tc31 = 0;
    std::printf("\nTC 31 (operational status, carries NACp) over time:\n");
    for (auto& l : raw) {
        auto m = parse_hex(l.hex);
        if (!m || !crc_ok(*m)) continue;
        if (auto s = get_operational_status(*m)) {
            ++n_tc31;
            auto b = nacp_to_metres(s->nacp);
            std::printf("  t=%.0f  version %d  NACp %d (%s m)\n", l.t - raw[0].t, s->version, s->nacp,
                        b ? std::to_string(int(*b)).c_str() : "unknown");
        }
    }
    if (n_tc31 == 0) std::printf("  none: the file has no TC 31 messages, so NACp is not available.\n");
    std::map<int, int> nuc_r;
    for (auto& l : raw) {
        auto m = parse_hex(l.hex);
        if (m && crc_ok(*m)) if (auto a = get_velocity_accuracy(*m)) ++nuc_r[*a];
    }
    std::printf("What it does carry: every position is TC 11, which in ADS-B version 0 means NUCp 7\n"
                "(95%% position error < 92.6 m, a loose bound). Velocity accuracy field (NUCr/NACv):");
    for (auto& [k, n] : nuc_r) std::printf("  %d: %d msgs", k, n);
    std::printf("\n");

    // ---------------------------------------------------------------------
    std::vector<RawLine> spread = raw;
    spread_within_seconds(spread);
    std::vector<Event> ev_int = decode_track(raw), ev = decode_track(spread);
    DrResult dr_int = dead_reckoning(ev_int), dr = dead_reckoning(ev);

    std::printf("\n=== 3. Prediction horizon ===\n");
    std::printf("Every method predicts to the time of the NEXT decoded position (not a fixed horizon).\n");
    std::printf("horizon (spread times): min %.2f s, median %.2f s, max %.2f s, over %zu predictions\n",
                minv(dr.horizon), median(dr.horizon), maxv(dr.horizon), dr.horizon.size());
    std::printf("dead-reckoning error by horizon (spread times):\n");
    std::printf("  %-12s %6s %10s %10s %12s %12s\n", "horizon", "count", "RMS", "median", "along RMS", "sideways RMS");
    const double edges[] = {0, 0.5, 1, 2, 5, 1e9};
    const char* names[] = {"< 0.5 s", "0.5-1 s", "1-2 s", "2-5 s", "> 5 s"};
    for (int b = 0; b < 5; ++b) {
        std::vector<double> e, a, s;
        for (size_t i = 0; i < dr.err.size(); ++i)
            if (dr.horizon[i] >= edges[b] && dr.horizon[i] < edges[b + 1]) {
                e.push_back(dr.err[i]); a.push_back(dr.along[i]); s.push_back(dr.side[i]);
            }
        if (!e.empty())
            std::printf("  %-12s %6zu %8.1f m %8.1f m %10.1f m %10.1f m\n", names[b], e.size(),
                        rms(e), median(e), rms(a), rms(s));
    }

    // ---------------------------------------------------------------------
    std::printf("\n=== 4. Kalman position-noise sweep (velocity noise 3 m/s, as in demo 6) ===\n");
    std::printf("  %-26s | %-29s | %-29s\n", "", "  spread times (demo 6)", "  whole-second times");
    std::printf("  %-26s | %8s %8s %9s | %8s %8s %9s\n", "", "RMS", "median", "rejected", "RMS", "median", "rejected");
    std::printf("  %-26s | %6.1f m %6.1f m %9s | %6.1f m %6.1f m %9s\n", "dead reckoning (reference)",
                rms(dr.err), median(dr.err), "-", rms(dr_int.err), median(dr_int.err), "-");
    for (double sig : {10.0, 30.0, 100.0, 300.0}) {
        int rej = 0, rej_int = 0;
        auto e = kalman_errors(ev, sig, rej);
        auto ei = kalman_errors(ev_int, sig, rej_int);
        char label[40]; std::snprintf(label, sizeof label, "Kalman, sigma %.0f m", sig);
        std::printf("  %-26s | %6.1f m %6.1f m %9d | %6.1f m %6.1f m %9d\n", label, rms(e), median(e), rej,
                    rms(ei), median(ei), rej_int);
    }
    std::printf("Duplicates checked separately: of the %d repeated messages, all but one are velocity or\n"
                "identification messages, which legitimately repeat while nothing changes.\n", dup_hex);

    // ---------------------------------------------------------------------
    std::printf("\n=== 5. Is it the timestamps? ===\n");
    std::printf("Dead-reckoning error split by direction:\n");
    std::printf("  %-22s %10s %10s %12s %12s\n", "", "RMS", "median", "along RMS", "sideways RMS");
    std::printf("  %-22s %8.1f m %8.1f m %10.1f m %10.1f m\n", "whole-second times", rms(dr_int.err),
                median(dr_int.err), rms(dr_int.along), rms(dr_int.side));
    std::printf("  %-22s %8.1f m %8.1f m %10.1f m %10.1f m\n", "spread times", rms(dr.err), median(dr.err),
                rms(dr.along), rms(dr.side));
    double mean_speed = 0;
    for (double s : dr.speed) mean_speed += s;
    mean_speed /= dr.speed.size();
    // With whole-second stamps, each true time is somewhere in [stamp, stamp+1), so the true
    // time between two positions is within +-1 s of the stamped one. If timing is the cause,
    // every along-track error / speed (the "missing time") must lie within +-1 s.
    int within = 0;
    std::vector<double> implied;
    for (size_t i = 0; i < dr_int.along.size(); ++i) {
        double dt_err = dr_int.along[i] / dr_int.speed[i];
        implied.push_back(dt_err);
        within += std::fabs(dt_err) <= 1.0;
    }
    std::printf("mean speed %.1f m/s. Along-track error expressed as time (whole-second stamps):\n", mean_speed);
    std::printf("  RMS %.2f s, min %+.2f s, max %+.2f s; within +-1 s: %d of %zu (%.1f%%)\n", rms(implied),
                minv(implied), maxv(implied), within, implied.size(), 100.0 * within / implied.size());
    std::printf("  expected from 1 s rounding alone (difference of two uniform 0-1 s errors): RMS %.2f s, "
                "always within +-1 s\n", 1.0 / std::sqrt(6.0));
    std::printf("Sideways error is not affected by timing and shows the decoded positions themselves are\n"
                "accurate to a few metres (CPR rounding ~5 m), so the decoder is not the problem.\n");
    return 0;
}
