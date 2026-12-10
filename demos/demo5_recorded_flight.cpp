// demo5_recorded_flight.cpp
//
// DEMO 5: a REAL flight, recorded from the adsb.lol API, replayed through the filters
//
// What we're showing: there is no "true path" for a real aircraft, so instead
// we test PREDICTION. Just before each new position arrives, every method says
// where it expects the aircraft to be. Then we compare that with the position
// that actually arrives:
//   hold           - repeat the last position (no filter)
//   dead reckoning - last position + last reported velocity x time (no filter)
//   Kalman         - our straight-only filter (two Kalman1D, east and north)
//   IMM            - straight + 1.5 and 3 deg/s turns each way
// A method that predicts well on straight legs AND in turns is tracking well.
//
// We also compare the IMM's estimated turn rate (probability-weighted rate of
// its models) with the turn rate the aircraft itself reports (track_rate).
//
// Record a flight first:   python tools/record_flight.py
// Run:                     ./build/demo5_recorded_flight.exe data/recordings/<file>.csv
// Plot:                    python demos/plot_demos.py
#include "imm.hpp"
#include "kalman1d.hpp"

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

// One polled sample from the recording
struct Row {
    double t_pos, lat, lon, t_vel, gs_kt, track_deg, track_rate;
    bool has_vel, has_rate;
};

static std::vector<Row> read_recording(const char* path) {
    std::ifstream in(path);
    if (!in) { std::printf("Cannot open %s\n", path); std::exit(1); }
    std::string line;
    std::getline(in, line);   // header
    std::vector<std::string> header;
    { std::stringstream ss(line); std::string h; while (std::getline(ss, h, ',')) header.push_back(h); }
    auto col = [&](const char* name) {
        auto it = std::find(header.begin(), header.end(), name);
        if (it == header.end()) { std::printf("Recording has no '%s' column\n", name); std::exit(1); }
        return int(it - header.begin());
    };
    int c_tpos = col("t_pos"), c_lat = col("lat"), c_lon = col("lon"), c_tvel = col("t_vel"),
        c_gs = col("gs_kt"), c_trk = col("track_deg"), c_rate = col("track_rate");

    std::vector<Row> rows;
    while (std::getline(in, line)) {
        std::vector<std::string> f;
        std::stringstream ss(line); std::string x;
        while (std::getline(ss, x, ',')) f.push_back(x);
        f.resize(header.size());
        if (f[c_lat].empty()) continue;
        Row r{};
        r.t_pos = std::stod(f[c_tpos]); r.lat = std::stod(f[c_lat]); r.lon = std::stod(f[c_lon]);
        r.has_vel = !f[c_gs].empty() && !f[c_trk].empty();
        if (r.has_vel) { r.t_vel = std::stod(f[c_tvel]); r.gs_kt = std::stod(f[c_gs]); r.track_deg = std::stod(f[c_trk]); }
        r.has_rate = !f[c_rate].empty();
        if (r.has_rate) r.track_rate = std::stod(f[c_rate]);
        rows.push_back(r);
    }
    return rows;
}

// A measurement for the filters, in time order
struct Event {
    double t;
    bool is_pos;
    double a, b;          // east/north metres, or east/north speed m/s
    double track_rate;    // reported, for positions (NAN if unknown)
};

static double rms(const std::vector<double>& v) {
    double s = 0; for (double x : v) s += x * x;
    return v.empty() ? 0 : std::sqrt(s / v.size());
}

int main(int argc, char** argv) {
    if (argc < 2) {
        std::printf("Usage: demo5_recorded_flight <recording.csv>\n"
                    "Record one first with: python tools/record_flight.py\n");
        return 1;
    }
    std::vector<Row> rows = read_recording(argv[1]);
    if (rows.size() < 5) { std::printf("Recording too short (%zu rows)\n", rows.size()); return 1; }

    // Local flat-earth frame: metres east/north of the first position
    const double lat0 = rows[0].lat, lon0 = rows[0].lon;
    const double m_per_deg_lon = M_PER_DEG * std::cos(lat0 * PI / 180);
    const double t0 = rows[0].t_pos;

    // Turn polls into events. The API repeats the last value between updates,
    // so only NEW positions / velocities become measurements.
    std::vector<Event> events;
    double last_lat = NAN, last_lon = NAN, last_gs = NAN, last_trk = NAN, last_tpos = -1e300;
    for (const Row& r : rows) {
        if ((r.lat != last_lat || r.lon != last_lon) && r.t_pos > last_tpos) {
            events.push_back({r.t_pos - t0, true, (r.lon - lon0) * m_per_deg_lon, (r.lat - lat0) * M_PER_DEG,
                              r.has_rate ? r.track_rate : NAN});
            last_lat = r.lat; last_lon = r.lon; last_tpos = r.t_pos;
        }
        if (r.has_vel && (r.gs_kt != last_gs || r.track_deg != last_trk)) {
            double s = r.gs_kt * MPS_PER_KT, a = r.track_deg * PI / 180;
            events.push_back({r.t_vel - t0, false, s * std::sin(a), s * std::cos(a), NAN});
            last_gs = r.gs_kt; last_trk = r.track_deg;
        }
    }
    std::stable_sort(events.begin(), events.end(), [](const Event& x, const Event& y) { return x.t < y.t; });

    Kalman1D kf_e, kf_n;   // default config: 20 m position noise
    Imm::Config icfg;
    icfg.pos_noise_m = 20.0;   // same as the Kalman, for a fair comparison
    Imm imm(icfg);

    FILE* out = std::fopen("build/demos/demo5.csv", "w");
    if (!out) { std::printf("Cannot write build/demos/demo5.csv (create build/demos)\n"); return 1; }
    std::fprintf(out, "t,raw_e,raw_n,hold_e,hold_n,dr_e,dr_n,kf_e,kf_n,imm_e,imm_n,"
                      "kf_decision,imm_decision,imm_turn_dps,reported_turn_dps,"
                      "gap_s,imm_gap_s,p_straight_before,p_right_before,p_left_before\n");

    std::vector<double> err_hold, err_dr, err_kf, err_imm;
    bool have_pos = false, have_vel = false;
    double prev_e = 0, prev_n = 0, prev_t = 0, vel_e = 0, vel_n = 0;
    int n_pos = 0, kf_rej = 0, imm_rej = 0;
    double total_dt = 0;

    auto name = [](int r) { return r == 3 ? "rejected" : r == 4 ? "reset" : "accepted"; };

    for (const Event& ev : events) {
        if (!ev.is_pos) {
            kf_e.update_velocity(ev.a, ev.t);
            kf_n.update_velocity(ev.b, ev.t);
            imm.update_velocity(ev.a, ev.b, ev.t);
            vel_e = ev.a; vel_n = ev.b; have_vel = true;
            continue;
        }

        // Predictions made BEFORE seeing this position
        bool ready = have_pos && have_vel && kf_e.initialised() && imm.initialised();
        double he = prev_e, hn = prev_n;
        double de = prev_e + vel_e * (ev.t - prev_t), dn = prev_n + vel_n * (ev.t - prev_t);
        double ke = kf_e.predicted_position(ev.t), kn = kf_n.predicted_position(ev.t);
        double ie = 0, in = 0;
        imm.predicted_position(ev.t, ie, in);
        // IMM state just before this prediction: time since its last update of any
        // kind, and its model probabilities (straight / any right turn / any left turn)
        double imm_gap = ev.t - imm.time(), p_str = imm.probabilities()[0], p_r = 0, p_l = 0;
        for (int i = 1; i < imm.model_count(); ++i)
            (imm.rate_dps(i) > 0 ? p_r : p_l) += imm.probabilities()[i];

        auto re = kf_e.update_position(ev.a, ev.t);
        auto rn = kf_n.update_position(ev.b, ev.t);
        auto ri = imm.update_position(ev.a, ev.b, ev.t);
        int kd = std::max(int(re), int(rn));   // Result enums share the same order
        int id = int(ri);

        double turn = 0;   // IMM's turn rate estimate: probability-weighted model rates
        for (int i = 0; i < imm.model_count(); ++i) turn += imm.probabilities()[i] * imm.rate_dps(i);

        if (ready) {
            err_hold.push_back(std::hypot(he - ev.a, hn - ev.b));
            err_dr.push_back(std::hypot(de - ev.a, dn - ev.b));
            err_kf.push_back(std::hypot(ke - ev.a, kn - ev.b));
            err_imm.push_back(std::hypot(ie - ev.a, in - ev.b));
            kf_rej  += kd >= 3;
            imm_rej += id >= 3;
            total_dt += ev.t - prev_t;
            ++n_pos;
            std::fprintf(out, "%.3f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%.1f,%s,%s,%.3f,%.3f,"
                              "%.2f,%.2f,%.4f,%.4f,%.4f\n",
                         ev.t, ev.a, ev.b, he, hn, de, dn, ke, kn, ie, in, name(kd), name(id),
                         turn, ev.track_rate, ev.t - prev_t, imm_gap, p_str, p_r, p_l);
        }
        prev_e = ev.a; prev_n = ev.b; prev_t = ev.t; have_pos = true;
    }
    std::fclose(out);

    std::printf("DEMO 5: recorded flight %s\n\n", argv[1]);
    std::printf("%d positions over %.0f s (one every %.1f s on average)\n\n",
                n_pos, events.back().t, n_pos ? total_dt / n_pos : 0.0);
    std::printf("How far each method's prediction was from the next real position (RMS):\n");
    std::printf("  hold (repeat last position)   %7.1f m\n", rms(err_hold));
    std::printf("  dead reckoning (no filter)    %7.1f m\n", rms(err_dr));
    std::printf("  Kalman, straight only         %7.1f m   (%d positions rejected/reset)\n", rms(err_kf), kf_rej);
    std::printf("  IMM, straight + turns         %7.1f m   (%d positions rejected/reset)\n", rms(err_imm), imm_rej);
    std::printf("\nCSV written to build/demos/demo5.csv. Plot: python demos/plot_demos.py\n");
    return 0;
}
