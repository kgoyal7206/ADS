// test_imm.cpp - pass/fail tests for the IMM tracker
//
// Feeds the IMM measurements from a known flight (no message encoding: that is
// tested elsewhere) and checks that it:
//   1. stays accurate and believes "straight" when flying straight
//   2. detects a right turn and a left turn, and stays accurate through them
//   3. rejects an outlier, and resets after 3 rejections in a row
//   4. after a long gap, extrapolates straight instead of along a turn, and
//      restarts the track after a very long gap
#include "imm.hpp"

#include <cmath>
#include <cstdio>
#include <random>

static int g_pass = 0;
static int g_fail = 0;

static void check(bool ok, const char* what) {
    if (ok) { ++g_pass; return; }
    ++g_fail;
    std::printf("FAIL  %s\n", what);
}

static constexpr double PI = 3.14159265358979323846;
static constexpr double SPEED = 230.0;

// True flight: north at 230 m/s, turning at rate_dps (+ = right) from t = 5 s
struct Truth {
    double e, n, ve, vn;
};
static Truth truth(double t, double rate_dps) {
    double e = 0, n = 0, dt = 0.001;
    auto hdg = [&](double s) { return std::fmax(0.0, s - 5.0) * rate_dps * PI / 180; };
    for (double s = 0; s < t - 1e-9; s += dt) {
        e += SPEED * std::sin(hdg(s)) * dt;
        n += SPEED * std::cos(hdg(s)) * dt;
    }
    return {e, n, SPEED * std::sin(hdg(t)), SPEED * std::cos(hdg(t))};
}

// Sum of probabilities for straight / right / left models
static void beliefs(const Imm& imm, double& straight, double& right, double& left) {
    straight = right = left = 0;
    for (int i = 0; i < imm.model_count(); ++i) {
        double r = imm.rate_dps(i), p = imm.probabilities()[i];
        (r == 0 ? straight : r > 0 ? right : left) += p;
    }
}

// Fly for 20 s: position every 1 s (10 m noise), velocity every 1 s (0.5 m/s noise).
// Returns the RMS position error after the first few seconds.
static double fly(Imm& imm, double rate_dps, double& straight, double& right, double& left) {
    std::mt19937 rng(1);
    std::normal_distribution<double> pn(0, 10), vn(0, 0.5);
    double sq = 0;
    int count = 0;
    for (int k = 1; k <= 20; ++k) {
        double t = k;
        Truth s = truth(t, rate_dps);
        imm.update_position(s.e + pn(rng), s.n + pn(rng), t);
        Truth v = truth(t + 0.5, rate_dps);
        imm.update_velocity(v.ve + vn(rng), v.vn + vn(rng), t + 0.5);
        if (k >= 4) {
            Imm::Vec4 x = imm.state();
            sq += std::pow(std::hypot(x(0, 0) - v.e, x(1, 0) - v.n), 2);
            ++count;
        }
    }
    beliefs(imm, straight, right, left);
    return std::sqrt(sq / count);
}

static void test_straight() {
    Imm imm;
    double s, r, l;
    double err = fly(imm, 0.0, s, r, l);
    std::printf("straight:        error %5.1f m   straight %.2f right %.2f left %.2f\n", err, s, r, l);
    check(err < 8.0, "straight: error under 8 m");
    check(s > 0.7, "straight: believes straight");
}

static void test_right_turn() {
    Imm imm;
    double s, r, l;
    double err = fly(imm, 1.5, s, r, l);
    std::printf("right 1.5 deg/s: error %5.1f m   straight %.2f right %.2f left %.2f\n", err, s, r, l);
    check(err < 8.0, "right turn: error under 8 m");
    check(r > 0.7, "right turn: believes turning right");
}

static void test_left_turn_between_models() {
    Imm imm;
    double s, r, l;
    double err = fly(imm, -2.2, s, r, l);   // 2.2 deg/s left: not one of the model rates
    std::printf("left 2.2 deg/s:  error %5.1f m   straight %.2f right %.2f left %.2f\n", err, s, r, l);
    check(err < 8.0, "left turn (between model rates): error under 8 m");
    check(l > 0.7, "left turn: believes turning left");
}

static void test_outlier_and_reset() {
    using R = Imm::Result;
    Imm imm;
    check(imm.update_velocity(0, 100, 0) == R::Waiting, "velocity before start waits");
    check(imm.update_position(0, 0, 0) == R::Initialised, "first position starts the tracker");
    for (int t = 1; t <= 4; ++t)
        check(imm.update_position(0, 100.0 * t, t) == R::Accepted, "on-track positions accepted");

    // One outlier between good positions: rejected, and doesn't drag the estimate
    check(imm.update_position(0, 2500, 5) == R::Rejected, "outlier rejected");
    check(imm.update_position(0, 600, 6) == R::Accepted, "good position after outlier accepted");
    check(std::fabs(imm.state()(1, 0) - 600) < 20, "estimate not dragged by outlier");

    // The aircraft really is 1 km away: 3 rejections in a row -> reset
    check(imm.update_position(0, 1700, 7) == R::Rejected, "1st jump rejected");
    check(imm.update_position(0, 1800, 8) == R::Rejected, "2nd jump rejected");
    check(imm.update_position(0, 1900, 9) == R::Reset, "3rd jump in a row resets");
    check(std::fabs(imm.state()(1, 0) - 1900) < 1e-9, "reset restarts at the measurement");
}

// Sideways distance (m, + = right) of the IMM's prediction 'gap' seconds ahead
// from the straight line through its current position along its current velocity
static double sideways_after(const Imm& imm, double gap) {
    Imm::Vec4 x = imm.state();
    double e = 0, n = 0;
    imm.predicted_position(imm.time() + gap, e, n);
    double sp = std::hypot(x(2, 0), x(3, 0)), ue = x(2, 0) / sp, un = x(3, 0) / sp;
    double de = e - x(0, 0), dn = n - x(1, 0);
    return de * un - dn * ue;
}

static void test_long_gap() {
    // Sharp right turn (3 deg/s), so the IMM is sure it's turning right
    Imm imm;
    double s, r, l;
    fly(imm, 3.0, s, r, l);
    check(r > 0.7, "gap: believes turning right before the gap");

    // Short gap (5 s): the turn should still be followed. A 3 deg/s turn bends
    // ~150 m off the straight line in 5 s.
    check(sideways_after(imm, 5.0) > 100.0, "gap: short gap still extrapolates the turn");

    // Long gap (30 s): straight flight is favoured, so the prediction stays close
    // to the straight line. Continuing the 3 deg/s turn would put it ~4.4 km to
    // the right (a quarter circle); allow 1% of the 6.9 km travelled.
    double side = sideways_after(imm, 30.0);
    check(std::fabs(side) < 69.0, "gap: 30 s gap extrapolates (nearly) straight, not curved");

    // Very long gap (over 60 s): the old track is dropped
    double t = imm.time() + 61.0;
    check(imm.update_velocity(0, SPEED, t) == Imm::Result::Waiting, "gap: velocity after 61 s waits");
    check(imm.update_position(1000, 2000, t + 0.5) == Imm::Result::Initialised,
          "gap: position after 61 s restarts the track");
    Imm::Vec4 x = imm.state();
    check(x(0, 0) == 1000 && x(1, 0) == 2000 && x(3, 0) == SPEED,
          "gap: restarted at the new position with the latest velocity");
}

int main() {
    test_straight();
    test_right_turn();
    test_left_turn_between_models();
    test_outlier_and_reset();
    test_long_gap();
    std::printf("\n%d passed, %d failed\n", g_pass, g_fail);
    return g_fail ? 1 : 0;
}
