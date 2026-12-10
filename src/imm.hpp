// imm.hpp - Interacting Multiple Model (IMM) tracker
//
// Runs several Kalman filters side by side, each assuming a different motion:
//   model 0      straight flight (constant velocity)
//   models 1..   steady turns at fixed rates, each way (by default 1.5 and 3 deg/s)
//
// Each filter has state x = [east, north, east speed, north speed] (m, m/s).
// A turn links east and north (the velocity rotates), which is why these are
// 4x4 filters rather than separate 1D ones.
//
// After every measurement the IMM asks each model "how well did you predict
// this?" and updates the probability that the aircraft is in that model. The
// output is the probability-weighted blend of all models. Before each step the
// models' states are mixed a little, so a model that is currently unlikely
// doesn't drift away and can take over quickly when the aircraft starts turning.
//
// Outlier gating and reset work like Kalman1D: a measurement that no model can
// explain (more than ~3 sigma for every model) is rejected, and after
// max_rejects rejections in a row the tracker restarts from the measurement.
#pragma once
#include "matrix.hpp"

#include <optional>
#include <vector>

class Imm {
public:
    using Vec4 = Mat<4, 1>;
    using Mat4 = Mat<4, 4>;

    struct Config {
        double pos_noise_m     = 10.0;   // std dev of a position measurement
        double vel_noise_mps   = 1.0;    // std dev of a velocity measurement
        double unknown_vel_mps = 300.0;  // std dev of velocity before any is measured
        double straight_accel  = 1.0;    // allowed unexpected acceleration, straight model (m/s^2)
        double turn_accel      = 2.0;    // same for the turn models (turn rate may not match exactly)
        std::vector<double> turn_rates_dps = {1.5, 3.0};   // each is used turning right AND left
        double stay_prob       = 0.9;    // chance of staying in the same model between updates
        double gate_chi2       = 11.83;  // 2D equivalent of 3 sigma (chi-square, 2 dof, 99.7%)
        int    max_rejects     = 3;

        // Long gaps. A turn model extrapolated over a long gap curves far away, and
        // a real turn rarely lasts that long. So when the time since the last update
        // exceeds gap_reset_s, the model probabilities are reset to favour straight
        // flight (gap_straight_prob, the rest split across the turn models) before
        // predicting. After gap_reinit_s the old track is dropped and restarted.
        double gap_reset_s       = 10.0;
        double gap_straight_prob = 0.99;
        double gap_reinit_s      = 60.0;
    };

    enum class Result { Waiting, Initialised, Accepted, Rejected, Reset };

    Imm() : Imm(Config{}) {}
    explicit Imm(Config cfg);

    // time_std_s: how uncertain the measurement's TIME is (s). A position taken at
    // an uncertain time is uncertain along the direction of travel by speed x
    // time_std, so that error is added along each model's velocity. 0 = exact time.
    Result update_position(double east_m, double north_m, double t, double time_std_s = 0.0);
    Result update_velocity(double east_mps, double north_mps, double t);

    bool initialised() const { return initialised_; }
    Vec4 state() const;                       // blended estimate at time()
    double time() const { return t_; }

    // Blended position predicted forward to time t (doesn't change the tracker)
    void predicted_position(double t, double& east_m, double& north_m) const;

    // Model probabilities (sum to 1). Model 0 = straight, then one model per
    // turn rate and direction; rate_dps(i) > 0 = turning right, < 0 = left.
    const std::vector<double>& probabilities() const { return mu_; }
    double rate_dps(int i) const { return models_[i].rate_dps; }
    int model_count() const { return int(models_.size()); }

private:
    struct Model {
        double rate_dps;   // 0 = straight
        double accel;      // process noise
        Vec4 x;
        Mat4 P;
    };

    static Mat4 transition(double rate_dps, double dt);
    static Mat4 process_noise(double accel, double dt);

    void start(double e, double n, double t);
    std::vector<double> probabilities_after_gap(double dt) const;
    Result update(const Mat<2, 4>& H, const Mat<2, 1>& z, double noise_std, double t, int kind,
                  double time_std_s = 0.0);

    Config cfg_;
    std::vector<Model> models_;
    std::vector<double> mu_;           // model probabilities
    bool initialised_ = false;
    double t_ = 0;

    std::optional<Mat<2, 1>> last_vel_;   // latest velocity measurement (for start/reset)
    int rejects_in_a_row_[2] = {0, 0};    // [0] position, [1] velocity
};
