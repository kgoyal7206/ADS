// imm.cpp
#include "imm.hpp"

#include <algorithm>
#include <cmath>

static constexpr double PI = 3.14159265358979323846;

Imm::Imm(Config cfg) : cfg_(cfg) {
    models_.push_back({0.0, cfg_.straight_accel, {}, {}});
    for (double r : cfg_.turn_rates_dps) {
        models_.push_back({+r, cfg_.turn_accel, {}, {}});   // right
        models_.push_back({-r, cfg_.turn_accel, {}, {}});   // left
    }
    mu_.assign(models_.size(), 0.0);
}

// How the state moves in dt seconds, turning at rate_dps (positive = right).
// Straight: position += velocity * dt. Turning: the velocity vector rotates
// by the turn angle and the position follows the arc.
Imm::Mat4 Imm::transition(double rate_dps, double dt) {
    Mat4 F = Mat4::identity();
    // Heading is measured clockwise from north, so a right turn is a clockwise
    // rotation: in east/north maths terms that's a negative angular rate.
    double w = -rate_dps * PI / 180.0;
    if (std::fabs(w) < 1e-9) {
        F(0, 2) = dt;
        F(1, 3) = dt;
        return F;
    }
    double s = std::sin(w * dt), c = std::cos(w * dt);
    F(0, 2) = s / w;        F(0, 3) = -(1 - c) / w;
    F(1, 2) = (1 - c) / w;  F(1, 3) = s / w;
    F(2, 2) = c;            F(2, 3) = -s;
    F(3, 2) = s;            F(3, 3) = c;
    return F;
}

// Random acceleration of size 'accel' in each direction (same as Kalman1D, per axis)
Imm::Mat4 Imm::process_noise(double accel, double dt) {
    double q = accel * accel;
    Mat4 Q;
    for (int p = 0; p < 2; ++p) {   // p = position index, p + 2 = its velocity
        int v = p + 2;
        Q(p, p) = q * std::pow(dt, 4) / 4;
        Q(p, v) = Q(v, p) = q * std::pow(dt, 3) / 2;
        Q(v, v) = q * dt * dt;
    }
    return Q;
}

void Imm::start(double e, double n, double t) {
    double sp = cfg_.pos_noise_m;
    double sv = last_vel_ ? cfg_.vel_noise_mps : cfg_.unknown_vel_mps;
    for (Model& m : models_) {
        m.x = Vec4{};
        m.x(0, 0) = e;
        m.x(1, 0) = n;
        if (last_vel_) { m.x(2, 0) = (*last_vel_)(0, 0); m.x(3, 0) = (*last_vel_)(1, 0); }
        m.P = Mat4{};
        m.P(0, 0) = m.P(1, 1) = sp * sp;
        m.P(2, 2) = m.P(3, 3) = sv * sv;
    }
    // Start out believing "straight" most, the turn models share the rest
    mu_[0] = 0.6;
    for (size_t i = 1; i < mu_.size(); ++i) mu_[i] = 0.4 / (mu_.size() - 1);
    t_ = t;
    initialised_ = true;
    rejects_in_a_row_[0] = rejects_in_a_row_[1] = 0;
}

// Model probabilities to predict with after dt seconds without an update
std::vector<double> Imm::probabilities_after_gap(double dt) const {
    if (dt <= cfg_.gap_reset_s) return mu_;
    std::vector<double> mu(mu_.size(), (1.0 - cfg_.gap_straight_prob) / (mu_.size() - 1));
    mu[0] = cfg_.gap_straight_prob;
    return mu;
}

Imm::Vec4 Imm::state() const {
    Vec4 x;
    for (size_t i = 0; i < models_.size(); ++i) x = x + models_[i].x * mu_[i];
    return x;
}

void Imm::predicted_position(double t, double& e, double& n) const {
    e = n = 0;
    double dt = std::max(0.0, t - t_);
    std::vector<double> mu = probabilities_after_gap(dt);
    for (size_t i = 0; i < models_.size(); ++i) {
        Vec4 x = transition(models_[i].rate_dps, dt) * models_[i].x;
        e += mu[i] * x(0, 0);
        n += mu[i] * x(1, 0);
    }
}

// One IMM step for a measurement z = H x + noise, at time t.
// kind: 0 = position, 1 = velocity (for the rejection counters).
Imm::Result Imm::update(const Mat<2, 4>& H, const Mat<2, 1>& z, double noise_std, double t, int kind,
                        double time_std_s) {
    const int M = int(models_.size());
    double dt = std::max(0.0, t - t_);
    mu_ = probabilities_after_gap(dt);   // long gap: favour straight flight

    // 1. Mixing. c[j] = chance of being in model j after this step (before
    //    looking at the measurement). Each model j starts from a blend of all
    //    models, weighted by how likely it is we came from each one.
    double switch_prob = (1.0 - cfg_.stay_prob) / (M - 1);
    auto p = [&](int i, int j) { return i == j ? cfg_.stay_prob : switch_prob; };

    std::vector<double> c(M, 0.0);
    for (int j = 0; j < M; ++j)
        for (int i = 0; i < M; ++i) c[j] += p(i, j) * mu_[i];

    std::vector<Vec4> x0(M);
    std::vector<Mat4> P0(M);
    for (int j = 0; j < M; ++j) {
        for (int i = 0; i < M; ++i) x0[j] = x0[j] + models_[i].x * (p(i, j) * mu_[i] / c[j]);
        for (int i = 0; i < M; ++i) {
            Vec4 d = models_[i].x - x0[j];
            P0[j] = P0[j] + (models_[i].P + d * d.T()) * (p(i, j) * mu_[i] / c[j]);
        }
    }

    // 2. Predict each model forward with its own motion
    for (int j = 0; j < M; ++j) {
        Mat4 F = transition(models_[j].rate_dps, dt);
        models_[j].x = F * x0[j];
        models_[j].P = F * P0[j] * F.T() + process_noise(models_[j].accel, dt);
    }
    mu_ = c;
    t_ = t;

    // 3. How surprising is the measurement for each model?
    Mat<2, 2> R;
    R(0, 0) = R(1, 1) = noise_std * noise_std;
    std::vector<Mat<2, 1>> y(M);
    std::vector<Mat<2, 2>> S(M);
    std::vector<double> d2(M);
    double best = 1e300;
    for (int j = 0; j < M; ++j) {
        // Timing uncertainty: extra error along this model's velocity, (v * time_std)^2
        Mat<2, 2> Rj = R;
        if (time_std_s > 0) {
            double ve = models_[j].x(2, 0), vn = models_[j].x(3, 0), ts2 = time_std_s * time_std_s;
            Rj(0, 0) += ts2 * ve * ve;  Rj(0, 1) += ts2 * ve * vn;
            Rj(1, 0) += ts2 * vn * ve;  Rj(1, 1) += ts2 * vn * vn;
        }
        y[j] = z - H * models_[j].x;
        S[j] = H * models_[j].P * H.T() + Rj;
        d2[j] = (y[j].T() * inverse(S[j]) * y[j])(0, 0);   // squared distance in sigmas
        best = std::min(best, d2[j]);
    }

    // 4. Gate: if even the best model can't explain it, it's an outlier
    if (best > cfg_.gate_chi2) {
        if (++rejects_in_a_row_[kind] < cfg_.max_rejects) return Result::Rejected;
        if (kind == 0) {
            start(z(0, 0), z(1, 0), t);
        } else {
            for (Model& m : models_) {
                m.x(2, 0) = z(0, 0);
                m.x(3, 0) = z(1, 0);
                for (int i = 0; i < 4; ++i)
                    for (int k = 2; k < 4; ++k) m.P(i, k) = m.P(k, i) = 0.0;
                m.P(2, 2) = m.P(3, 3) = noise_std * noise_std;
            }
            rejects_in_a_row_[1] = 0;
        }
        return Result::Reset;
    }
    rejects_in_a_row_[kind] = 0;

    // 5. Kalman update of every model, and new model probabilities:
    //    likelihood of the measurement under each model x prior chance c[j]
    std::vector<double> loglik(M);
    for (int j = 0; j < M; ++j) {
        Mat<2, 2> Si = inverse(S[j]);
        Mat<4, 2> K = models_[j].P * H.T() * Si;
        models_[j].x = models_[j].x + K * y[j];
        models_[j].P = (Mat4::identity() - K * H) * models_[j].P;
        loglik[j] = -0.5 * d2[j] - 0.5 * std::log(det(S[j]));
    }
    double maxll = *std::max_element(loglik.begin(), loglik.end());
    double total = 0;
    for (int j = 0; j < M; ++j) {
        mu_[j] = c[j] * std::exp(loglik[j] - maxll);
        total += mu_[j];
    }
    for (int j = 0; j < M; ++j) mu_[j] = std::max(mu_[j] / total, 1e-6);   // never quite 0
    return Result::Accepted;
}

Imm::Result Imm::update_position(double e, double n, double t, double time_std_s) {
    if (initialised_ && t - t_ > cfg_.gap_reinit_s) initialised_ = false;   // track too old: restart
    if (!initialised_) {
        start(e, n, t);
        return Result::Initialised;
    }
    Mat<2, 4> H;
    H(0, 0) = 1;
    H(1, 1) = 1;
    Mat<2, 1> z;
    z(0, 0) = e;
    z(1, 0) = n;
    return update(H, z, cfg_.pos_noise_m, t, 0, time_std_s);
}

Imm::Result Imm::update_velocity(double ve, double vn, double t) {
    Mat<2, 1> z;
    z(0, 0) = ve;
    z(1, 0) = vn;
    last_vel_ = z;
    if (initialised_ && t - t_ > cfg_.gap_reinit_s) initialised_ = false;   // wait for a position
    if (!initialised_) return Result::Waiting;
    Mat<2, 4> H;
    H(0, 2) = 1;
    H(1, 3) = 1;
    return update(H, z, cfg_.vel_noise_mps, t, 1);
}
