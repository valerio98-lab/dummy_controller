#include "kalman_filter.hpp"


using KF = KalmanFilter;

KF::KalmanFilter(
    const Mx& A, const Mx& B, const Mx& C,
    const Mx& Q, const Mx& R,
    const Vx& x0, const Mx& P0
) : A_{A}, B_{B}, C_{C}, Q_{Q}, R_{R}, x_{x0}, P_{P0} {}

void KF::predict(const Vx& input) {
    x_ = A_ * x_ + B_ * input;
    P_ = A_ * P_ * A_.transpose() + Q_;
}

void KF::update(const Vx& measurement) {
    Vx innovation = measurement - C_ * x_;
    Mx S = C_ * P_ * C_.transpose() + R_;
    Mx K = P_ * C_.transpose() * S.inverse();

    x_ = x_ + K * innovation;
    Mx I = Mx::Identity(x_.size(), x_.size());
    P_ = (I - K * C_) * P_;
}


using EKF = ExtendedKalmanFilter;

EKF::ExtendedKalmanFilter(
    const Model& model, double dt, int substeps,
    const Mx& C, const Mx& Q, const Mx& R,
    const Vx& x0, const Mx& P0
) : model_{model}, dt_{dt}, substeps_{substeps}, integrator_{"rk4", dt / substeps},
    C_{C}, Q_{Q}, R_{R}, x_{x0}, P_{P0} {}

void EKF::predict(const Vx& input) {
    Mx F = discretize(model_.linearize(x_, input), dt_).A;

    for (int i{0}; i<substeps_; ++i) {
        x_ = integrator_.step(model_, x_, input);
    }
    P_ = F * P_ * F.transpose() + Q_;
}

void EKF::update(const Vx& measurement) {
    Vx innovation = measurement - C_ * x_;
    Mx S = C_ * P_ * C_.transpose() + R_;
    Mx K = P_ * C_.transpose() * S.inverse();

    x_ = x_ + K * innovation;
    Mx I = Mx::Identity(x_.size(), x_.size());
    P_ = (I - K * C_) * P_;
}
