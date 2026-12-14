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
