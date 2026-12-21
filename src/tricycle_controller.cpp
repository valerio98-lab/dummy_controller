#include "tricycle_controller.hpp"

#include <cmath>


using TC = TricycleController;


static const int    HORIZON = 20;
static const double Q_DIAG[6] = {20.0, 20.0, 10.0, 5.0, 0.0, 0.1};
static const double R_DIAG[2] = {0.1, 5.0};
static const double A_MAX = 3.0;
static const double DELTA_MAX = 0.45;

static const double Q_PROCESS[6] = {1e-4, 1e-4, 1e-4, 1e-2, 1e-2, 1e-2};
static const double SIGMA_MEAS[4] = {0.05, 0.05, 0.02, 0.01};


static Mx diagonal(const double* values, int n) {
    Mx D = Mx::Zero(n, n);
    for (int i{0}; i<n; ++i) {
        D(i, i) = values[i];
    }
    return D;
}

static Mx measurementNoise() {
    Mx R = Mx::Zero(4, 4);
    for (int i{0}; i<4; ++i) {
        R(i, i) = SIGMA_MEAS[i] * SIGMA_MEAS[i];
    }
    return R;
}

static Mx initialCovariance() {
    Vx p(6);
    p << 0.1, 0.1, 0.05, 0.1, 0.1, 0.1;
    return Mx(p.cwiseProduct(p).asDiagonal());
}

Mx TC::measurementMatrix() {
    Mx C = Mx::Zero(4, 6);
    C(0, 0) = 1.0;
    C(1, 1) = 1.0;
    C(2, 3) = 1.0;
    C(3, 5) = 1.0;
    return C;
}

TC::TricycleController(const DynamicBicycle& model, const Path& path,
                       double v_ref, double Ts, const Vx& x0) :
    model_{model}, path_{path}, v_ref_{v_ref}, Ts_{Ts},
    substeps_{static_cast<int>(std::ceil(Ts / 0.002))},
    integrator_{"rk4", Ts / substeps_},
    ekf_{model_, Ts, substeps_, measurementMatrix(), diagonal(Q_PROCESS, 6), measurementNoise(),
         x0, initialCovariance()},
    mpc_{diagonal(Q_DIAG, 6), diagonal(R_DIAG, 2), diagonal(Q_DIAG, 6), HORIZON},
    u_prev_{Vx::Zero(2)},
    x_hat_{x0},
    path_index_{path.nearestIndex(x0(0), x0(1), 0)}
    {
        Vx u_min(2);
        u_min << -A_MAX, -DELTA_MAX;
        Vx u_max(2);
        u_max << A_MAX, DELTA_MAX;
        mpc_.setInputLimits(u_min, u_max);
    }

Vx TC::step(const Vx& measurement) {
    ekf_.update(measurement);
    Vx x_hat = ekf_.getState();
    x_hat_ = x_hat;

    path_index_ = path_.nearestIndex(x_hat(0), x_hat(1), path_index_);

    int N = mpc_.getHorizon();
    double L = model_.getWheelbase();
    Vx X_ref(6*N);
    Vx U_ref(2*N);
    double psi_prev = x_hat(2);
    for (int k{0}; k<N; ++k) {
        int i = path_.advance(path_index_, v_ref_ * Ts_ * (k+1));
        double psi = psi_prev + wrapAngle(path_.getPsi(i) - psi_prev);
        psi_prev = psi;
        double kappa = path_.getCurvature(i);

        X_ref.segment(6*k, 6) << path_.getX(i), path_.getY(i), psi, v_ref_, 0.0, v_ref_ * kappa;
        U_ref.segment(2*k, 2) << 0.0, std::atan(L * kappa);
    }

    Linearization lin = discretize(model_.linearize(x_hat, u_prev_), Ts_);
    Vx x_next = x_hat;
    for (int i{0}; i<substeps_; ++i) {
        x_next = integrator_.step(model_, x_next, u_prev_);
    }
    Vx c = x_next - lin.A * x_hat - lin.B * u_prev_;
    mpc_.setModel(lin.A, lin.B, c);

    Vx u = mpc_.compute(x_hat, X_ref, U_ref);

    ekf_.predict(u);
    u_prev_ = u;
    return u;
}
