#include <cmath>
#include <iostream>
#include <random>

#include <Eigen/Dense>

#include "check.hpp"
#include "integrator.hpp"
#include "kalman_filter.hpp"
#include "model.hpp"

int main() {
    const double Ts = 0.05;
    const double sigma_y = 0.05;

    MassSpringDamper msd(1.0, 4.0, 0.5);
    Linearization d = discretize(msd.linearize(Vx::Zero(2), Vx::Zero(1)), Ts);

    Mx C(1, 2);
    C << 1.0, 0.0;
    Mx Qn = Mx::Identity(2, 2) * 1e-6;
    Mx Rn(1, 1);
    Rn << sigma_y*sigma_y;
    KalmanFilter kf(d.A, d.B, C, Qn, Rn, Vx::Zero(2), Mx::Identity(2, 2));

    std::mt19937 gen(1);
    std::normal_distribution<double> noise(0.0, sigma_y);

    Vx x(2);
    x << 1.0, 0.0;
    double err_meas = 0.0, err_pos = 0.0, err_vel = 0.0;
    int count = 0;

    for (int k{0}; k<400; ++k) {
        Vx u(1);
        u << 2.0 * std::sin(0.5 * k * Ts);

        Vx y = C * x;
        y(0) += noise(gen);
        kf.update(y);

        if (k >= 40) {
            Vx e = kf.getState() - x;
            err_meas += (y(0) - x(0)) * (y(0) - x(0));
            err_pos += e(0) * e(0);
            err_vel += e(1) * e(1);
            ++count;
        }

        x = d.A * x + d.B * u;
        kf.predict(u);
    }

    double rms_meas = std::sqrt(err_meas / count);
    double rms_pos = std::sqrt(err_pos / count);
    double rms_vel = std::sqrt(err_vel / count);
    std::cout << "RMS misura: " << rms_meas << "  RMS stima posizione: " << rms_pos
              << "  RMS stima velocità: " << rms_vel << "\n";

    CHECK(rms_pos < 0.5 * rms_meas);
    CHECK(rms_vel < 0.05);

    return 0;
}
