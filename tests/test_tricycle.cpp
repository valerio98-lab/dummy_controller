#include <cmath>
#include <iostream>
#include <random>

#include <Eigen/Dense>

#include "bicycle.hpp"
#include "check.hpp"
#include "integrator.hpp"
#include "path.hpp"
#include "tricycle_controller.hpp"

int main() {
    const double A = 10.0;
    Path path(A, 2000);
    double kappa_max = 0.0;
    for (int i{0}; i<path.size(); ++i) {
        kappa_max = std::max(kappa_max, std::abs(path.getCurvature(i)));
    }
    std::cout << "percorso: lunghezza " << path.getLength() << " m, curvatura massima " << kappa_max
              << " (attesa circa " << 3.0/A << ")\n";
    CHECK(std::abs(kappa_max - 3.0/A) < 0.01);

    DynamicBicycle model(23.5, 3.5, 0.511, 0.489, 3500.0, 5000.0);
    Vx x(6);
    x << 0.0, 0.0, 0.0, 2.0, 0.0, 0.0;
    Vx u(2);
    u << 0.0, 0.0;
    Vx xdot = model.dynamics(x, u);
    CHECK(std::abs(xdot(0) - 2.0) < 1e-12);
    CHECK(xdot.tail(5).norm() < 1e-12);
    u << 0.0, 0.1;
    CHECK(model.dynamics(x, u)(5) > 0.0);

    DynamicBicycle plant(26.0, 4.0, 0.511, 0.489, 4500.0, 6000.0);
    const double v_ref = 2.0;
    const double Ts = 0.05;
    const double dt = 0.002;
    const int substeps = static_cast<int>(std::round(Ts / dt));

    Vx x_true(6);
    x_true << path.getX(0), path.getY(0), path.getPsi(0), v_ref, 0.0, 0.0;
    TricycleController controller(model, path, v_ref, Ts, x_true);
    Integrator integrator("rk4", dt);

    std::mt19937 gen(3);
    std::normal_distribution<double> gauss(0.0, 1.0);
    const double sigma[4] = {0.05, 0.05, 0.02, 0.01};
    Mx C = TricycleController::measurementMatrix();

    double err_track = 0.0, err_psi = 0.0, err_vy = 0.0, err_speed = 0.0;
    int count = 0;
    const int steps = static_cast<int>(40.0 / Ts);
    for (int k{0}; k<steps; ++k) {
        Vx y = C * x_true;
        for (int i{0}; i<4; ++i) {
            y(i) += sigma[i] * gauss(gen);
        }

        Vx u_cmd = controller.step(y);

        if (k >= 40) {
            int idx = path.nearestIndex(x_true(0), x_true(1), controller.getPathIndex());
            double e = path.crossTrackError(x_true(0), x_true(1), idx);
            Vx x_hat = controller.getEstimate();
            err_track += e * e;
            err_psi += std::pow(wrapAngle(x_hat(2) - x_true(2)), 2);
            err_vy += std::pow(x_hat(4) - x_true(4), 2);
            err_speed += std::pow(x_true(3) - v_ref, 2);
            ++count;
        }

        for (int i{0}; i<substeps; ++i) {
            x_true = integrator.step(plant, x_true, u_cmd);
        }
    }

    double rms_track = std::sqrt(err_track / count);
    double rms_psi = std::sqrt(err_psi / count);
    double rms_vy = std::sqrt(err_vy / count);
    double rms_speed = std::sqrt(err_speed / count);
    std::cout << "RMS errore laterale: " << rms_track << " m\n"
              << "RMS errore velocità: " << rms_speed << " m/s\n"
              << "RMS stima yaw: " << rms_psi << " rad   RMS stima vy: " << rms_vy << " m/s\n";

    CHECK(rms_track < 0.10);
    CHECK(rms_speed < 0.10);
    CHECK(rms_psi < 0.03);
    CHECK(rms_vy < 0.03);

    return 0;
}
