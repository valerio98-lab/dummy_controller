#include <cmath>
#include <iostream>
#include <string_view>

#include <Eigen/Dense>

#include "check.hpp"
#include "integrator.hpp"
#include "model.hpp"

namespace {

constexpr double m = 1.0;
constexpr double k = 4.0;
constexpr double T = 10.0;

double final_error(std::string_view type, double dt) {
    MassSpringDamper msd(m, k, 0.0);
    Integrator integ(type, dt);

    Eigen::VectorXd x(2);
    x << 1.0, 0.0;
    const Eigen::VectorXd u = Eigen::VectorXd::Zero(1);

    const int n_steps = static_cast<int>(std::round(T / dt));
    for (int i = 0; i < n_steps; ++i) {
        x = integ.step(msd, x, u);
    }

    const double w = std::sqrt(k / m);
    Eigen::VectorXd exact(2);
    exact << std::cos(w * T), -w * std::sin(w * T);

    return (x - exact).norm();
}

double convergence_ratio(std::string_view type, double dt) {
    const double e1 = final_error(type, dt);
    const double e2 = final_error(type, dt / 2.0);
    std::cout << type << ": err(dt=" << dt << ") = " << e1
              << ", err(dt/2) = " << e2 << ", rapporto = " << e1 / e2 << "\n";
    return e1 / e2;
}

}

int main() {
    const double err_rk4 = final_error("rk4", 0.01);
    std::cout << "rk4: errore finale con dt = 0.01: " << err_rk4 << "\n";
    CHECK(err_rk4 < 1e-6);

    const double r_euler = convergence_ratio("euler", 0.005);
    CHECK(r_euler > 1.8 && r_euler < 2.3);

    const double r_rk4 = convergence_ratio("rk4", 0.01);
    CHECK(r_rk4 > 14.0 && r_rk4 < 18.0);

    return 0;
}
