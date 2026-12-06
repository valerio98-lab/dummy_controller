#include <cmath>
#include <iostream>

#include <Eigen/Dense>

#include "check.hpp"
#include "integrator.hpp"
#include "model.hpp"

int main() {
    MassSpringDamper msd(2.5, 1.0, 2.0);

    Vx x(2);
    x << 0.3, -1.2;
    Vx u(1);
    u << 0.7;

    Linearization analytic = msd.linearize(x, u);
    Linearization numeric = msd.Model::linearize(x, u);
    std::cout << "differenza A: " << (analytic.A - numeric.A).norm()
              << "  differenza B: " << (analytic.B - numeric.B).norm() << "\n";
    CHECK((analytic.A - numeric.A).norm() < 1e-6);
    CHECK((analytic.B - numeric.B).norm() < 1e-6);

    for (int i{0}; i<10; ++i) {
        Vx xr = Vx::Random(2);
        Vx ur = Vx::Random(1);
        Vx diff = msd.dynamics(xr, ur) - (analytic.A * xr + analytic.B * ur);
        CHECK(diff.norm() < 1e-12);
    }

    const double Ts = 0.05;
    Linearization d = discretize(analytic, Ts);

    Integrator integ("rk4", Ts / 100.0);
    Vx x_rk4 = x;
    for (int i{0}; i<100; ++i) {
        x_rk4 = integ.step(msd, x_rk4, u);
    }
    Vx x_disc = d.A * x + d.B * u;
    std::cout << "discreto contro RK4: " << (x_disc - x_rk4).norm() << "\n";
    CHECK((x_disc - x_rk4).norm() < 1e-10);

    return 0;
}
