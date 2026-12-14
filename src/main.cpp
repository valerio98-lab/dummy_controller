#include <cmath>
#include <fstream>
#include <iostream>
#include <random>

#include <Eigen/Dense>

#include "integrator.hpp"
#include "kalman_filter.hpp"
#include "lqr.hpp"
#include "model.hpp"
#include "mpc.hpp"


int main() {
    const double dt = 0.002;
    const double Ts = 0.05;
    const double T = 15.0;
    const int substeps = static_cast<int>(std::round(Ts/dt));
    const int N_sim = static_cast<int>(std::round(T/Ts));

    MassSpringDamper model(1.0, 4.0, 0.5);
    Integrator integrator("rk4", dt);

    Linearization lin = discretize(model.linearize(Vx::Zero(2), Vx::Zero(1)), Ts);

    Mx Q(2, 2);
    Q << 100.0, 0.0,
         0.0,   1.0;
    Mx R(1, 1);
    R << 0.1;
    Mx P = solveDARE(lin.A, lin.B, Q, R);

    MPC mpc(Q, R, P, 20);
    mpc.setModel(lin.A, lin.B);
    Vx u_min(1);
    u_min << -6.0;
    Vx u_max(1);
    u_max << 6.0;
    mpc.setInputLimits(u_min, u_max);

    const double sigma_y = 0.02;
    Mx C(1, 2);
    C << 1.0, 0.0;
    Mx Qn(2, 2);
    Qn << 1e-6, 0.0,
          0.0,  1e-4;
    Mx Rn(1, 1);
    Rn << sigma_y*sigma_y;
    KalmanFilter kf(lin.A, lin.B, C, Qn, Rn, Vx::Zero(2), Mx::Identity(2, 2));

    std::mt19937 gen(42);
    std::normal_distribution<double> noise(0.0, sigma_y);

    Vx x(2);
    x << 0.0, 0.0;

    std::ofstream file("results.csv");
    file << "t,p,v,p_hat,v_hat,y,u,p_ref\n";

    for (int i{0}; i<N_sim; ++i) {
        double t = i * Ts;

        Vx x_ref(2);
        if (t < 5.0) {
            x_ref << 1.0, 0.0;
        }
        else if (t < 10.0) {
            x_ref << -0.5, 0.0;
        }
        else {
            x_ref << 0.0, 0.0;
        }

        Vx y = C * x;
        y(0) += noise(gen);

        kf.update(y);
        Vx x_hat = kf.getState();
        Vx u = mpc.compute(x_hat, x_ref);

        file << t << "," << x(0) << "," << x(1) << "," << x_hat(0) << "," << x_hat(1) << ","
             << y(0) << "," << u(0) << "," << x_ref(0) << "\n";

        if (i % 20 == 0) {
            std::cout << "t = " << t << "  p = " << x(0) << "  p_hat = " << x_hat(0)
                      << "  p_ref = " << x_ref(0) << "  u = " << u(0) << "\n";
        }

        for (int j{0}; j<substeps; ++j) {
            x = integrator.step(model, x, u);
        }
        kf.predict(u);
    }

    std::cout << "Fine: p = " << x(0) << " (riferimento 0). Dati salvati in results.csv\n";
    return 0;
}
