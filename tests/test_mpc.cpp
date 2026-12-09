#include <cmath>
#include <iostream>

#include <Eigen/Dense>

#include "check.hpp"
#include "lqr.hpp"
#include "model.hpp"
#include "mpc.hpp"

int main() {
    MassSpringDamper msd(1.0, 4.0, 0.5);
    Linearization d = discretize(msd.linearize(Vx::Zero(2), Vx::Zero(1)), 0.05);

    Mx Q(2, 2);
    Q << 100.0, 0.0,
         0.0,   1.0;
    Mx R(1, 1);
    R << 0.1;
    Mx P = solveDARE(d.A, d.B, Q, R);
    Mx K = lqrGain(d.A, d.B, Q, R);

    MPC mpc(Q, R, P, 15);
    mpc.setModel(d.A, d.B);
    for (int i{0}; i<10; ++i) {
        Vx x0 = Vx::Random(2);
        Vx u_mpc = mpc.compute(x0, Vx::Zero(2));
        Vx u_lqr = -K * x0;
        CHECK((u_mpc - u_lqr).norm() < 1e-8);
    }
    std::cout << "MPC senza vincoli == LQR: ok\n";

    MPC mpc_box(Q, R, P, 15);
    mpc_box.setModel(d.A, d.B);
    Vx u_min(1);
    u_min << -1.0;
    Vx u_max(1);
    u_max << 1.0;
    mpc_box.setInputLimits(u_min, u_max);

    Vx x_far(2);
    x_far << 5.0, 0.0;
    Vx u0 = mpc_box.compute(x_far, Vx::Zero(2));
    const Vx& U = mpc_box.getPredictedInputs();
    std::cout << "primo ingresso con vincoli: " << u0(0) << "\n";
    CHECK(U.maxCoeff() <= 1.0 + 1e-12);
    CHECK(U.minCoeff() >= -1.0 - 1e-12);
    CHECK(std::abs(u0(0) + 1.0) < 1e-9);

    Vx x_ref(2);
    x_ref << 0.2, 0.0;
    Vx x = Vx::Zero(2);
    for (int k{0}; k<200; ++k) {
        Vx u = mpc_box.compute(x, x_ref);
        x = d.A * x + d.B * u;
    }
    std::cout << "anello chiuso, errore finale: " << (x - x_ref).norm() << "\n";
    CHECK((x - x_ref).norm() < 1e-6);

    Vx c = d.B * 0.5;
    MPC mpc_affine(Q, R, P, 15);
    mpc_affine.setModel(d.A, d.B, c);
    x = Vx::Zero(2);
    for (int k{0}; k<200; ++k) {
        Vx u = mpc_affine.compute(x, x_ref);
        x = d.A * x + d.B * u + c;
    }
    std::cout << "modello affine, errore finale: " << (x - x_ref).norm() << "\n";
    CHECK((x - x_ref).norm() < 1e-6);

    return 0;
}
