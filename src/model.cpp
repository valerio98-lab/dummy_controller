#include "model.hpp"

#include <algorithm>
#include <cmath>
#include <unsupported/Eigen/MatrixFunctions>


Linearization Model::linearize(
    const Vx& state,
    const Vx& input
) const {
    Mx A(nx_, nx_);
    Mx B(nx_, nu_);

    for (int i{0}; i<nx_; ++i) {
        double h = 1e-6 * std::max(1.0, std::abs(state(i)));
        Vx x_plus = state;
        Vx x_minus = state;
        x_plus(i) += h;
        x_minus(i) -= h;
        A.col(i) = (dynamics(x_plus, input) - dynamics(x_minus, input)) / (2.0*h);
    }

    for (int i{0}; i<nu_; ++i) {
        double h = 1e-6 * std::max(1.0, std::abs(input(i)));
        Vx u_plus = input;
        Vx u_minus = input;
        u_plus(i) += h;
        u_minus(i) -= h;
        B.col(i) = (dynamics(state, u_plus) - dynamics(state, u_minus)) / (2.0*h);
    }

    return {A, B};
}


using M = MassSpringDamper;

M::MassSpringDamper(double m, double k, double b) :
    Model(2, 1), m_{m}, k_{k}, b_{b} {}

    Eigen::VectorXd M::dynamics(
        const Eigen::VectorXd& state,
        const Eigen::VectorXd& input
    ) const {
        double dx = state(1);
        double ddx = ((input(0) - b_*state(1) - k_*state(0))/m_);
        Eigen::VectorXd ddot(2);
        ddot << dx, ddx;
        return ddot;
    }

    Linearization M::linearize(
        const Eigen::VectorXd&,
        const Eigen::VectorXd&
    ) const {
        Mx A(2, 2);
        A << 0.0,      1.0,
             -k_/m_,  -b_/m_;
        Mx B(2, 1);
        B << 0.0,
             1.0/m_;
        return {A, B};
    }


Linearization discretize(const Linearization& continuous, double dt) {
    int nx = continuous.A.rows();
    int nu = continuous.B.cols();

    Mx big = Mx::Zero(nx + nu, nx + nu);
    big.topLeftCorner(nx, nx) = continuous.A * dt;
    big.topRightCorner(nx, nu) = continuous.B * dt;

    Mx big_exp = big.exp();

    return {big_exp.topLeftCorner(nx, nx), big_exp.topRightCorner(nx, nu)};
}
