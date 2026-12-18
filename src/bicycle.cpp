#include "bicycle.hpp"

#include <algorithm>
#include <cmath>


using DB = DynamicBicycle;

DB::DynamicBicycle(double m, double Iz, double lf, double lr, double Cf, double Cr) :
    Model(6, 2), m_{m}, Iz_{Iz}, lf_{lf}, lr_{lr}, Cf_{Cf}, Cr_{Cr} {}

Eigen::VectorXd DB::dynamics(
    const Eigen::VectorXd& state,
    const Eigen::VectorXd& input
) const {
    double psi = state(2);
    double vx = state(3);
    double vy = state(4);
    double r = state(5);
    double a = input(0);
    double delta = input(1);

    double vx_safe = std::max(vx, 1.0);
    double alpha_f = delta - std::atan((vy + lf_*r) / vx_safe);
    double alpha_r = -std::atan((vy - lr_*r) / vx_safe);
    double Fyf = Cf_ * alpha_f;
    double Fyr = Cr_ * alpha_r;

    Eigen::VectorXd xdot(6);
    xdot(0) = vx*std::cos(psi) - vy*std::sin(psi);
    xdot(1) = vx*std::sin(psi) + vy*std::cos(psi);
    xdot(2) = r;
    xdot(3) = a - Fyf*std::sin(delta)/m_ + r*vy;
    xdot(4) = (Fyf*std::cos(delta) + Fyr)/m_ - r*vx;
    xdot(5) = (lf_*Fyf*std::cos(delta) - lr_*Fyr)/Iz_;
    return xdot;
}
