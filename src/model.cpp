#include "model.hpp"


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
