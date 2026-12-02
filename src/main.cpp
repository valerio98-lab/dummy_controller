#include <cmath>
#include <iostream>

#include <Eigen/Dense>

#include "integrator.hpp"
#include "model.hpp"

int main() {
    double T = 10.0;
    double dt = 0.002;
    const int N_sim = static_cast<int>(std::round(T/dt));
    const int print_every = static_cast<int>(std::round(1.0/dt));

    MassSpringDamper model(2.5, 1, 2);

    Eigen::VectorXd s(2);
    s << 0.0, 2.0;
    Eigen::VectorXd u(1);
    u << 2.0;

    Integrator integrator("rk4", dt);
    for (int i{0}; i<N_sim; ++i){
        if (i % print_every == 0)
            std::cout << s.transpose() << " Episode Time: " << (i * dt) << "\n";
        s = integrator.step(model, s, u);
    }
    std::cout << s.transpose() << " Episode Time: " << (N_sim * dt) << "\n";

    return 0;
}
