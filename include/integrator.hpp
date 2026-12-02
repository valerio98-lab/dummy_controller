#pragma once

#include <Eigen/Dense>
#include "model.hpp"
#include <string_view>


class Integrator {
    public: 
        Integrator(std::string_view type, double dt);
        ~Integrator() = default;
    
        Eigen::VectorXd step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const;

    private:
        double dt_;
        int type_;
        enum class int_type : int {
            rk4,
            euler
        };
        Eigen::VectorXd rk4_step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const;
        Eigen::VectorXd euler_step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const;
};
