#include "integrator.hpp"
#include <stdexcept>

using I = Integrator;


I::Integrator(std::string_view type, double dt) : 
    dt_{dt}
    {
        if (type=="rk4") {
            type_ = static_cast<int>(int_type::rk4);
        }
        else if (type=="euler") {
            type_ = static_cast<int>(int_type::euler);
        }
        else {
            throw std::invalid_argument("Choose an integrator between 'rk4' and 'euler' ");
        }
    }
       
    Eigen::VectorXd I::rk4_step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const {
            double integration_step = (dt_/2.0);
            Eigen::VectorXd k1 = dynamic_model.dynamics(state, input);
            Eigen::VectorXd k2 = dynamic_model.dynamics(state+integration_step*k1, input);
            Eigen::VectorXd k3 = dynamic_model.dynamics(state + integration_step*k2, input);
            Eigen::VectorXd k4 = dynamic_model.dynamics(state + dt_*k3, input);
            return state + (k1 + 2*k2 + 2*k3 + k4)*(dt_/6.0);
        }

        Eigen::VectorXd I::euler_step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const {
            return state + dt_ * dynamic_model.dynamics(state, input);
        }

        Eigen::VectorXd I::step(
            const Model& dynamic_model,
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const {
            if (type_==static_cast<int>(I::int_type::rk4)) {
                return rk4_step(dynamic_model, state, input);
            }
            else if(type_==static_cast<int>(I::int_type::euler)){
                return euler_step(dynamic_model, state, input);
            }
            throw std::logic_error("Integrator::step: tipo di integratore sconosciuto");
        }
