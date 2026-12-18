#pragma once

#include "model.hpp"

class DynamicBicycle : public Model {
    private:
        double m_, Iz_, lf_, lr_, Cf_, Cr_;
    public:
        DynamicBicycle(double m, double Iz, double lf, double lr, double Cf, double Cr);

        Eigen::VectorXd dynamics (
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const override;

        const double& getMass() const {return m_;}
        const double& getInertia() const {return Iz_;}
        double getWheelbase() const {return lf_ + lr_;}
};
