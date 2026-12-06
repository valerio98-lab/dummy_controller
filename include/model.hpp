#pragma once

#include <Eigen/Dense>

using Vx = Eigen::VectorXd;
using Mx = Eigen::MatrixXd;

struct Linearization {
    Eigen::MatrixXd A;
    Eigen::MatrixXd B;
};

class Model {
    public:
        Model(int nx, int nu) : nx_{nx}, nu_{nu}, index_{++count} {}
        virtual ~Model() = default;

        virtual Eigen::VectorXd dynamics (
            const Vx& state,
            const Vx& input
        ) const = 0;

        virtual Linearization linearize (
            const Vx& state,
            const Vx& input
        ) const;

        const int& getIndex() const {return index_;}
        int nx() const {return nx_;}
        int nu() const {return nu_;}

    private:
        int nx_, nu_, index_;
        inline static int count;
};

class MassSpringDamper : public Model {
    private:
        double m_, k_, b_;
    public:
        MassSpringDamper(double m, double k, double b);

        Eigen::VectorXd dynamics (
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const override;

        Linearization linearize (
            const Eigen::VectorXd& state,
            const Eigen::VectorXd& input
        ) const override;

        //getter
        const double& getMass() const {return m_;}
        const double& getDamping() const {return b_;}
        const double& getStiffness() const {return k_;}
};

Linearization discretize(const Linearization& continuous, double dt);
