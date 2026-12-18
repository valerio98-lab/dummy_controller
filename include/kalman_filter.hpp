#pragma once

#include "integrator.hpp"
#include "model.hpp"

class KalmanFilter {
    public:
        KalmanFilter(
            const Mx& A, const Mx& B, const Mx& C,
            const Mx& Q, const Mx& R,
            const Vx& x0, const Mx& P0
        );

        void predict(const Vx& input);
        void update(const Vx& measurement);

        const Vx& getState() const {return x_;}
        const Mx& getCovariance() const {return P_;}

    private:
        Mx A_, B_, C_, Q_, R_;
        Vx x_;
        Mx P_;
};

class ExtendedKalmanFilter {
    public:
        ExtendedKalmanFilter(
            const Model& model, double dt, int substeps,
            const Mx& C, const Mx& Q, const Mx& R,
            const Vx& x0, const Mx& P0
        );

        void predict(const Vx& input);
        void update(const Vx& measurement);

        const Vx& getState() const {return x_;}
        const Mx& getCovariance() const {return P_;}

    private:
        const Model& model_;
        double dt_;
        int substeps_;
        Integrator integrator_;
        Mx C_, Q_, R_;
        Vx x_;
        Mx P_;
};
