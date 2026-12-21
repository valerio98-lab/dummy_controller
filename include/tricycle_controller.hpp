#pragma once

#include "bicycle.hpp"
#include "integrator.hpp"
#include "kalman_filter.hpp"
#include "mpc.hpp"
#include "path.hpp"

class TricycleController {
    public:
        TricycleController(const DynamicBicycle& model, const Path& path,
                           double v_ref, double Ts, const Vx& x0);

        Vx step(const Vx& measurement);

        const Vx& getEstimate() const {return x_hat_;}
        const Vx& getPredictedStates() const {return mpc_.getPredictedStates();}
        int getPathIndex() const {return path_index_;}
        int getHorizon() const {return mpc_.getHorizon();}

        static Mx measurementMatrix();

    private:
        DynamicBicycle model_;
        const Path& path_;
        double v_ref_, Ts_;
        int substeps_;
        Integrator integrator_;
        ExtendedKalmanFilter ekf_;
        MPC mpc_;
        Vx u_prev_;
        Vx x_hat_;
        int path_index_;
};
