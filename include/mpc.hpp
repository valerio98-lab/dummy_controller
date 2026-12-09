#pragma once

#include "model.hpp"

class MPC {
    public:
        MPC(const Mx& Q, const Mx& R, const Mx& P, int N);

        void setModel(const Mx& A, const Mx& B);
        void setModel(const Mx& A, const Mx& B, const Vx& c);

        void setInputLimits(const Vx& u_min, const Vx& u_max);

        Vx compute(const Vx& x0, const Vx& x_ref);

        Vx compute(const Vx& x0, const Vx& X_ref, const Vx& U_ref);

        const Vx& getPredictedStates() const {return X_;}
        const Vx& getPredictedInputs() const {return U_;}

        int getHorizon() const {return N_;}

    private:
        int N_, nx_, nu_;
        Mx Q_, R_, P_;
        Mx A_, B_;
        Vx c_;

        Mx Phi_, Gamma_, Qbar_, Rbar_, H_;
        Vx Lambda_;
        double L_;

        bool has_limits_;
        Vx U_min_, U_max_;

        Vx U_, X_;

        void build();
        Vx solveQP(const Vx& f) const;
};
