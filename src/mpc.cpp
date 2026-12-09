#include "mpc.hpp"

#include <cmath>
#include <stdexcept>
#include <vector>


MPC::MPC(const Mx& Q, const Mx& R, const Mx& P, int N) :
    N_{N}, nx_{static_cast<int>(Q.rows())}, nu_{static_cast<int>(R.rows())},
    Q_{Q}, R_{R}, P_{P}, L_{0.0}, has_limits_{false}
    {
        if (N_ < 1) {
            throw std::invalid_argument("MPC: l'orizzonte N deve essere almeno 1");
        }

        Qbar_ = Mx::Zero(N_*nx_, N_*nx_);
        Rbar_ = Mx::Zero(N_*nu_, N_*nu_);
        for (int k{0}; k<N_; ++k) {
            Qbar_.block(k*nx_, k*nx_, nx_, nx_) = (k == N_-1) ? P_ : Q_;
            Rbar_.block(k*nu_, k*nu_, nu_, nu_) = R_;
        }
    }

void MPC::setModel(const Mx& A, const Mx& B) {
    setModel(A, B, Vx::Zero(A.rows()));
}

void MPC::setModel(const Mx& A, const Mx& B, const Vx& c) {
    if (A.rows() != nx_ || B.rows() != nx_ || B.cols() != nu_ || c.size() != nx_) {
        throw std::invalid_argument("MPC::setModel: dimensioni di A, B, c non compatibili con Q e R");
    }
    A_ = A;
    B_ = B;
    c_ = c;
    build();
}

void MPC::setInputLimits(const Vx& u_min, const Vx& u_max) {
    if (u_min.size() != nu_ || u_max.size() != nu_) {
        throw std::invalid_argument("MPC::setInputLimits: i limiti devono avere nu elementi");
    }
    U_min_ = u_min.replicate(N_, 1);
    U_max_ = u_max.replicate(N_, 1);
    has_limits_ = true;
}

void MPC::build() {
    Phi_ = Mx::Zero(N_*nx_, nx_);
    Gamma_ = Mx::Zero(N_*nx_, N_*nu_);
    Lambda_ = Vx::Zero(N_*nx_);

    std::vector<Mx> AkB(N_);
    AkB[0] = B_;
    for (int k{1}; k<N_; ++k) {
        AkB[k] = A_ * AkB[k-1];
    }

    Mx A_power = Mx::Identity(nx_, nx_);
    Vx affine = Vx::Zero(nx_);
    for (int k{0}; k<N_; ++k) {
        A_power = A_ * A_power;
        affine = A_ * affine + c_;

        Phi_.block(k*nx_, 0, nx_, nx_) = A_power;
        Lambda_.segment(k*nx_, nx_) = affine;
        for (int j{0}; j<=k; ++j) {
            Gamma_.block(k*nx_, j*nu_, nx_, nu_) = AkB[k-j];
        }
    }

    H_ = 2.0 * (Gamma_.transpose() * Qbar_ * Gamma_ + Rbar_);
    L_ = Eigen::SelfAdjointEigenSolver<Mx>(H_).eigenvalues().maxCoeff();
}

Vx MPC::compute(const Vx& x0, const Vx& x_ref) {
    if (A_.size() == 0) {
        throw std::logic_error("MPC::compute: chiama setModel prima di compute");
    }
    Vx u_ref = B_.colPivHouseholderQr().solve(x_ref - A_*x_ref - c_);

    return compute(x0, x_ref.replicate(N_, 1), u_ref.replicate(N_, 1));
}

Vx MPC::compute(const Vx& x0, const Vx& X_ref, const Vx& U_ref) {
    if (A_.size() == 0) {
        throw std::logic_error("MPC::compute: chiama setModel prima di compute");
    }
    if (x0.size() != nx_ || X_ref.size() != N_*nx_ || U_ref.size() != N_*nu_) {
        throw std::invalid_argument("MPC::compute: dimensioni di x0, X_ref o U_ref sbagliate");
    }

    Vx f = 2.0 * Gamma_.transpose() * Qbar_ * (Phi_*x0 + Lambda_ - X_ref) - 2.0 * Rbar_ * U_ref;

    U_ = solveQP(f);
    X_ = Phi_*x0 + Gamma_*U_ + Lambda_;

    return U_.head(nu_);
}

Vx MPC::solveQP(const Vx& f) const {
    Vx U = H_.ldlt().solve(-f);
    if (!has_limits_) {
        return U;
    }

    U = U.cwiseMax(U_min_).cwiseMin(U_max_);
    Vx Y = U;
    double t = 1.0;
    for (int it{0}; it<5000; ++it) {
        Vx U_next = (Y - (H_*Y + f) / L_).cwiseMax(U_min_).cwiseMin(U_max_);
        double t_next = (1.0 + std::sqrt(1.0 + 4.0*t*t)) / 2.0;
        Y = U_next + ((t - 1.0) / t_next) * (U_next - U);

        double change = (U_next - U).norm();
        U = U_next;
        t = t_next;
        if (change < 1e-10 * (1.0 + U.norm())) {
            break;
        }
    }
    return U;
}
