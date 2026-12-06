#include "lqr.hpp"

#include <algorithm>
#include <stdexcept>


Mx solveDARE(const Mx& A, const Mx& B, const Mx& Q, const Mx& R) {
    Mx P = Q;
    for (int i{0}; i<100000; ++i) {
        Mx S = R + B.transpose() * P * B;
        Mx P_next = Q + A.transpose() * P * A
                  - A.transpose() * P * B * S.inverse() * B.transpose() * P * A;

        double change = (P_next - P).norm();
        P = P_next;
        if (change < 1e-10 * std::max(1.0, P.norm())) {
            return P;
        }
    }
    throw std::runtime_error("solveDARE: la ricorsione di Riccati non converge");
}

Mx lqrGain(const Mx& A, const Mx& B, const Mx& Q, const Mx& R) {
    Mx P = solveDARE(A, B, Q, R);
    Mx S = R + B.transpose() * P * B;
    return S.inverse() * B.transpose() * P * A;
}
