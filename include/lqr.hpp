#pragma once

#include "model.hpp"

Mx solveDARE(const Mx& A, const Mx& B, const Mx& Q, const Mx& R);

Mx lqrGain(const Mx& A, const Mx& B, const Mx& Q, const Mx& R);
