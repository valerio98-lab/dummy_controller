#include <Eigen/Dense>

#include "check.hpp"

int main() {
    Eigen::Matrix2d A;
    A << 2.0, 1.0,
         1.0, 3.0;
    Eigen::Vector2d b(1.0, 2.0);

    Eigen::Vector2d y = A.ldlt().solve(b);

    CHECK((A * y - b).norm() < 1e-12);

    return 0;
}
