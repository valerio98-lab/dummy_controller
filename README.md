# MPC_cpp

A learning project: model predictive control and state estimation written from scratch in C++,
starting from a mass-spring-damper and moving towards nonlinear systems and SLAM.

## Build and run

Requirements: CMake ≥ 3.20, a C++20 compiler, [Eigen](https://eigen.tuxfamily.org) (`brew install eigen`).

```sh
cmake -S . -B build          # configure (first time, or after editing a CMakeLists.txt)
cmake --build build          # build
./build/sim                  # run the simulation
ctest --test-dir build       # run the tests (add --output-on-failure to see their output)
```

To plot a CSV written by the simulation (needs `pip install matplotlib numpy`):

```sh
python3 scripts/plot.py results.csv
```

## Project layout

```
include/            headers
  model.hpp           abstract Model + MassSpringDamper
  integrator.hpp      Euler / RK4 integrator (zero-order hold on u)
src/                implementations + main.cpp (simulation loop)
tests/              one executable per test, run through CTest
scripts/plot.py     plots a CSV (first column = time)
```

## Roadmap

### Done

- [x] Project setup: CMake, Eigen, CTest
- [x] Abstract `Model` interface and `MassSpringDamper` dynamics
- [x] Euler and RK4 integrator
- [x] Integrator test against the analytic solution (accuracy + order of convergence)

### TODO

- [ ] **Finalize MPC**
  - [ ] `linearize(x, u)` in the model, with a test checking `dynamics(x, u) == A x + B u`
  - [ ] Discretization (A, B) → (A_d, B_d) via the matrix exponential, tested against RK4
  - [ ] LQR: solve the discrete algebraic Riccati equation (DARE)
  - [ ] Unconstrained MPC: build Φ, Γ, H and solve H U = −f
  - [ ] Test: unconstrained MPC with P = DARE solution must match LQR
  - [ ] Input constraints (projected gradient first, then OSQP)
  - [ ] Write the simulation to CSV and plot it
- [ ] **Build the KF filter**
  - [ ] Noisy position measurements, estimate position and velocity
  - [ ] Test: the estimation error stays bounded and consistent with the covariance
- [ ] **Update the MPC to receive the state estimation**
  - [ ] Closed loop: plant → noisy measurement → KF → MPC → plant
- [ ] **Change the dynamic model for a non-linear one**
  - [ ] e.g. pendulum or cart-pole, reusing the `Model` interface
  - [ ] MPC linearized around the current state
- [ ] **Build the EKF filter**
  - [ ] Jacobians from `linearize`, tested on the nonlinear model
- [ ] **Build the SLAM problem**
  - [ ] 2D robot with landmark observations (EKF-SLAM)
  - [ ] Growing state vector, data association, visualization
