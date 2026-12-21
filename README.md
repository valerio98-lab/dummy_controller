# MPC_cpp

A learning project: model predictive control and state estimation written from scratch in C++.
It starts from a mass-spring-damper (linear MPC + Kalman filter) and moves to a tricycle simulated
in MuJoCo, controlled with an MPC on the dynamic bicycle model and estimated with an EKF.

## Build and run

Requirements: CMake ≥ 3.20, a C++20 compiler, [Eigen](https://eigen.tuxfamily.org) (`brew install eigen`).
For the tricycle simulation also MuJoCo and GLFW (optional: without them everything else still builds):

```sh
brew install --cask mujoco    # installs /Applications/MuJoCo.app
brew install glfw
```

```sh
cmake -S . -B build              # configure (first time, or after editing a CMakeLists.txt)
cmake --build build              # build
ctest --test-dir build           # run the tests (add --output-on-failure to see their output)

./build/sim                      # mass-spring-damper: MPC + Kalman filter, writes results.csv
./build/tricycle_sim             # tricycle in MuJoCo, 3D window
./build/tricycle_sim --headless  # same, 60 s without window, writes tricycle.csv
```

In the MuJoCo window: green = path, red = trajectory predicted by the MPC, blue = EKF estimate,
yellow = GPS measurement. Keys: `C` switches camera, `SPACE` pushes the tricycle sideways,
mouse wheel zooms, `ESC` quits.

To plot a CSV (needs `pip install matplotlib numpy`):

```sh
python3 scripts/plot.py results.csv
```

## Project layout

```
include/                  headers
  model.hpp                 abstract Model (dynamics, numeric linearize), MassSpringDamper, discretize()
  integrator.hpp            Euler / RK4 integrator (zero-order hold on u)
  lqr.hpp                   discrete Riccati equation (DARE) and LQR gain
  mpc.hpp                   condensed linear/affine MPC with input limits (FISTA)
  kalman_filter.hpp         KalmanFilter and ExtendedKalmanFilter
  bicycle.hpp               dynamic bicycle model (linear tires)
  path.hpp                  figure-eight path with heading and curvature
  tricycle_controller.hpp   EKF + MPC for the tricycle (no MuJoCo inside)
src/                      implementations
  main.cpp                  mass-spring-damper closed loop
  tricycle_sim.cpp          MuJoCo simulation + viewer
models/tricycle.xml       MuJoCo model of the tricycle
tests/                    one executable per test, run through CTest
scripts/plot.py           plots a CSV (first column = time)
```

## Roadmap

### Done

- [x] Project setup: CMake, Eigen, CTest
- [x] Abstract `Model` interface and `MassSpringDamper` dynamics
- [x] Euler and RK4 integrator
- [x] Integrator test against the analytic solution (accuracy + order of convergence)

### TODO

- [x] **Finalize MPC**
  - [x] `linearize(x, u)` in the model, with a test checking `dynamics(x, u) == A x + B u`
  - [x] Discretization (A, B) → (A_d, B_d) via the matrix exponential, tested against RK4
  - [x] LQR: solve the discrete algebraic Riccati equation (DARE)
  - [x] Unconstrained MPC: build Φ, Γ, H and solve H U = −f
  - [x] Test: unconstrained MPC with P = DARE solution must match LQR
  - [x] Input constraints with accelerated projected gradient (FISTA)
  - [ ] Input constraints with OSQP, to compare with FISTA
  - [x] Write the simulation to CSV and plot it
- [x] **Build the KF filter**
  - [x] Noisy position measurements, estimate position and velocity
  - [x] Test: the estimate beats the raw measurement and recovers the unmeasured velocity
  - [ ] Test: the estimation error is consistent with the covariance (NEES)
- [x] **Update the MPC to receive the state estimation**
  - [x] Closed loop: plant → noisy measurement → KF → MPC → plant
- [x] **Change the dynamic model for a non-linear one**
  - [x] Tricycle with the dynamic bicycle model, reusing the `Model` interface
  - [x] Tire stiffness, mass and inertia identified from the MuJoCo model
  - [x] MPC linearized around the current estimate (affine model), following a figure-eight
  - [x] MuJoCo as simulator, with a 3D viewer that shows path, MPC prediction and estimate
  - [ ] MPC linearized along the predicted trajectory (time-varying), instead of one point
- [x] **Build the EKF filter**
  - [x] Jacobians from `linearize`, prediction with the nonlinear model
  - [x] Test: closed loop with a wrong plant model and noisy GPS, gyro and wheel speed
- [ ] **Build the SLAM problem**
  - [ ] 2D robot with landmark observations (EKF-SLAM)
  - [ ] Growing state vector, data association, visualization
