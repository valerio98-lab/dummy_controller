#define GL_SILENCE_DEPRECATION
#include <GLFW/glfw3.h>
#include <mujoco/mujoco.h>

#include <cmath>
#include <cstdio>
#include <fstream>
#include <iostream>
#include <random>
#include <string>

#include <Eigen/Dense>

#include "bicycle.hpp"
#include "path.hpp"
#include "tricycle_controller.hpp"


static const double A_PATH = 10.0;
static const double V_REF = 2.0;
static const double TS = 0.05;
static const double WHEEL_RADIUS = 0.15;
static const double SIGMA_MEAS[4] = {0.05, 0.05, 0.02, 0.01};
static const double PUSH_FORCE = 300.0;
static const double PUSH_DURATION = 0.3;

static bool overview_camera = false;
static bool push_requested = false;
static double camera_distance = 7.0;

static void keyboard(GLFWwindow* window, int key, int, int action, int) {
    if (action != GLFW_PRESS) {
        return;
    }
    if (key == GLFW_KEY_ESCAPE) {
        glfwSetWindowShouldClose(window, GLFW_TRUE);
    }
    else if (key == GLFW_KEY_C) {
        overview_camera = !overview_camera;
    }
    else if (key == GLFW_KEY_SPACE) {
        push_requested = true;
    }
}

static void scroll(GLFWwindow*, double, double yoffset) {
    camera_distance *= (1.0 - 0.1 * yoffset);
}

static Vx trueState(const mjData* d, int chassis) {
    double qw = d->qpos[3], qx = d->qpos[4], qy = d->qpos[5], qz = d->qpos[6];
    double psi = std::atan2(2.0*(qw*qz + qx*qy), 1.0 - 2.0*(qy*qy + qz*qz));

    double vX = d->qvel[0];
    double vY = d->qvel[1];
    Vx x(6);
    x << d->subtree_com[3*chassis], d->subtree_com[3*chassis + 1], psi,
         std::cos(psi)*vX + std::sin(psi)*vY,
        -std::sin(psi)*vX + std::cos(psi)*vY,
         d->qvel[5];
    return x;
}

static void setInitialState(const mjModel* m, mjData* d, const Path& path) {
    double psi = path.getPsi(0);
    d->qpos[0] = path.getX(0);
    d->qpos[1] = path.getY(0);
    d->qpos[3] = std::cos(psi / 2.0);
    d->qpos[6] = std::sin(psi / 2.0);
    d->qvel[0] = V_REF * std::cos(psi);
    d->qvel[1] = V_REF * std::sin(psi);

    const char* wheels[3] = {"front_wheel", "rear_left", "rear_right"};
    for (int i{0}; i<3; ++i) {
        int dof = m->jnt_dofadr[mj_name2id(m, mjOBJ_JOINT, wheels[i])];
        d->qvel[dof] = V_REF / WHEEL_RADIUS;
    }
    mj_forward(m, d);
}

static void applyCommand(const mjModel* m, mjData* d, const Vx& u, double mass) {
    double torque = mass * u(0) * WHEEL_RADIUS / 2.0;
    d->ctrl[mj_name2id(m, mjOBJ_ACTUATOR, "drive_left")] = torque;
    d->ctrl[mj_name2id(m, mjOBJ_ACTUATOR, "drive_right")] = torque;
    d->ctrl[mj_name2id(m, mjOBJ_ACTUATOR, "steer")] = u(1);
}

static void addSphere(mjvScene* scn, double x, double y, double z, double radius,
                      float r, float g, float b) {
    if (scn->ngeom >= scn->maxgeom) {
        return;
    }
    mjtNum size[3] = {radius, radius, radius};
    mjtNum pos[3] = {x, y, z};
    float rgba[4] = {r, g, b, 1.0f};
    mjv_initGeom(&scn->geoms[scn->ngeom], mjGEOM_SPHERE, size, pos, nullptr, rgba);
    scn->ngeom++;
}


int main(int argc, char** argv) {
    bool headless = (argc > 1 && std::string(argv[1]) == "--headless");

    char error[1000] = "";
    mjModel* m = mj_loadXML(MODELS_DIR "/tricycle.xml", nullptr, error, 1000);
    if (!m) {
        std::cerr << "Errore nel caricare il modello: " << error << "\n";
        return 1;
    }
    mjData* d = mj_makeData(m);
    int chassis = mj_name2id(m, mjOBJ_BODY, "chassis");
    double mass = m->body_subtreemass[chassis];

    Path path(A_PATH, 2000);
    setInitialState(m, d, path);

    DynamicBicycle model(23.5, 3.5, 0.511, 0.489, 3500.0, 5000.0);
    TricycleController controller(model, path, V_REF, TS, trueState(d, chassis));

    Mx C = TricycleController::measurementMatrix();
    std::mt19937 gen(7);
    std::normal_distribution<double> gauss(0.0, 1.0);

    const int steps_per_control = static_cast<int>(std::round(TS / m->opt.timestep));
    int step_count = 0;
    double push_end = -1.0;
    bool auto_push_done = false;
    Vx y = Vx::Zero(4);
    Vx u = Vx::Zero(2);

    std::ofstream file;
    double err_track = 0.0;
    int n_track = 0;
    if (headless) {
        file.open("tricycle.csv");
        file << "t,X,Y,psi,vx,vy,r,X_hat,Y_hat,psi_hat,vx_hat,vy_hat,r_hat,a,delta,cross_track\n";
    }

    GLFWwindow* window = nullptr;
    mjvCamera cam;
    mjvOption opt;
    mjvPerturb pert;
    mjvScene scn;
    mjrContext con;
    if (!headless) {
        if (!glfwInit()) {
            std::cerr << "Impossibile inizializzare GLFW\n";
            return 1;
        }
        window = glfwCreateWindow(1280, 800, "Triciclo - MPC + EKF", nullptr, nullptr);
        if (!window) {
            std::cerr << "Impossibile creare la finestra\n";
            return 1;
        }
        glfwMakeContextCurrent(window);
        glfwSwapInterval(1);
        glfwSetKeyCallback(window, keyboard);
        glfwSetScrollCallback(window, scroll);

        mjv_defaultCamera(&cam);
        mjv_defaultOption(&opt);
        mjv_defaultPerturb(&pert);
        mjv_defaultScene(&scn);
        mjr_defaultContext(&con);
        mjv_makeScene(m, &scn, 3000);
        mjr_makeContext(m, &con, mjFONTSCALE_150);
    }

    const double t_end = headless ? 60.0 : 1e9;
    const double wall_start = headless ? 0.0 : glfwGetTime();

    while (d->time < t_end) {
        if (!headless && glfwWindowShouldClose(window)) {
            break;
        }

        double target_time = d->time + TS;
        if (!headless) {
            target_time = glfwGetTime() - wall_start;
            if (target_time - d->time > 0.2) {
                target_time = d->time + 0.2;
            }
        }

        while (d->time < target_time) {
            if (step_count % steps_per_control == 0) {
                Vx x_true = trueState(d, chassis);
                y = C * x_true;
                for (int i{0}; i<4; ++i) {
                    y(i) += SIGMA_MEAS[i] * gauss(gen);
                }
                u = controller.step(y);
                applyCommand(m, d, u, mass);

                if (headless) {
                    int idx = path.nearestIndex(x_true(0), x_true(1), controller.getPathIndex());
                    double e = path.crossTrackError(x_true(0), x_true(1), idx);
                    const Vx& x_hat = controller.getEstimate();
                    file << d->time;
                    for (int i{0}; i<6; ++i) file << "," << x_true(i);
                    for (int i{0}; i<6; ++i) file << "," << x_hat(i);
                    file << "," << u(0) << "," << u(1) << "," << e << "\n";
                    if (d->time > 2.0) {
                        err_track += e * e;
                        ++n_track;
                    }
                }
            }

            if (headless && !auto_push_done && d->time >= 20.0) {
                push_requested = true;
                auto_push_done = true;
            }
            if (push_requested) {
                push_end = d->time + PUSH_DURATION;
                push_requested = false;
            }
            double psi = std::atan2(2.0*(d->qpos[3]*d->qpos[6] + d->qpos[4]*d->qpos[5]),
                                    1.0 - 2.0*(d->qpos[5]*d->qpos[5] + d->qpos[6]*d->qpos[6]));
            double force = (d->time < push_end) ? PUSH_FORCE : 0.0;
            d->xfrc_applied[6*chassis + 0] = -std::sin(psi) * force;
            d->xfrc_applied[6*chassis + 1] =  std::cos(psi) * force;

            mj_step(m, d);
            ++step_count;
        }

        if (headless) {
            continue;
        }

        if (overview_camera) {
            cam.type = mjCAMERA_FREE;
            cam.lookat[0] = 0.0;
            cam.lookat[1] = 0.0;
            cam.lookat[2] = 0.0;
            cam.distance = 3.0 * A_PATH;
            cam.elevation = -70.0;
            cam.azimuth = 90.0;
        }
        else {
            cam.type = mjCAMERA_TRACKING;
            cam.trackbodyid = chassis;
            cam.distance = camera_distance;
            cam.elevation = -30.0;
            cam.azimuth = 225.0;
        }

        mjrRect viewport = {0, 0, 0, 0};
        glfwGetFramebufferSize(window, &viewport.width, &viewport.height);
        mjv_updateScene(m, d, &opt, &pert, &cam, mjCAT_ALL, &scn);

        for (int i{0}; i<path.size(); i+=10) {
            addSphere(&scn, path.getX(i), path.getY(i), 0.01, 0.04, 0.2f, 0.8f, 0.2f);
        }
        const Vx& X_pred = controller.getPredictedStates();
        for (int k{0}; k<controller.getHorizon(); ++k) {
            addSphere(&scn, X_pred(6*k), X_pred(6*k + 1), 0.05, 0.06, 0.9f, 0.1f, 0.1f);
        }
        const Vx& x_hat = controller.getEstimate();
        addSphere(&scn, x_hat(0), x_hat(1), 0.6, 0.08, 0.1f, 0.3f, 1.0f);
        addSphere(&scn, y(0), y(1), 0.6, 0.05, 1.0f, 0.9f, 0.1f);

        mjr_render(viewport, &scn, &con);

        Vx x_true = trueState(d, chassis);
        int idx = path.nearestIndex(x_true(0), x_true(1), controller.getPathIndex());
        char labels[200];
        char values[200];
        std::snprintf(labels, sizeof(labels), "tempo\nvelocita\nerrore laterale\nsterzo\ncamera (C)\nspinta (SPAZIO)");
        std::snprintf(values, sizeof(values), "%.1f s\n%.2f m/s\n%.3f m\n%.2f rad\n%s\n%s",
                      d->time, x_true(3), path.crossTrackError(x_true(0), x_true(1), idx), u(1),
                      overview_camera ? "dall'alto" : "segue", (d->time < push_end) ? "IN CORSO" : "-");
        mjr_overlay(mjFONT_NORMAL, mjGRID_TOPLEFT, viewport, labels, values, &con);

        glfwSwapBuffers(window);
        glfwPollEvents();
    }

    if (headless) {
        std::cout << "Simulati " << d->time << " s. RMS errore laterale: "
                  << std::sqrt(err_track / n_track) << " m. Dati in tricycle.csv\n";
    }
    else {
        mjv_freeScene(&scn);
        mjr_freeContext(&con);
        glfwTerminate();
    }
    mj_deleteData(d);
    mj_deleteModel(m);
    return 0;
}
