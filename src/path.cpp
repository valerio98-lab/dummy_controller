#include "path.hpp"

#include <cmath>
#include <numbers>
#include <stdexcept>


double wrapAngle(double angle) {
    return std::atan2(std::sin(angle), std::cos(angle));
}


Path::Path(double A, int samples) {
    if (samples < 10) {
        throw std::invalid_argument("Path: servono almeno 10 campioni");
    }

    const int dense = 50 * samples;
    std::vector<double> px(dense + 1), py(dense + 1), length(dense + 1);
    for (int i{0}; i<=dense; ++i) {
        double t = std::numbers::pi / 2.0 + 2.0 * std::numbers::pi * i / dense;
        double den = 1.0 + std::sin(t) * std::sin(t);
        px[i] = A * std::cos(t) / den;
        py[i] = A * std::sin(t) * std::cos(t) / den;
        length[i] = (i == 0) ? 0.0 : length[i-1] + std::hypot(px[i] - px[i-1], py[i] - py[i-1]);
    }

    ds_ = length[dense] / samples;
    x_.resize(samples);
    y_.resize(samples);
    int j{0};
    for (int k{0}; k<samples; ++k) {
        double target = k * ds_;
        while (length[j+1] < target) {
            ++j;
        }
        double w = (target - length[j]) / (length[j+1] - length[j]);
        x_[k] = px[j] + w * (px[j+1] - px[j]);
        y_[k] = py[j] + w * (py[j+1] - py[j]);
    }

    psi_.resize(samples);
    kappa_.resize(samples);
    for (int k{0}; k<samples; ++k) {
        int prev = wrapIndex(k - 1);
        int next = wrapIndex(k + 1);
        psi_[k] = std::atan2(y_[next] - y_[prev], x_[next] - x_[prev]);
    }
    for (int k{0}; k<samples; ++k) {
        int prev = wrapIndex(k - 1);
        int next = wrapIndex(k + 1);
        kappa_[k] = wrapAngle(psi_[next] - psi_[prev]) / (2.0 * ds_);
    }
}

int Path::wrapIndex(int i) const {
    int n = size();
    return ((i % n) + n) % n;
}

int Path::nearestIndex(double x, double y, int hint) const {
    int back = static_cast<int>(1.0 / ds_);
    int ahead = static_cast<int>(3.0 / ds_);

    int best = hint;
    double best_dist = 1e18;
    for (int k{-back}; k<=ahead; ++k) {
        int i = wrapIndex(hint + k);
        double dist = (x_[i] - x)*(x_[i] - x) + (y_[i] - y)*(y_[i] - y);
        if (dist < best_dist) {
            best_dist = dist;
            best = i;
        }
    }
    return best;
}

int Path::advance(int index, double distance) const {
    return wrapIndex(index + static_cast<int>(std::round(distance / ds_)));
}

double Path::crossTrackError(double x, double y, int index) const {
    double dx = x - x_[index];
    double dy = y - y_[index];
    return -std::sin(psi_[index]) * dx + std::cos(psi_[index]) * dy;
}
