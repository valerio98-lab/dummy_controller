#pragma once

#include <vector>

double wrapAngle(double angle);

class Path {
    public:
        Path(double A, int samples);

        int nearestIndex(double x, double y, int hint) const;

        int advance(int index, double distance) const;

        double crossTrackError(double x, double y, int index) const;

        double getX(int i) const {return x_[i];}
        double getY(int i) const {return y_[i];}
        double getPsi(int i) const {return psi_[i];}
        double getCurvature(int i) const {return kappa_[i];}
        double getStep() const {return ds_;}
        double getLength() const {return ds_ * x_.size();}
        int size() const {return static_cast<int>(x_.size());}

    private:
        std::vector<double> x_, y_, psi_, kappa_;
        double ds_;

        int wrapIndex(int i) const;
};
