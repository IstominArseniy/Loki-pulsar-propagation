#include <Eigen/Dense>

#include "FullModelClass.h"

#pragma once

using Eigen::Vector3d;

class FixedHeightEmissionModel{
    public:
    FixedHeightEmissionModel(int mode, double Rem, FullModel& model);

    private:
    double Rem_;
    int mode_;
    FullModel model_;

    public:
    std::pair<double, double> find_X_mode_emission_point(double phi0);
    std::shared_ptr<Trajectory> find_X_mode_trajectory(double phi0);
};