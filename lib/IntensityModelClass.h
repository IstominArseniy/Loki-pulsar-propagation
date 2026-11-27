#include <vector>
#include <Eigen/Dense>
#include <memory>

#pragma once

#include "FullModelClass.h"
#include "TrajectoryClass.h"

using Eigen::Vector3d;

class IntensityModel{
    public:
    IntensityModel(FullModel& model, std::shared_ptr<Trajectory> trajectory_ptr, double phi);
    double get_I();
    double dtau (double l);
    double get_tau();

    private:
    double phi_;
    FullModel model_;
    std::shared_ptr<Trajectory> trajectory_ptr_;
};