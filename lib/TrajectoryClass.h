#include <Eigen/Dense>

#include "FullModelClass.h"

#pragma once

using Eigen::Vector3d;

class Trajectory{ 
    public:
    virtual ~Trajectory() = default; // required for safe deletion
    virtual Vector3d r_vector (double l) = 0;
    virtual Vector3d k_vector (double l) = 0;   
    double id; // trajectory id for logging, can be profile phase
    double phi0_; // initial phase (sets "global" time point for the trajectory)
};

class TrajectoryX : public Trajectory{
    private:
    Vector3d r_em_;
    Vector3d k_em_;

    public:
    TrajectoryX() = default;
    TrajectoryX(Vector3d r_start, Vector3d k_start, double phi0);
    Vector3d r_vector (double l) override;
    Vector3d k_vector (double l) override;
};

class TrajectoryO : public Trajectory{
    private:
    Vector3d r_em_;
    Vector3d k_em_;
    FullModel model_;
    double l_refraction = 15; // approximate distance to the region of small refraction. Should be done in a better way in future.
    Vector3d r_linear;
    Vector3d k_linear;

    public:
    TrajectoryO(Vector3d r_start, Vector3d k_start, FullModel &model, double phi0);
    Vector3d r_vector (double l) override;
    Vector3d k_vector (double l) override;
};