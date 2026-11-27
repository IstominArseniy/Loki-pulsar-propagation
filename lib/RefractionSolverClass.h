#include "FullModelClass.h"

#include <Eigen/Dense>

#pragma once

using Eigen::Vector3d;

class RefractionSolver{
    private:
    FullModel model_;
    

    public:
    RefractionSolver(FullModel &model);

    std::pair<Vector3d, Vector3d> find_rk(Vector3d r0, Vector3d k0, double l0, double l);

    private:

    void RHS(const std::vector<double>& f, std::vector<double>& dfdl, double l, Vector3d vM);

    Vector3d dr_derivative(Vector3d vR, Vector3d vK, Vector3d vM);

    Vector3d dk_derivative(Vector3d vR, Vector3d vK, Vector3d vM);
};