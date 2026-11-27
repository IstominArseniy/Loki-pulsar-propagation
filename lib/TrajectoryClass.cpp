#include <Eigen/Dense>

#include "TrajectoryClass.h"
#include "RefractionSolverClass.h"

using Eigen::Vector3d;





// ------------------------- trajectory for X mode --------------------------------------

TrajectoryX::TrajectoryX(Vector3d r_em, Vector3d k_em, double phi0){
    r_em_ = r_em;
    k_em_ = k_em;
    phi0_ = phi0;
};

Vector3d TrajectoryX::r_vector (double l) {
  return r_em_ + l * k_em_;
} 

Vector3d TrajectoryX::k_vector(double l){ 
  return k_em_;
}

// ------------------------- trajectory for O mode --------------------------------------

TrajectoryO::TrajectoryO(Vector3d r_em, Vector3d k_em, FullModel &model, double phi0){
    r_em_ = r_em;
    k_em_ = k_em;
    model_ = model;
    phi0_ = phi0;
    RefractionSolver refraction_solver(model_);
    std::pair<Vector3d, Vector3d> rk_linear_pair = refraction_solver.find_rk(r_em_, k_em_, 0, l_refraction);
    r_linear = rk_linear_pair.first;
    k_linear = rk_linear_pair.second;
};

Vector3d TrajectoryO::r_vector (double l) {
  if (l < l_refraction){
    RefractionSolver refraction_solver(model_);
    std::pair<Vector3d, Vector3d> rk_linear_pair = refraction_solver.find_rk(r_em_, k_em_, 0, l);
    return rk_linear_pair.first;
    // TODO: extremely slow, make interpolation instead
  }
  else{
    return r_linear + (l - l_refraction) * k_linear;
  }
} 

Vector3d TrajectoryO::k_vector(double l){ 
  if (l < l_refraction){
    RefractionSolver refraction_solver(model_);
    std::pair<Vector3d, Vector3d> rk_linear_pair = refraction_solver.find_rk(r_em_, k_em_, 0, l);
    return rk_linear_pair.second;
    // TODO: extremely slow, make interpolation instead
  }
  else{
    return k_linear;
  }
}

