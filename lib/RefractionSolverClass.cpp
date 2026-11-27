#include <boost/numeric/odeint.hpp>
#include <boost/numeric/odeint/external/eigen/eigen_algebra.hpp>
#include <vector>

# include "RefractionSolverClass.h"

using Eigen::Vector3d;
using namespace boost::numeric::odeint;

RefractionSolver::RefractionSolver(FullModel &model){
  model_ = model;
}

std::pair<Vector3d, Vector3d> RefractionSolver::find_rk(Vector3d r0, Vector3d k0, double l0, double l){
  std::vector<double> f_vec = {r0(0), r0(1), r0(2), k0(0), k0(1), k0(2)};
  //----------------------integration------------------
  double eps_abs = 1e-6, eps_rel = 1e-6, h_init = 1.0e-8;
  Vector3d vM; // TODO: initialize vM !!!;
  auto addaptive_stepper = make_controlled(eps_abs, eps_rel, runge_kutta_dopri5 < std::vector<double> >()); // make stepper for ODE integration
  auto ode_range = make_adaptive_time_range(addaptive_stepper, [this, vM](const std::vector<double>& f, std::vector<double>& dfdl, double l){this->RHS(f, dfdl, l, vM);}, f_vec, l0, l, h_init); // make range for integration
  auto it=ode_range.first;
  while(it != ode_range.second){
    it++;
  }
  //---------------------------------------------------
  Vector3d r, k;
  r << f_vec[0], f_vec[1], f_vec[2];
  k << f_vec[3], f_vec[4], f_vec[5];
  std::pair<Vector3d, Vector3d> rk_pair = {r, k};
  return rk_pair;
}

void RefractionSolver::RHS(const std::vector<double>& f, std::vector<double>& dfdl, double l, Vector3d vM){
  Vector3d vR, vK;
  vR << f[0], f[1], f[2];
  vK << f[3], f[4], f[5];
  Vector3d d_dr = dr_derivative(vR, vK, vM);
  Vector3d d_dk = dk_derivative(vR, vK, vM); 
  //r vector part
  dfdl[0] = d_dk(0);
  dfdl[1] = d_dk(1);
  dfdl[2] = d_dk(2);
  //k vector part
  dfdl[3] = -d_dr(0);
  dfdl[4] = -d_dr(1);
  dfdl[5] = -d_dr(2);
}

Vector3d RefractionSolver::dr_derivative(Vector3d vR, Vector3d vK, Vector3d vM){
  Vector3d dr_der, step_rx, step_ry, step_rz;
  double dl = 1e-6;
  step_rx << dl, 0, 0;
  step_ry << 0, dl, 0;
  step_rz << 0, 0, dl;
  dr_der(0) = (model_.k_div_n(vR + step_rx, vK, vM) - model_.k_div_n(vR - step_rx, vK, vM))/2/dl;
  dr_der(1) = (model_.k_div_n(vR + step_ry, vK, vM) - model_.k_div_n(vR - step_ry, vK, vM))/2/dl;
  dr_der(2) = (model_.k_div_n(vR + step_rz, vK, vM) - model_.k_div_n(vR - step_rz, vK, vM))/2/dl;
  return dr_der;
}

Vector3d RefractionSolver::dk_derivative(Vector3d vR, Vector3d vK, Vector3d vM){
  Vector3d dk_der, step_kx, step_ky, step_kz;
  double dl = 1e-6;
  step_kx << dl, 0, 0;
  step_ky << 0, dl, 0;
  step_kz << 0, 0, dl;
  dk_der(0) = (model_.k_div_n(vR, vK + step_kx, vM) - model_.k_div_n(vR, vK - step_kx, vM))/2/dl;
  dk_der(1) = (model_.k_div_n(vR, vK + step_ky, vM) - model_.k_div_n(vR, vK - step_ky, vM))/2/dl;
  dk_der(2) = (model_.k_div_n(vR, vK + step_kz, vM) - model_.k_div_n(vR, vK - step_kz, vM))/2/dl;
  // Vector3d dk_der;
  // double n = model_.nO(vR, vK, vM);
  // Vector3d k = vK.normalized();
  // Vector3d b = model_.vb(vR, vM);
  // double th = model_.theta_kb(b, k);
  // dk_der = 1/ n * k + 1 / n / n / 2 * (1 - th * th / 4 / std::sqrt(std::pow(th, 4) / 16 + model_.theta_star4(vR, vM))) * (b - b.dot(k)*k);
  return dk_der;
}