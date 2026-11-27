#include <boost/numeric/odeint.hpp>
#include <boost/numeric/odeint/external/eigen/eigen_algebra.hpp>
#include <fstream>

#include "KravtsovOrlovSolverClass.h"
#include "constants.h"
#include "AuxFunctions.h"
#include "integrator.h"

using Eigen::Vector3d;
using namespace boost::numeric::odeint;


KravtsovOrlovSolver::KravtsovOrlovSolver(FullModel model, std::shared_ptr<Trajectory> trajectory_ptr, int mode){
  trajectory_ptr_ = trajectory_ptr;
  model_ = model;
  PSR_ = model_.PSR_;
  mag_model_ = model_.model_;
  mode_ = mode;
}

std::vector<double> KravtsovOrlovSolver::solve_KO_equations(std::vector<double> theta_initial, double l1, double l2, std::string log_path)
{
  std::vector<double> dep_vars = theta_initial;
  double eps_abs = 1e-6, eps_rel = 1e-6, h_init = 1.0e-8;
  auto addaptive_stepper = make_controlled(eps_abs, eps_rel, runge_kutta_dopri5 < std::vector<double> >()); // make stepper for ODE integration
  auto ode_range = make_adaptive_time_range(addaptive_stepper, [this](const std::vector<double>& f, std::vector<double> &dydx, double l){this->RHS(f, dydx, l);}, dep_vars, l1, l2, h_init); // make range for integration
  auto it=ode_range.first;
  if (log_path != ""){ // with logs
    ofstream log_stream(log_path + "/log_" + std::to_string(std::round(100 * trajectory_ptr_->id * 180/constants::PI)/100));
    while(it != ode_range.second){ // integration
      if(stop_condition(it->second)){ // TODO: stop integration if Udr > c(?!)
        break;
      }
      log_stream << it->second <<  ", " << it->first[0] << ", " << it->first[1] << ", " << BetaBmod (it->second) << ", " << -BetaBmod_derivative(it->second) * constants::c / PSR_.Rs / PSR_.omega_obs / Lambda(it->second) - 1/2/Q(it->second) << std::endl;
      it++; // make integration step
    }
    log_stream.close();

  }
  else{ //no logs
    while(it != ode_range.second){ // integration 
      if(stop_condition(it->second)){ // stop integration if Udr > c(?!)
        break;
      }
      it++; // make integration step
    }
  }
 return dep_vars;
}


bool KravtsovOrlovSolver::stop_condition(double l){
  return false;
}

std::vector<double> KravtsovOrlovSolver::find_approximate_KO_solution(double l)
{
  std::vector<double> theta_final(2);
  double Lambda_integral;
  double starting_point=0;
  Lambda_integral = integrate([this](double l){return this->Lambda(l);}, starting_point, l);
  double coefficient = constants::c / PSR_.Rs / PSR_.omega_obs;
  if (mode_ == 0){
    theta_final[0] = constants::PI / 2 + BetaBmod(l);
    theta_final[1] = (-coefficient / Lambda(l) * BetaBmod_derivative(l) - 1 / 2 / Q(l));
  }
  else{
    theta_final[0] = BetaBmod(l);
    theta_final[1] = -(-coefficient / Lambda(l) * BetaBmod_derivative(l) - 1 / 2 / Q(l));
  }
  if (std::abs(theta_final[1]) > 0.5){ // Patch to avoid nans in absence of a plasma
    theta_final[1] = 0;
  }
  return theta_final;
}

double KravtsovOrlovSolver::find_initial_point(bool use_binary_search, double starting_point) {
  double freq0 = 0.1;
  if(use_binary_search){ // binary search
    double n_iter=0;

    if(std::abs(Lambda_derivative(starting_point) / std::pow(Lambda(starting_point), 2) * 2 * constants::c / PSR_.Rs / PSR_.omega_obs) > freq0)
      return 0; 
    
    double l_left = starting_point, l_right = PSR_.RLC / 10, l_cur;   
    l_cur = (l_left + l_right) / 2;

    while(std::abs(std::abs(Lambda_derivative(l_cur) / std::pow(Lambda(l_cur), 2) * 2 * constants::c  / PSR_.Rs/ PSR_.omega_obs)  - freq0) > 0.01 && n_iter < 30){
      l_cur = (l_left + l_right) / 2;
      n_iter++;
      if(std::abs(Lambda_derivative(l_cur) / std::pow(Lambda(l_cur), 2) * 2 * constants::c / PSR_.Rs / PSR_.omega_obs) > freq0){
        l_right = l_cur;
      }
      else{
        l_left = l_cur; 
      }
    }
    return l_cur;
  }
  else{ // linear search
    double cr_l = starting_point, step = 5;
    while(std::abs(Lambda_derivative(cr_l + step) / std::pow(Lambda(cr_l+step), 2) * 2 * constants::c / PSR_.Rs / PSR_.omega_obs) < freq0){
      cr_l += step;
    }
    return cr_l;
  }
}

void KravtsovOrlovSolver::RHS(const std::vector<double>& f, std::vector<double> &dydx, double l) {
	double coeff = PSR_.Rs * PSR_.omega_obs / (2.0 * constants::c);
	double LL = Lambda (l);
	double QQ = Q (l);
	double BB = BetaBmod (l);
	dydx[0] = coeff * (-LL / QQ - LL * std::cos(2 * f[0] - 2 * BB) * std::sinh(2 * f[1]));
	dydx[1] = coeff * LL * std::sin(2 * f[0] - 2 * BB) * std::cosh(2 * f[1]);
}

double KravtsovOrlovSolver::delta (double l) {
  Vector3d vr = trajectory_ptr_->r_vector(l);
  Vector3d vm = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC);
  Vector3d vk = trajectory_ptr_->k_vector(l);
  double vx = model_.vUdr(vr, vm) (0);
  double vy = model_.vUdr(vr, vm) (1);
  double sinth = std::sin(model_.theta_kb(model_.vb(vr, vm), vk));
  double costh = std::cos(model_.theta_kb(model_.vb(vr, vm), vk));
  return std::atan2(-costh * vy, sinth-vx);
}

double KravtsovOrlovSolver::BetaB (double l) {
  Vector3d vr = trajectory_ptr_->r_vector(l);
  Vector3d vm = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC);
  Vector3d XX;
  Vector3d YY;
  XX = (PSR_.Omega_vec - PSR_.observer_vec.dot(PSR_.Omega_vec) * PSR_.observer_vec).normalized();
  YY = PSR_.observer_vec.cross(XX);
  Vector3d PAvec;
  PAvec = PSR_.observer_vec.cross(model_.vb(vr, vm).cross(PSR_.observer_vec));
  double bx = XX.dot(model_.vB(vr, vm));
  double by = YY.dot(model_.vB(vr, vm));
  return std::atan2(by, bx);  // ??? was atan (by/bx)
}

double KravtsovOrlovSolver::BetaBmod (double l) {
  Vector3d vr = trajectory_ptr_->r_vector(l);
  Vector3d vm = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC);
  Vector3d XX;
  Vector3d YY;
  XX = (PSR_.Omega_vec - PSR_.observer_vec.dot(PSR_.Omega_vec) * PSR_.observer_vec).normalized();
  YY = PSR_.observer_vec.cross(XX);
  Vector3d PAvec;
  PAvec = PSR_.observer_vec.cross(model_.vb(vr, vm).cross(PSR_.observer_vec - model_.beta(vr, vm)));
  double PAx = XX.dot(PAvec);
  double PAy = YY.dot(PAvec);
  return std::atan2(PAy, PAx); 
}

double KravtsovOrlovSolver::Q (double l) {
  Vector3d vr = trajectory_ptr_->r_vector(l);
  Vector3d vm = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC);
  Vector3d vk = trajectory_ptr_->k_vector(l);
  double vx = model_.vUdr(vr, vm)(0);
  double vy = model_.vUdr(vr, vm)(1);
  double vz = model_.vUdr(vr, vm)(2);
  double costh = std::cos(model_.theta_kb(model_.vb(vr, vm), vk));
  double sinth = std::sin(model_.theta_kb(model_.vb(vr, vm), vk));
  return  mag_model_.lambda * model_.omegaB(vr, vm) * PSR_.omega_obs * (std::pow(sinth - vx, 2) + std::pow(vy * costh, 2)) * mag_model_.Q_type_avrg(std::pow(model_.gammaU(vr, vm) * model_.omegaW(vr, vk, vm) / model_.omegaB(vr, vm), 2))
   / (2 * std::pow(model_.omegaW(vr, vk, vm), 2) * (costh * (1 - vx * vx - vy * vy) - vz * (1.0 - sinth * vx))); // ONLY FOR ZERO TEMPERATURE !!! 
}

double KravtsovOrlovSolver::Lambda (double l) {
  Vector3d vr = trajectory_ptr_->r_vector(l);
  Vector3d vm = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC);
  Vector3d vk = trajectory_ptr_->k_vector(l);
  double vx = model_.vUdr(vr, vm)(0);
  double vy = model_.vUdr(vr, vm)(1);
  double sinth = std::sin(model_.theta_kb(model_.vb(vr, vm), vk));
  double costh = std::cos(model_.theta_kb(model_.vb(vr, vm), vk));
  double avrg = mag_model_.Lambda_type_avrg(std::pow(model_.gammaU(vr, vm) * model_.omegaW(vr, vk, vm) / model_.omegaB(vr, vm), 2));
  return sgn(avrg) * (-1.0 / 2.0) * std::pow(model_.omegaP(vr, vm) * model_.gammaU(vr, vm) / model_.omegaW(vr, vk, vm), 2) * avrg *
   (std::pow(sinth - vx, 2) + std::pow(vy * costh, 2));
}

double KravtsovOrlovSolver::BetaBmod_derivative(double l)
{
  double dl = 1;
  double sinBeta1 = std::sin(BetaBmod(l));
  double sinBeta2 = std::sin(BetaBmod(l+dl));
  double cosBeta1 = std::cos(BetaBmod(l));
  double cosBeta2 = std::cos(BetaBmod(l+dl));
  double sin_der = (sinBeta2 - sinBeta1) / dl;
  double cos_der = (cosBeta2 - cosBeta1) / dl;
  return std::sqrt(sin_der*sin_der + cos_der*cos_der);
}

double KravtsovOrlovSolver::Lambda_derivative(double l)
{
  double dl = 1;
  return (Lambda(l + dl) - Lambda(l)) / dl;
}