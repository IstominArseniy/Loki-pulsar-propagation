#include <boost/numeric/odeint.hpp>
#include <boost/numeric/odeint/external/eigen/eigen_algebra.hpp>

#include "FullModelClass.h"
#include "AuxFunctions.h"
#include "constants.h"

using Eigen::Vector3d;
using namespace boost::numeric::odeint;



FullModel::FullModel(ObservedRadioPulsar &PSR, MagnetosphereModel &model)
{
  model_ = model;
  PSR_ = PSR;
}

Vector3d FullModel::vM(double phi)
{
  Vector3d mvec;
  mvec(0) = std::sin(PSR_.chi) * std::cos(phi);
  mvec(1) = std::sin(PSR_.chi) * std::sin(phi);
  mvec(2) = std::cos(PSR_.chi);
  return mvec;
}

double FullModel::psi_m(Vector3d vR, Vector3d vM)
{
    return ANGLE(vR, vM);
}

Vector3d FullModel::vB (Vector3d vR, Vector3d vM) {
  return model_.Bfield(vR, vM);
}

Vector3d FullModel::vb (Vector3d vR, Vector3d vM) {
  return vB(vR, vM).normalized();
}

double FullModel::theta_kb (Vector3d vB, Vector3d vK) {
  return ANGLE(vB, vK);
}

Vector3d FullModel::beta(Vector3d vR, Vector3d vM){
    Vector3d beta_vec;
    Vector3d Omega_corss_R = PSR_.Rs / constants::c * PSR_.Omega_vec.cross(vR);
    Vector3d b_normalized = model_.Bfield(vR, vM).normalized();
    double kappa = -Omega_corss_R.dot(b_normalized) + std::sqrt(std::pow(Omega_corss_R.dot(b_normalized), 2) - Omega_corss_R.dot(Omega_corss_R) + 1.0 - 1.0/model_.gamma0/model_.gamma0);
    return kappa*b_normalized + Omega_corss_R;
}

Vector3d FullModel::vBetaR (Vector3d vR) {
  return PSR_.Rs / constants::c * PSR_.Omega_vec.cross(vR); 
}

Vector3d FullModel::vUdr (Vector3d vR, Vector3d vM) {  
  Vector3d vn;
  Vector3d vm;
  vn = (PSR_.observer_vec - PSR_.observer_vec.dot(vb(vR, vM)) * vb(vR, vM)).normalized();
  vm = (vb(vR, vM).cross(vn)).normalized();
  Vector3d temp;
  temp(0) = vBetaR(vR).dot(vn);
  temp(1) = vBetaR(vR).dot(vm);
  if (temp(0)*temp(0) + temp(1) * temp(1) >= 1.0) {
    double coef = 1/std::sqrt(temp(0)*temp(0) + temp(1) * temp(1))*(1e-3);
    temp(0) *= coef;
    temp(1) *= coef;
    temp(2) = 0;
    // throw_error("ERROR: vUdr > 1.");
    std::cout << "Udr > 1" << std::endl;
    return temp;
  }
  temp(2) = std::sqrt(1 - std::pow(temp(0), 2) - std::pow(temp(1), 2));
  return temp;
}

double FullModel::gammaU (Vector3d vR, Vector3d vM) {
  double vx = vUdr(vR, vM)(0);
  double vy = vUdr(vR, vM)(1);
  return std::pow(1 - vx * vx - vy * vy, -0.5);
}

double FullModel::x_pc(Vector3d vR, Vector3d vM){
  return std::abs(std::sin(psi_m(vR, vM))) * std::sqrt(PSR_.RLC / vR.norm());
}

double FullModel::phi_pc(Vector3d vR, Vector3d vM){
  Vector3d m_perp; // Vector, perpendicular to the magnetic axis and e_phi basis vector
  m_perp(0) = -vM(2) *  vM(0) / std::sqrt(std::pow(vM(0), 2) + std::pow(vM(1), 2));
  m_perp(1) = -vM(2) *  vM[1] / std::sqrt(pow(vM(0), 2) + std::pow(vM(1), 2));
  m_perp(2) = std::sqrt(std::pow(vM[0], 2) + std::pow(vM[1], 2));
  Vector3d v_perp = vR - vR.dot(vM) * vM; // projection of vR, perpendicular to the magntic axis
  if((m_perp.cross(v_perp)).norm() >= 0)
    return constants::PI / 2 + ANGLE(v_perp, m_perp); // REDO ANGLE (?!)
  else
    return constants::PI / 2 - ANGLE(v_perp, m_perp);
}

double FullModel::gFunc (Vector3d vR, Vector3d vM) {
    return model_.density_profile(x_pc(vR, vM), phi_pc(vR, vM)); // TODO: make 1D/2D differentiation (performace issue)!!!
}

double FullModel::Ne(Vector3d vR, Vector3d vM) {
  double nGJ = PSR_.Omega_vec.dot(vb(vR, vM)) * PSR_.B12 * 1e12 / std::pow(vR.norm(), 3) / 
  (2 * constants::PI * constants::c * constants::e);
  return model_.lambda * gFunc(vR, vM) * nGJ;
}

double FullModel::omegaB (Vector3d vR, Vector3d vM) {
  return -constants::e * vB(vR, vM).norm() * (PSR_.B12*1e12 / std::pow(vR.norm(), 3)) / (constants::me * constants::c);
}

double FullModel::omegaP (Vector3d vR, Vector3d vM) {
  return std::sqrt(4 * constants::PI * constants::e * constants::e * std::abs(Ne(vR, vM)) / constants::me);
}

double FullModel::omegaW (Vector3d vR, Vector3d vK, Vector3d vM) {
  double vx = vUdr(vR, vM)(0);
  double vz = vUdr(vR, vM)(2);
  double sinth = std::sin(theta_kb(vB(vR, vM), vK));
  double costh = std::cos(theta_kb(vB(vR, vM), vK));
  return PSR_.omega_obs * (1 - sinth * vx - costh * vz);
}

double FullModel::theta_star4(Vector3d vR, Vector3d vM){
  return omegaP(vR, vM)*omegaP(vR, vM) / PSR_.omega_obs / PSR_.omega_obs / std::pow(model_.gamma0, 3);
}

double FullModel::nO(Vector3d vR, Vector3d vK, Vector3d vM){
  double kb_angle = theta_kb(vR, vK);
  return 1 + std::pow(kb_angle, 2) / 4 - std::sqrt(theta_star4(vR, vM) + std::pow(kb_angle, 4)/16);
}

double FullModel::k_div_n(Vector3d vR, Vector3d vK, Vector3d vM){
  return vK.norm() / nO(vR, vK, vM);
}



