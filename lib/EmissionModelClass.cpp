#include "EmissionModelClass.h"
#include "AuxFunctions.h"
#include "TrajectoryClass.h"

#include <memory>

FixedHeightEmissionModel::FixedHeightEmissionModel(int mode, double Rem, FullModel& model)
{
    mode_ = mode;
    Rem_ = Rem;
    model_ = model;
}

std::pair<double, double> FixedHeightEmissionModel::find_X_mode_emission_point(double phi0){ 
  double theta_em = model_.PSR_.chi;
  double phi_em = phi0;
  Vector3d vM = model_.vM(phi0);
  Vector3d target_vector = model_.PSR_.observer_vec;
  auto func1 = [&](double theta, double phi){
    Vector3d vPoint;
    vPoint << Rem_ * std::sin(theta) * std::cos(phi), Rem_ * std::sin(theta) * std::sin(phi), Rem_ * std::cos(theta);
    Vector3d k = model_.beta(vPoint, vM);
    return k.cross(target_vector)(0);
  };
  auto func2 = [&](double theta, double phi){
    Vector3d vPoint;
    vPoint << Rem_ * std::sin(theta) * std::cos(phi), Rem_ * std::sin(theta) * std::sin(phi), Rem_ * std::cos(theta);
    Vector3d k = model_.beta(vPoint, vM);
    return k.cross(target_vector)(1);

  };
  for(int i = 0; i < 10; i ++) {
      double f1x = DX(func1, theta_em, phi_em);
      double f2x = DX(func2, theta_em, phi_em);
      double f1y = DY(func1, theta_em, phi_em);
      double f2y = DY(func2, theta_em, phi_em);
      double f1 = func1(theta_em, phi_em);
      double f2 = func2(theta_em, phi_em);
      double dX = (f1y * f2 - f1 * f2y) / (f1x * f2y - f1y * f2x);
      double dY = (f1x * f2 - f1 * f2x) / (f1y * f2x - f2y * f1x);
      theta_em += dX;
      phi_em += dY;
  }
  std::pair<double, double> em_point;
  em_point.first = theta_em;
  em_point.second = phi_em;
  return em_point;
}

std::shared_ptr<Trajectory> FixedHeightEmissionModel::find_X_mode_trajectory(double phi0){
  std::pair<double, double> em_point = find_X_mode_emission_point(phi0);
  double theta_em, phi_em;
  theta_em = em_point.first;
  phi_em = em_point.second;
  Vector3d em_point_r_vect = {Rem_ * std::sin(theta_em) * std::cos(phi_em), 
  Rem_ * std::sin(theta_em) * std::sin(phi_em), 
  Rem_ * std::cos(theta_em)};
  Vector3d em_point_k_vect = model_.PSR_.observer_vec;
  TrajectoryX trajectory(em_point_r_vect, em_point_k_vect, phi0);
  return std::make_shared<TrajectoryX>(trajectory);
}

