#include "IntensityModelClass.h"
#include "constants.h"
#include "integrator.h"

IntensityModel::IntensityModel(FullModel& model, std::shared_ptr<Trajectory> trajectory_ptr, double phi){
    model_ = model;
    trajectory_ptr_ = trajectory_ptr;
    phi_ = phi;
}

double IntensityModel::get_I(){
    Vector3d r0 = trajectory_ptr_->r_vector(0);
    Vector3d m0 = model_.vM(trajectory_ptr_->phi0_);
    return model_.gFunc(r0, m0);
}

double IntensityModel::dtau (double l){
    double coef = constants::PI * model_.PSR_.Rs / (constants::c * model_.PSR_.omega_obs);
    Vector3d vR = trajectory_ptr_->r_vector(l);
    Vector3d vK = trajectory_ptr_->k_vector(l);
    Vector3d vM = model_.vM(trajectory_ptr_->phi0_ + l / model_.PSR_.RLC); 
    return coef * std::pow(model_.omegaP(vR, vM), 2) * model_.model_.fDist(std::abs(model_.omegaB(vR, vM)) / (model_.omegaW(vR, vK, vM) * model_.gammaU(vR(l), model_.vM(l))));
}

double IntensityModel::get_tau(){
  return integrate([this](double l){return this->dtau(l);}, 1, model_.PSR_.RLC);
}