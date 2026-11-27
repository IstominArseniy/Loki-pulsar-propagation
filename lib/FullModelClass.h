#include "PSRClass.h"
#include "MagnetosphereModelClass.h"
#include <Eigen/Dense>


#pragma once

using Eigen::Vector3d;

class FullModel{
    private:
    Vector3d r_em;
    Vector3d k_em;

    public:
    ObservedRadioPulsar PSR_;
    MagnetosphereModel model_;

    FullModel(ObservedRadioPulsar &PSR, MagnetosphereModel &model);
    FullModel() = default;

    /// @brief return magnetic moment unit vector as a function of current phase (initial + delta t + l/c) 
    /// @param phi phase
    /// @return magnetic moment unit vector
    Vector3d vM(double phi);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return angle between magnetic axis and r vector
    double psi_m(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return Magnetic field vector as Eigen 3d Vector
    Vector3d vB(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return normalized magnetic field vector
    Vector3d vb(Vector3d vR, Vector3d vM);

    /// @param vB magnetic field vector
    /// @param vK k vector
    /// @return angle between wave vecotr and magnetic field (in radians)
    double theta_kb (Vector3d vB, Vector3d vK);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return beta velocity vector (taking drift motion into account)
    Vector3d beta(Vector3d vR, Vector3d vM);


    /// @param vR point vector
    /// @return Omega_vec corss r_vec 
    Vector3d vBetaR (Vector3d vR);

    /// @brief ExB drift particle velocity component (V = V_|| * b_vec + Udr)
    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return drift velocity Eigen 3d Vector  
    Vector3d vUdr (Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return drift velocity gamma factor
    double gammaU (Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return distance from the field line footpoint to the polar cap center
    /// @note Only for dipolar magnetic field!!!
    double x_pc(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return polar cap angle cooridnate of the magnetic field line footpoint.
    /// Angle is counted from the East-West line on the polar cap
    /// @note Applicable only for magnetic fields with zero torsion
    double phi_pc(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return normalized plasma density
    double gFunc (Vector3d vR, Vector3d vM);

    /// @param l  distance along the ray
    /// @return Plasma density in physical units (g/cm^3)
    double Ne(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return Local cyclotron frequency (s^-1)
    double omegaB (Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @return Local plasma frequency (s^-1)
    double omegaP (Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vK wave vector
    /// @param vM magnetic moment vector
    /// @return wave frequency in plasma rest frame
    double omegaW (Vector3d vR, Vector3d vK, Vector3d vM);

    /// @param vR point vector
    /// @param vM magnetic moment vector
    /// @brief theta_star^4 parameter for O-mode refraction index
    double theta_star4(Vector3d vR, Vector3d vM);

    /// @param vR point vector
    /// @param vK wave vector
    /// @param vM magnetic moment vector
    /// @brief O mode refrative index
    double nO(Vector3d vR, Vector3d vK, Vector3d vM);

    /// @param vR point vector
    /// @param vK wave vector
    /// @param vM magnetic moment vector
    /// @return wave vector length k divided by nO refractive index
    double k_div_n(Vector3d vR, Vector3d vK, Vector3d vM);


};
