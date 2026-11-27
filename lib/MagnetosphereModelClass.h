#include <map>
#include <Eigen/Dense>
#include "PSRClass.h"

#pragma once

using Eigen::Vector3d;

class MagnetosphereModel{
    private:
    double fr;
    double fphi;
    ObservedRadioPulsar PSR_;

    public:
    double lambda;
    double gamma0;

    /// @brief Default constructor
    MagnetosphereModel();

    /// @brief Constructor from parameter dictionary and PSR object. 
    /// @param model_dict Model parameter dictionary
    /// @param PSR Pulsar object
    MagnetosphereModel(std::map<std::string, double> model_dict, ObservedRadioPulsar PSR);

    /// @brief Secondary plasma transvers denstiy profile
    /// @param x_pc Radial coordinate on polar cap from 0 to 1
    /// @param phi_pc Angular coordinate on polar cap
    /// @return Normalized plasma density
    double density_profile(double x_pc, double phi_pc);

    /// @brief Mangetic field configuration
    /// @param vR Point vector
    /// @param m Magnetic moment (set pulsar phase)
    /// @return Magnetic field vector in arbitraty units
    Vector3d Bfield(Vector3d vR, Vector3d m);

    /// @brief Particle energy distribution function (both for e- and e+)
    /// @param gamma 
    /// @return f(gamma) | dN = f(gamma) d gamma
    double fDist (double gamma);

    /// @brief integral for Lambda computation
    /// @param gamma Lorentz factor - main integration variable
    /// @param A integral parameter
    /// @return 
    double INTEGRAL(double gamma, double A);

    /// @brief Function to calculate <1/gamma^3 * 1/(1 - gamma^2 A^2) >(A) average, which is present in Lambda epxression for Kravtosov-Orlov equations
    /// fixed fDist Assumed  - TODO make direct conversion from fDist to this function
    /// @param A - variable
    /// @return double average
    double Lambda_type_avrg(double A);

    /// @brief Function to calculate <1/(1 - gamma^2 A^2) >(A) average, which is present in ImEps epxression for Kravtosov-Orlov equations
    /// fixed fDist Assumed  - TODO make direct conversion from fDist to this function
    /// @param A - variable
    /// @return double average
    double ImEps_type_avrg(double A);

    double Q_type_avrg(double A);

};