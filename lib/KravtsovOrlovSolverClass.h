#include<memory>

#include "FullModelClass.h"
#include "PSRClass.h"
#include "MagnetosphereModelClass.h"
#include "TrajectoryClass.h"

class KravtsovOrlovSolver{
    private:
    FullModel model_;
    std::shared_ptr<Trajectory> trajectory_ptr_;
    ObservedRadioPulsar PSR_;
    MagnetosphereModel mag_model_;
    int mode_;

    public:
    KravtsovOrlovSolver(FullModel model, std::shared_ptr<Trajectory> trajectory_ptr, int mode);

    std::vector<double> solve_KO_equations(std::vector<double> theta_initial, double l1, double l2, std::string log_path);

    /// @brief additional stop condition for integration
    /// @param l 
    /// @return 
    bool stop_condition(double l);

    /// @brief finds theta parameters vector in geometric optics limit
    /// @param l distance from the emission point 
    /// @return theta vector
    std::vector<double> find_approximate_KO_solution(double l);

    /// @brief finds a point, where geometric optics approximation breaks down
    /// @param use_binary_search determines wether to use binary search for initial point search
    /// @return a distance along the ray, where geometric optics breaks down
    double find_initial_point(bool use_binary_search, double starting_point=15);

    private:
    void RHS(const std::vector<double>& f, std::vector<double> &dydx, double l);

    /// @brief additional phase parameter related to ExB drift 
    /// @param l distance alnog the ray 
    /// @return delta phase 
    double delta (double l);

    /// @brief polar angle of magnetic filed projected to the plane perpendicular to the ray
    /// @param l distnace along the ray
    /// @return BetaB angle in radians
    double BetaB (double l);

    /// @brief equvivalent of BetaB + delta 
    /// @param l distnace along the ray
    /// @return BetaB + delta angle in radians
    double BetaBmod (double l);

    /// @param l distance alnog the ray
    /// @return Q parameter from Kravtsov-Orlov equations
    double Q (double l);

    /// @param l distance along the ray
    /// @return Lambda parameter form Kravtsov-Orlov equations
    double Lambda (double l);

    /// @brief polar angle of magnetic filed projected to the plane perpendicular to the ray
    /// @param l distnace along the ray
    /// @return Derivative of BetaB angle in radians along the ray
    double BetaB_derivative (double l);

    /// @param l distance alnog the ray
    /// @return Derivative of Q parameter from Kravtsov-Orlov equations along the ray
    double Q_derivative (double l);

    /// @param l distance along the ray
    /// @return Derivative of Lambda parameter form Kravtsov-Orlov equations along the ray
    double Lambda_derivative (double l);

    /// @param l distance along the ray
    /// @return Derivative of beta+delta parameter form Kravtsov-Orlov equations along the ray
    double BetaBmod_derivative(double l);
};