// functions.hpp

#include <vector>
#include <cmath>
#include <algorithm>
#include <functional>

using namespace std;

using Grid3D = std::vector<std::vector<std::vector<double>>>;

inline Grid3D init_3d(int nx, int ny, int nz) {
    return Grid3D(nx, std::vector<std::vector<double>>(
            ny, std::vector<double>(nz, 0.0)));
}

inline double u_analytical(
    double t, double x, double y, double z,
    double L_X, double L_Y, double L_Z, double a_t) {
    return sin(M_PI * x / L_X) *
           sin(M_PI * y / L_Y) *
           sin(M_PI * z / L_Z) *
           cos(a_t * t);
}

inline double compute_coeff(double L_X, double L_Y, double L_Z) {
    return - M_PI * M_PI * (1.0/(L_X*L_X) + 1.0/(L_Y*L_Y) + 1.0/(L_Z*L_Z));
}

inline double compute_a_squared(double L_X, double L_Y, double L_Z) {
    return (L_X*L_X * L_Y*L_Y * L_Z*L_Z) / 
           (L_X*L_X*L_Y*L_Y + L_X*L_X*L_Z*L_Z + L_Y*L_Y*L_Z*L_Z);
}


