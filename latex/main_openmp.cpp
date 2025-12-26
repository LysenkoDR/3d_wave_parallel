// main_openmp.cpp

#include <omp.h>
#include <iostream>
#include <chrono>
#include "utils.hpp"
#include "functions.hpp"

using namespace std;
using namespace std::chrono;


double algorithm(double L, double T, int N, int K) 
{
    const double L_X = L;
    const double L_Y = L;
    const double L_Z = L;
    const double h_x = L_X / N;
    const double h_y = L_Y / N;
    const double h_z = L_Z / N;
    const double tau = T / K;

    const double a_squared = compute_a_squared(L_X, L_Y, L_Z);
    const double a_t = M_PI;
    const double coeff = compute_coeff(L_X, L_Y, L_Z);


    double max_delta = 0.0;

    auto u0 = init_3d(N+1, N+1, N+1);
    auto u1 = init_3d(N+1, N+1, N+1);
    auto u2 = init_3d(N+1, N+1, N+1);

    auto get_slice = [&](int mod) -> Grid3D& {
        return (mod == 0) ? u0 : ((mod == 1) ? u1 : u2);
    };
    
    auto u_analytical = [&](double t, double x, double y, double z) {
        return sin(M_PI * x / L_X) *
            sin(M_PI * y / L_Y) *
            sin(M_PI * z / L_Z) *
            cos(a_t * t);
    };

    auto laplace = [&](const Grid3D& u, int i, int j, int k) {
        return (u[i - 1][j][k] - 2 * u[i][j][k] + u[i + 1][j][k]) / (h_x * h_x) + 
               (u[i][j - 1][k] - 2 * u[i][j][k] + u[i][j + 1][k]) / (h_y * h_y) +
               (u[i][j][k - 1] - 2 * u[i][j][k] + u[i][j][k + 1]) / (h_z * h_z);
    };

    #pragma omp parallel for collapse(3) reduction(max:max_delta)
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    u0[i][j][k] = sin(M_PI * x / L_X) *
                                  sin(M_PI * y / L_Y) *
                                  sin(M_PI * z / L_Z);
                }
                double delta = fabs(u0[i][j][k] - u_analytical(0, x, y, z));
                max_delta = max(max_delta, delta);
            }
        }
    }

    #pragma omp parallel for collapse(3) reduction(max:max_delta)
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    u1[i][j][k] = u0[i][j][k] + 
                                (a_squared * tau * tau / 2.0) * coeff * u0[i][j][k];
                }
                double delta = fabs(u1[i][j][k] - u_analytical(tau, x, y, z));
                max_delta = max(max_delta, delta);
            }
        }
    }

    for (int n = 2; n <= K; n++) {
        double t = n * tau;
        auto& u_prev = get_slice((n - 1) % 3);
        auto& u_prev2 = get_slice((n - 2) % 3);
        auto& u_curr = get_slice(n % 3);
        #pragma omp parallel for collapse(3) reduction(max:max_delta)
        for (int i = 0; i <= N; i++) {
            for (int j = 0; j <= N; j++) {
                for (int k = 0; k <= N; k++) {
                    double x = i * h_x;
                    double y = j * h_y;
                    double z = k * h_z;
                    
                    if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                        u_curr[i][j][k] = 2.0 * u_prev[i][j][k] - 
                                        u_prev2[i][j][k] + 
                                        a_squared * tau * tau * laplace(u_prev, i, j, k);
                    }

                    double delta = fabs(u_curr[i][j][k] - u_analytical(t, x, y, z));
                    max_delta = max(max_delta, delta);
                }
            }
        }
    }
    return max_delta;
}

int main(int argc, char* argv[]) {

    double L = 1.0;
    double T = 0.01;
    int N = 128;
    int K = 20;

    parse_arguments(argc, argv, L, T, N, K);

    auto begin = steady_clock::now();
    double max_delta = algorithm(L, T, N, K);
    auto end = steady_clock::now();

    auto running_time = duration_cast<duration<double>>(end - begin).count();
    
    print_parameters("OpenMP", L, T, N, K, max_delta, running_time);
    
    return 0;
}