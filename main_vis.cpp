// main_vis.cpp
// Визуализируемый вариант решения задачи

#include <iostream>
#include <chrono>
#include <fstream>
#include <filesystem>
#include "utils.hpp"
#include "functions.hpp"

using namespace std;
using namespace std::chrono;

// Функция для сохранения значений функции
void save_function_values(int time_step, const Grid3D& slice, int N, const string& base_dir) {
    string dir_name = base_dir + "/wave_values/";
    filesystem::create_directories(dir_name);
    
    string filename = dir_name + "func_t" + to_string(time_step) + ".bin";
    ofstream file(filename, ios::binary);
    if (!file) { cerr << "Error opening: " << filename << endl; return; }
    
    // Сохраняем только значения функции
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                file.write(reinterpret_cast<const char*>(&slice[i][j][k]), sizeof(double));
            }
        }
    }
    
    file.close();
}

// Функция для сохранения значений ошибки
void save_error_values(int time_step, const Grid3D& error_slice, int N, const string& base_dir) {
    string dir_name = base_dir + "/wave_errors/";
    filesystem::create_directories(dir_name);
    
    string filename = dir_name + "error_t" + to_string(time_step) + ".bin";
    ofstream file(filename, ios::binary);
    if (!file) { cerr << "Error opening: " << filename << endl; return; }
    
    // Сохраняем только значения ошибки
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                file.write(reinterpret_cast<const char*>(&error_slice[i][j][k]), sizeof(double));
            }
        }
    }
    
    file.close();
}

double algorithm(double L, double T, int N, int K, const string& output_dir) 
{
    // Вычисляем шаги сетки
    const double L_X = L;
    const double L_Y = L;
    const double L_Z = L;
    const double h_x = L_X / N;
    const double h_y = L_Y / N;
    const double h_z = L_Z / N;
    const double tau = T / K;

    // Параметр из таблицы
    const double a_squared = compute_a_squared(L_X, L_Y, L_Z);
    const double a_t = M_PI;
    const double coeff = compute_coeff(L_X, L_Y, L_Z);


    double max_delta = 0.0;

    // Три 3D массива для временных срезов
    auto u0 = init_3d(N+1, N+1, N+1);
    auto u1 = init_3d(N+1, N+1, N+1);
    auto u2 = init_3d(N+1, N+1, N+1);

    /// @brief Cсылка на нужный 3D-срез по n % 3
    auto get_slice = [&](int mod) -> Grid3D& {
        return (mod == 0) ? u0 : ((mod == 1) ? u1 : u2);
    };
    
    /// @brief Аналитическое решение волнового уравнения
    /// @param t Время
    /// @param x Координата x
    /// @param y Координата y
    /// @param z Координата z
    auto u_analytical = [&](double t, double x, double y, double z) {
        return sin(M_PI * x / L_X) *
            sin(M_PI * y / L_Y) *
            sin(M_PI * z / L_Z) *
            cos(a_t * t);
    };

    // Оператор Лапласа
    auto laplace = [&](const Grid3D& u, int i, int j, int k) {
        return (u[i - 1][j][k] - 2 * u[i][j][k] + u[i + 1][j][k]) / (h_x * h_x) + 
               (u[i][j - 1][k] - 2 * u[i][j][k] + u[i][j + 1][k]) / (h_y * h_y) +
               (u[i][j][k - 1] - 2 * u[i][j][k] + u[i][j][k + 1]) / (h_z * h_z);
    };

    // Инициализация начальных условий
    auto delta_slice = init_3d(N+1, N+1, N+1);

    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                // Граничные условия первого рода (4)-(6)
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    // Начальное условие (2)
                    u0[i][j][k] = sin(M_PI * x / L_X) *
                                  sin(M_PI * y / L_Y) *
                                  sin(M_PI * z / L_Z);
                }
                
                // Вычисление погрешности для начального условия
                double delta = fabs(u0[i][j][k] - u_analytical(0, x, y, z));
                max_delta = max(max_delta, delta);

                delta_slice[i][j][k] = delta;
            }
        }
    }
    save_function_values(0, u0, N, output_dir);
    save_error_values(0, delta_slice, N, output_dir);

    // Вычисление u^1 по формуле (12)
    auto delta_slice1 = init_3d(N+1, N+1, N+1);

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

                delta_slice1[i][j][k] = delta;
            }
        }
    }
    save_function_values(1, u1, N, output_dir);
    save_error_values(1, delta_slice1, N, output_dir);

    // Основной цикл по времени
    for (int n = 2; n <= K; n++) {
        double t = n * tau;

        auto& u_prev = get_slice((n - 1) % 3);
        auto& u_prev2 = get_slice((n - 2) % 3);
        auto& u_curr = get_slice(n % 3);
        
        auto delta_curr = init_3d(N + 1, N + 1, N + 1);

        for (int i = 0; i <= N; i++) {
            for (int j = 0; j <= N; j++) {
                for (int k = 0; k <= N; k++) {
                    double x = i * h_x;
                    double y = j * h_y;
                    double z = k * h_z;
                    
                    if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                        // Явная разностная схема
                        u_curr[i][j][k] = 2.0 * u_prev[i][j][k] - 
                                        u_prev2[i][j][k] + 
                                        a_squared * tau * tau * laplace(u_prev, i, j, k);
                    }

                    double delta = fabs(u_curr[i][j][k] - u_analytical(t, x, y, z));
                    max_delta = max(max_delta, delta);

                    delta_curr[i][j][k] = delta;
                }
            }
        }
        save_function_values(n, u_curr, N, output_dir);
        save_error_values(n, delta_curr, N, output_dir);
    }

    return max_delta;
}

int main(int argc, char* argv[]) {

    // Размеры пространства и времени
    double L = 1.0;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;
    string output_dir = "";

    parse_arguments_vis(argc, argv, L, T, N, K, output_dir);

    auto begin = steady_clock::now();
    double max_delta = algorithm(L, T, N, K, output_dir);
    auto end = steady_clock::now();

    auto running_time = duration_cast<milliseconds>(end - begin).count();

    print_parameters("Visualize", L, T, N, K, max_delta, running_time);
    
    return 0;
}