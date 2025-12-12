#include <omp.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <vector>
#include <chrono>

using namespace std;
using namespace std::chrono;


double algorithm(int num_threads, 
    double L_X, double L_Y, double L_Z, 
    double T, int N, int K) 
{
    // Устанавливает количество потоков, которые будут использоваться в параллельных регионах
    omp_set_num_threads(num_threads);
    
    // Вычисляем шаги сетки
    double h_x = L_X / N;
    double h_y = L_Y / N;
    double h_z = L_Z / N;
    double tau = T / K;

    // Параметр из таблицы
    double a_squared = (L_X*L_X * L_Y*L_Y * L_Z*L_Z) / 
                      (L_X*L_X*L_Y*L_Y + L_X*L_X*L_Z*L_Z + L_Y*L_Y*L_Z*L_Z);
    double a_t = M_PI;

    double max_delta = 0.0;

    // Три 3D массива для временных срезов
    vector<vector<vector<double>>> u0(N + 1,
        vector<vector<double>>(N + 1,
            vector<double>(N + 1, 0.0)));
    vector<vector<vector<double>>> u1 = u0;
    vector<vector<vector<double>>> u2 = u0;

    // Получить ссылку на нужный 3D-срез по n мод 3
    auto get_slice = [&](int mod) -> vector<vector<vector<double>>>& {
        if (mod == 0) return u0;
        else if (mod == 1) return u1;
        else return u2;
    };
    
    // Аналитическое решение
    auto u_analytical = [&](double t, double x, double y, double z) {
        return sin(M_PI * x / L_X) *
            sin(M_PI * y / L_Y) *
            sin(M_PI * z / L_Z) *
            cos(a_t * t);
    };

    double coeff = - M_PI * M_PI * (1.0/(L_X*L_X) + 1.0/(L_Y*L_Y) + 1.0/(L_Z*L_Z));

    // Оператор Лапласа
    auto laplace = [&](int n, int i, int j, int k) {
        auto &s = get_slice(n);
        return (s[i - 1][j][k] - 2 * s[i][j][k] + s[i + 1][j][k]) / (h_x * h_x) + 
            (s[i][j - 1][k] - 2 * s[i][j][k] + s[i][j + 1][k]) / (h_y * h_y) +
            (s[i][j][k - 1] - 2 * s[i][j][k] + s[i][j][k + 1]) / (h_z * h_z);
    };

    // Инициализация начальных условий
    #pragma omp parallel for collapse(3) reduction(max:max_delta)
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                // Граничные условия первого рода (4)-(6)
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    // Начальное условие (2)
                    get_slice(0)[i][j][k] = sin(M_PI * x / L_X) *
                                            sin(M_PI * y / L_Y) *
                                            sin(M_PI * z / L_Z);
                }
                
                // Вычисление погрешности для начального условия
                double delta = fabs(get_slice(0)[i][j][k] - u_analytical(0, x, y, z));
                if (delta > max_delta) max_delta = delta;
            }
        }
    }

    // Вычисление u^1 по формуле (12)
    #pragma omp parallel for collapse(3) reduction(max:max_delta)
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    get_slice(1)[i][j][k] = get_slice(0)[i][j][k] + 
                                (a_squared * tau * tau / 2.0) * coeff * get_slice(0)[i][j][k];
                }
                
                double delta = fabs(get_slice(1)[i][j][k] - u_analytical(tau, x, y, z));
                if (delta > max_delta) max_delta = delta;
            }
        }
    }

    // Основной цикл по времени
    for (int n = 2; n <= K; n++) {
        double t = n * tau;
        
        #pragma omp parallel for collapse(3) reduction(max:max_delta)
        for (int i = 0; i <= N; i++) {
            for (int j = 0; j <= N; j++) {
                for (int k = 0; k <= N; k++) {
                    double x = i * h_x;
                    double y = j * h_y;
                    double z = k * h_z;
                    
                    if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                        // Явная разностная схема
                        get_slice(n % 3)[i][j][k] = 2.0 * get_slice((n - 1) % 3)[i][j][k] - 
                                        get_slice((n - 2) % 3)[i][j][k] + 
                                        a_squared * tau * tau * laplace((n - 1) % 3, i, j, k);
                    }

                    double delta = fabs(get_slice(n % 3)[i][j][k] - u_analytical(t, x, y, z));
                    if (delta > max_delta) max_delta = delta;
                }
            }
        }
    }

    return max_delta;
}

void parse_arguments(int argc, char* argv[],
    int& num_threads,
    double& L_X, double& L_Y, double& L_Z, 
    double& T, int& N, int& K) 
{
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        if (arg == "-threads" && i + 1 < argc) {
            num_threads = atoi(argv[++i]);
        }
        if (arg == "-L" && i + 1 < argc) {
            string value = argv[++i];
            if (value == "pi") {
                L_X = L_Y = L_Z = M_PI;
            } else {
                L_X = L_Y = L_Z = stod(value);
            }
        }
        else if (arg == "-T" && i + 1 < argc) {
            T = stod(argv[++i]);
        }
        else if (arg == "-N" && i + 1 < argc) {
            N = stoi(argv[++i]);
        }
        else if (arg == "-K" && i + 1 < argc) {
            K = stoi(argv[++i]);
        }
        else if (arg == "-help") {
            cout << "Usage: " << argv[0] << " [options]" << endl;
            cout << "Options:" << endl;
            cout << "  -threads        Number of OpenMP threads (default: 1)" << endl;
            cout << "  -L VALUE        Set space size Lx=Ly=Lz=VALUE (default: 1.0, use 'pi' for π)" << endl;
            cout << "  -N VALUE        Grid size N (default: 128)" << endl;
            cout << "  -T VALUE        Total time T (default: 0.01)" << endl;
            cout << "  -K VALUE        Time steps K (default: 20)" << endl;
            exit(0);
        }
    }
}

int main(int argc, char* argv[]) {
    int num_threads = 1;

    // Размеры пространства и времени
    double L_X = 1.0;
    double L_Y = 1.0;
    double L_Z = 1.0;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;

    parse_arguments(argc, argv, num_threads, L_X, L_Y, L_Z, T, N, K);

    auto begin = steady_clock::now();
    
    double max_delta = algorithm(num_threads, L_X, L_Y, L_Z, T, N, K);
    
    auto end = steady_clock::now();
    auto running_time = duration_cast<milliseconds>(end - begin).count();
    
    cout << "OpenMP" << endl;
    cout << "Parameters:" << endl;
    cout << "Threads=" << num_threads << endl;
    cout << "L_X=L_Y=L_Z=" << L_Z << endl;
    cout << "N=" << N << endl;
    cout << "T=" << T << endl;
    cout << "K=" << K << endl;
    cout << "Max delta=" << max_delta << endl;
    cout << "Running time=" << running_time << endl;
    
    return 0;
}