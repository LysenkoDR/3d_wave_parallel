#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <vector>
#include <chrono>
#include <fstream>
#include <string>
#include <iomanip>
#include <filesystem>


using namespace std;
using namespace std::chrono;

// Функция для сохранения данных в файл
void save_to_file(int time_step, vector<vector<vector<vector<double>>>>& u, int N, int K) {
    string dir_name = "exp_" + to_string(N) + "_" + to_string(K);
    
    if (!filesystem::exists(dir_name)) {
        filesystem::create_directory(dir_name);
        cout << "Created directory: " << dir_name << endl;
    }
    
    string filename = dir_name + "/wave_t" + to_string(time_step) + ".bin";
    ofstream file(filename, ios::binary);
    
    if (!file) {
        cerr << "Error opening file: " << filename << endl;
        return;
    }
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double value = u[time_step % 3][i][j][k];
                file.write(reinterpret_cast<const char*>(&value), sizeof(double));
            }
        }
    }
    
    file.close();
    cout << "Saved: " << filename << endl;
}

double algorithm(double L_X, double L_Y, double L_Z, 
    double T, int N, int K) 
{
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

    // 4D массив: [time][x][y][z]
    vector<vector<vector<vector<double>>>> u(3, 
        vector<vector<vector<double>>>(N + 1,
            vector<vector<double>>(N + 1,
                vector<double>(N + 1, 0.0))));
    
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
        return (u[n][i - 1][j][k] - 2 * u[n][i][j][k] + u[n][i + 1][j][k]) / (h_x * h_x) + 
            (u[n][i][j - 1][k] - 2 * u[n][i][j][k] + u[n][i][j + 1][k]) / (h_y * h_y) +
            (u[n][i][j][k - 1] - 2 * u[n][i][j][k] + u[n][i][j][k + 1]) / (h_z * h_z);
    };

    // Инициализация начальных условий
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                // Граничные условия первого рода (4)-(6)
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    // Начальное условие (2)
                    u[0][i][j][k] = sin(M_PI * x / L_X) *
                                    sin(M_PI * y / L_Y) *
                                    sin(M_PI * z / L_Z);
                }
                
                // Вычисление погрешности для начального условия
                double delta = fabs(u[0][i][j][k] - u_analytical(0, x, y, z));
                if (delta > max_delta) max_delta = delta;
            }
        }
    }
    save_to_file(0);

    // Вычисление u^1 по формуле (12)
    for (int i = 0; i <= N; i++) {
        for (int j = 0; j <= N; j++) {
            for (int k = 0; k <= N; k++) {
                double x = i * h_x;
                double y = j * h_y;
                double z = k * h_z;
                
                if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                    // u[1][i][j][k] = u[0][i][j][k] + 
                    //             (a_squared * tau * tau / 2.0) * laplace(0, i, j, k);
                    u[1][i][j][k] = u[0][i][j][k] + 
                                (a_squared * tau * tau / 2.0) * coeff * u[0][i][j][k];
                }
                
                double delta = fabs(u[1][i][j][k] - u_analytical(tau, x, y, z));
                if (delta > max_delta) max_delta = delta;
            }
        }
    }
    save_to_file(1);

    // Основной цикл по времени
    for (int n = 2; n <= K; n++) {
        double t = n * tau;
        
        for (int i = 0; i <= N; i++) {
            for (int j = 0; j <= N; j++) {
                for (int k = 0; k <= N; k++) {
                    double x = i * h_x;
                    double y = j * h_y;
                    double z = k * h_z;
                    
                    if (!(i == 0 || i == N || j == 0 || j == N || k == 0 || k == N)) {
                        // Явная разностная схема
                        u[n % 3][i][j][k] = 2.0 * u[(n - 1) % 3][i][j][k] - 
                                        u[(n - 2) % 3][i][j][k] + 
                                        a_squared * tau * tau * laplace((n - 1) % 3, i, j, k);
                    }

                    double delta = fabs(u[n % 3][i][j][k] - u_analytical(t, x, y, z));
                    if (delta > max_delta) max_delta = delta;
                }
            }
        }
        save_to_file(n);
    }

    return max_delta;
}

void parse_arguments(int argc, char* argv[], 
    double& L_X, double& L_Y, double& L_Z, 
    double& T, int& N, int& K) 
{
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        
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
            cout << "  -L VALUE        Set space size Lx=Ly=Lz=VALUE (default: 1.0, use 'pi' for π)" << endl;
            cout << "  -T VALUE        Total time T (default: 0.01)" << endl;
            cout << "  -N VALUE        Grid size N (default: 128)" << endl;
            cout << "  -K VALUE        Time steps K (default: 20)" << endl;
            exit(0);
        }
    }
}

int main(int argc, char* argv[]) {
    // TODO: Проверка устойчивости схемы

    // Размеры пространства и времени
    double L_X = 1.0;
    double L_Y = 1.0;
    double L_Z = 1.0;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;

    parse_arguments(argc, argv, L_X, L_Y, L_Z, T, N, K);

    auto begin = steady_clock::now();
    
    double max_delta = algorithm(L_X, L_Y, L_Z, T, N, K);
    
    auto end = steady_clock::now();
    auto running_time = duration_cast<milliseconds>(end - begin).count();
    cout << "Parameters: L_X=L_Y=L_Z=" << L_Z 
         << ", T=" << T << ", N=" << N << ", K=" << K << endl;
    cout << "Max delta: " << max_delta << endl;
    cout << "Running time: " << running_time << " ms" << endl;
    
    return 0;
}