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

// Функция для сохранения значений функции
void save_function_values(int time_step, const vector<vector<vector<double>>>& slice, int N, const string& base_dir) {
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
void save_error_values(int time_step, const vector<vector<vector<double>>>& error_slice, int N, const string& base_dir) {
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

double algorithm(double L_X, double L_Y, double L_Z, 
    double T, int N, int K, const string& output_dir) 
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

    // Три 3D массива для временных срезов (u0, u1, u2)
    vector<vector<vector<double>>> u0(N + 1,
        vector<vector<double>>(N + 1,
            vector<double>(N + 1, 0.0)));
    vector<vector<vector<double>>> u1 = u0;
    vector<vector<vector<double>>> u2 = u0;

    // получить ссылку на нужный 3D-срез по n mod 3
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
    vector<vector<vector<double>>> delta_slice(N + 1,
        vector<vector<double>>(N + 1,
            vector<double>(N + 1, 0.0)));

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
                delta_slice[i][j][k] = delta;
                if (delta > max_delta) max_delta = delta;
            }
        }
    }
    save_function_values(0, get_slice(0), N, output_dir);
    save_error_values(0, delta_slice, N, output_dir);

    // Вычисление u^1 по формуле (12)
    vector<vector<vector<double>>> delta_slice1 = delta_slice;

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
                delta_slice1[i][j][k] = delta;
                if (delta > max_delta) max_delta = delta;
            }
        }
    }
    save_function_values(1, get_slice(1), N, output_dir);
    save_error_values(1, delta_slice1, N, output_dir);

    // Основной цикл по времени
    for (int n = 2; n <= K; n++) {
        double t = n * tau;
        
        // подготовим delta для текущего среза
        vector<vector<vector<double>>> delta_curr(N + 1,
            vector<vector<double>>(N + 1,
                vector<double>(N + 1, 0.0)));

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
                    delta_curr[i][j][k] = delta;
                    if (delta > max_delta) max_delta = delta;
                }
            }
        }
        save_function_values(n, get_slice(n % 3), N, output_dir);
        save_error_values(n, delta_curr, N, output_dir);
    }

    return max_delta;
}

void parse_arguments(int argc, char* argv[], 
    double& L_X, double& L_Y, double& L_Z, 
    double& T, int& N, int& K, string& output_dir) 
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
        else if (arg == "-N" && i + 1 < argc) {
            N = stoi(argv[++i]);
        }
        else if (arg == "-T" && i + 1 < argc) {
            T = stod(argv[++i]);
        }
        else if (arg == "-K" && i + 1 < argc) {
            K = stoi(argv[++i]);
        }
        else if (arg == "-output_dir" && i + 1 < argc) {
            output_dir = argv[++i];
        }
        else if (arg == "-help") {
            cout << "Usage: " << argv[0] << " [options]" << endl;
            cout << "Options:" << endl;
            cout << "  -L VALUE        Set space size Lx=Ly=Lz=VALUE (default: 1.0, use 'pi' for π)" << endl;
            cout << "  -N VALUE        Grid size N (default: 128)" << endl;
            cout << "  -T VALUE        Total time T (default: 0.01)" << endl;
            cout << "  -K VALUE        Time steps K (default: 20)" << endl;
            cout << "  -output_dir PATH  Output directory for results" << endl;
            exit(0);
        }
    }
}

int main(int argc, char* argv[]) {

    // Размеры пространства и времени
    double L_X = 1;
    double L_Y = 1;
    double L_Z = 1;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;
    string output_dir = "";

    parse_arguments(argc, argv, L_X, L_Y, L_Z, T, N, K, output_dir);

    auto begin = steady_clock::now();
    
    double max_delta = algorithm(L_X, L_Y, L_Z, T, N, K, output_dir);
    
    auto end = steady_clock::now();
    auto running_time = duration_cast<milliseconds>(end - begin).count();
    cout << "Visualize" << endl;
    cout << "Parameters:" << endl;
    cout << "L_X=L_Y=L_Z=" << L_Z << endl;
    cout << "N=" << N << endl;
    cout << "T=" << T << endl;
    cout << "K=" << K << endl;
    cout << "Max delta=" << max_delta << endl;
    cout << "Running time=" << running_time << endl;
    
    return 0;
}