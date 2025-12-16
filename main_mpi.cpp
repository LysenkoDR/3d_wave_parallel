// main_mpi.cpp
// Параллельный вариант решения задачи с использованием MPI

#include <mpi.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <iostream>
#include <vector>
#include <algorithm>
#include <string>

using namespace std;


double algorithm(
    double L_X, double L_Y, double L_Z, 
    double T, int N, int K) 
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Вычисляем шаги сетки
    double h_x = L_X / N;
    double h_y = L_Y / N;
    double h_z = L_Z / N;
    double tau = T / K;

    // Параметр из таблицы
    double a_squared = (L_X*L_X * L_Y*L_Y * L_Z*L_Z) / 
                      (L_X*L_X*L_Y*L_Y + L_X*L_X*L_Z*L_Z + L_Y*L_Y*L_Z*L_Z);
    double a_t = M_PI;

    // Декартова топология (все направления — не периодические)
    int dims[3] = {0, 0, 0};
    int periods[3] = {0, 0, 0};
    MPI_Dims_create(size, 3, dims);

    // Проверка: N должно делиться на число процессов по каждому измерению
    if (N % dims[0] != 0 || N % dims[1] != 0 || N % dims[2] != 0) {
        if (rank == 0) {
            cerr << "Error: N=" << N << " must be divisible by "
                 << dims[0] << " x " << dims[1] << " x " << dims[2] << endl;
        }
        MPI_Abort(MPI_COMM_WORLD, 1);
    }

    MPI_Comm cart_comm;
    MPI_Cart_create(MPI_COMM_WORLD, 3, dims, periods, 1, &cart_comm);

    int coords[3];
    MPI_Cart_coords(cart_comm, rank, 3, coords);

    int N_x = N / dims[0];
    int N_y = N / dims[1];
    int N_z = N / dims[2];

    int x_start = coords[0] * N_x;
    int y_start = coords[1] * N_y;
    int z_start = coords[2] * N_z;

    // Соседи по каждой оси
    int rank_x_n, rank_x_p, rank_y_n, rank_y_p, rank_z_n, rank_z_p;
    MPI_Cart_shift(cart_comm, 0, 1, &rank_x_n, &rank_x_p);
    MPI_Cart_shift(cart_comm, 1, 1, &rank_y_n, &rank_y_p);
    MPI_Cart_shift(cart_comm, 2, 1, &rank_z_n, &rank_z_p);

    // Буферы для ghost-ячеек
    vector<double> s_neg_x(N_y * N_z), r_neg_x(N_y * N_z);
    vector<double> s_pos_x(N_y * N_z), r_pos_x(N_y * N_z);
    vector<double> s_neg_y(N_x * N_z), r_neg_y(N_x * N_z);
    vector<double> s_pos_y(N_x * N_z), r_pos_y(N_x * N_z);
    vector<double> s_neg_z(N_x * N_y), r_neg_z(N_x * N_y);
    vector<double> s_pos_z(N_x * N_y), r_pos_z(N_x * N_y);

    // Три временных слоя
    auto init3D = [&](int nx, int ny, int nz) {
        return vector<vector<vector<double>>>(nx,
               vector<vector<double>>(ny,
                   vector<double>(nz, 0.0)));
    };

    auto u0 = init3D(N_x, N_y, N_z);
    auto u1 = init3D(N_x, N_y, N_z);
    auto u2 = init3D(N_x, N_y, N_z);

    auto get = [&](int mod) -> vector<vector<vector<double>>>& {
        if (mod == 0) return u0;
        if (mod == 1) return u1;
        return u2;
    };

    // Аналитическая функция
    auto u_analytical = [&](double t, double x, double y, double z) {
        return sin(M_PI * x / L_X) *
               sin(M_PI * y / L_Y) *
               sin(M_PI * z / L_Z) *
               cos(a_t * t);
    };

    double coeff = - M_PI * M_PI * (1.0/(L_X*L_X) + 1.0/(L_Y*L_Y) + 1.0/(L_Z*L_Z));

    // === Инициализация u0 ===
    for (int i = 0; i < N_x; ++i) {
        for (int j = 0; j < N_y; ++j) {
            for (int k = 0; k < N_z; ++k) {
                int gi = x_start + i;
                int gj = y_start + j;
                int gk = z_start + k;

                // Граничные узлы уже 0 по умолчанию
                if (gi == 0 || gi == N || gj == 0 || gj == N || gk == 0 || gk == N) {
                    continue;
                }

                double x = gi * h_x;
                double y = gj * h_y;
                double z = gk * h_z;
                get(0)[i][j][k] = u_analytical(0, x, y, z);
            }
        }
    }

    // === Функция обмена ячейками ===
    auto exchange = [&](const vector<vector<vector<double>>>& u) {
        // Обмен по x
        for (int j = 0; j < N_y; ++j)
            for (int k = 0; k < N_z; ++k) {
                s_neg_x[j * N_z + k] = u[0][j][k];
                s_pos_x[j * N_z + k] = u[N_x - 1][j][k];
            }
        MPI_Sendrecv(s_neg_x.data(), N_y * N_z, MPI_DOUBLE, rank_x_n, 1,
                     r_pos_x.data(), N_y * N_z, MPI_DOUBLE, rank_x_p, 1, cart_comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(s_pos_x.data(), N_y * N_z, MPI_DOUBLE, rank_x_p, 2,
                     r_neg_x.data(), N_y * N_z, MPI_DOUBLE, rank_x_n, 2, cart_comm, MPI_STATUS_IGNORE);

        // Обмен по y
        for (int i = 0; i < N_x; ++i)
            for (int k = 0; k < N_z; ++k) {
                s_neg_y[i * N_z + k] = u[i][0][k];
                s_pos_y[i * N_z + k] = u[i][N_y - 1][k];
            }
        MPI_Sendrecv(s_neg_y.data(), N_x * N_z, MPI_DOUBLE, rank_y_n, 3,
                     r_pos_y.data(), N_x * N_z, MPI_DOUBLE, rank_y_p, 3, cart_comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(s_pos_y.data(), N_x * N_z, MPI_DOUBLE, rank_y_p, 4,
                     r_neg_y.data(), N_x * N_z, MPI_DOUBLE, rank_y_n, 4, cart_comm, MPI_STATUS_IGNORE);

        // Обмен по z
        for (int i = 0; i < N_x; ++i)
            for (int j = 0; j < N_y; ++j) {
                s_neg_z[i * N_y + j] = u[i][j][0];
                s_pos_z[i * N_y + j] = u[i][j][N_z - 1];
            }
        MPI_Sendrecv(s_neg_z.data(), N_x * N_y, MPI_DOUBLE, rank_z_n, 5,
                     r_pos_z.data(), N_x * N_y, MPI_DOUBLE, rank_z_p, 5, cart_comm, MPI_STATUS_IGNORE);
        MPI_Sendrecv(s_pos_z.data(), N_x * N_y, MPI_DOUBLE, rank_z_p, 6,
                     r_neg_z.data(), N_x * N_y, MPI_DOUBLE, rank_z_n, 6, cart_comm, MPI_STATUS_IGNORE);
    };

    // === Лапласиан с учётом ghost-ячеек ===
    auto laplace = [&](const vector<vector<vector<double>>>& u, int i, int j, int k) {
        double nx = (i == 0) ? r_neg_x[j * N_z + k] : u[i-1][j][k];
        double px = (i == N_x-1) ? r_pos_x[j * N_z + k] : u[i+1][j][k];
        double ny = (j == 0) ? r_neg_y[i * N_z + k] : u[i][j-1][k];
        double py = (j == N_y-1) ? r_pos_y[i * N_z + k] : u[i][j+1][k];
        double nz = (k == 0) ? r_neg_z[i * N_y + j] : u[i][j][k-1];
        double pz = (k == N_z-1) ? r_pos_z[i * N_y + j] : u[i][j][k+1];

        return (nx - 2*u[i][j][k] + px) / (h_x*h_x) +
               (ny - 2*u[i][j][k] + py) / (h_y*h_y) +
               (nz - 2*u[i][j][k] + pz) / (h_z*h_z);
    };

    // === Вычисление u1 ===
    double local_max_delta = 0.0;
    exchange(u0);
    for (int i = 0; i < N_x; ++i) {
        for (int j = 0; j < N_y; ++j) {
            for (int k = 0; k < N_z; ++k) {
                int gi = x_start + i;
                int gj = y_start + j;
                int gk = z_start + k;

                if (gi == 0 || gi == N || gj == 0 || gj == N || gk == 0 || gk == N) {
                    get(1)[i][j][k] = 0.0;
                } else {
                    double x = gi * h_x;
                    double y = gj * h_y;
                    double z = gk * h_z;
                    double exact1 = u_analytical(tau, x, y, z);
                    double lap = laplace(u0, i, j, k);
                    get(1)[i][j][k] = get(0)[i][j][k] + (a_squared * tau * tau / 2.0) * coeff * get(0)[i][j][k];
                    local_max_delta = max(local_max_delta, fabs(get(1)[i][j][k] - exact1));
                }
            }
        }
    }

    // === Основной цикл по времени (n = 2..K) ===
    for (int n = 2; n <= K; ++n) {
        double t = n * tau;
        auto& prev = get((n-1) % 3);
        exchange(prev);

        auto& curr = get(n % 3);
        auto& prev2 = get((n-2) % 3);

        for (int i = 0; i < N_x; ++i) {
            for (int j = 0; j < N_y; ++j) {
                for (int k = 0; k < N_z; ++k) {
                    int gi = x_start + i;
                    int gj = y_start + j;
                    int gk = z_start + k;

                    if (gi == 0 || gi == N || gj == 0 || gj == N || gk == 0 || gk == N) {
                        curr[i][j][k] = 0.0;
                    } else {
                        double x = gi * h_x;
                        double y = gj * h_y;
                        double z = gk * h_z;
                        double lap = laplace(prev, i, j, k);
                        curr[i][j][k] = 2.0 * prev[i][j][k] - prev2[i][j][k] +
                                        a_squared * tau * tau * lap;
                        local_max_delta = max(local_max_delta, fabs(curr[i][j][k] - u_analytical(t, x, y, z)));
                    }
                }
            }
        }
    }
    // Сбор глобальной максимальной ошибки
    double max_delta = 0.0;
    MPI_Reduce(&local_max_delta, &max_delta, 1, MPI_DOUBLE, MPI_MAX, 0, MPI_COMM_WORLD);

    MPI_Comm_free(&cart_comm);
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
        else if (arg == "-N" && i + 1 < argc) {
            N = stoi(argv[++i]);
        }
        else if (arg == "-T" && i + 1 < argc) {
            T = stod(argv[++i]);
        }
        else if (arg == "-K" && i + 1 < argc) {
            K = stoi(argv[++i]);
        }
        else if (arg == "-help") {
            cout << "Usage: " << argv[0] << " [options]" << endl;
            cout << "Options:" << endl;
            cout << "  -L VALUE        Set space size Lx=Ly=Lz=VALUE (default: 1.0, use 'pi' for π)" << endl;
            cout << "  -N VALUE        Grid size N (default: 128)" << endl;
            cout << "  -T VALUE        Total time T (default: 0.01)" << endl;
            cout << "  -K VALUE        Time steps K (default: 20)" << endl;
            exit(0);
        }
    }
}

int main(int argc, char* argv[]) {
    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Размеры пространства и времени
    double L_X = 1.0;
    double L_Y = 1.0;
    double L_Z = 1.0;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;

    parse_arguments(argc, argv, L_X, L_Y, L_Z, T, N, K);

    double begin;
    if (rank == 0) begin = MPI_Wtime();
    
    double max_delta = algorithm(L_X, L_Y, L_Z, T, N, K);
    
    auto end = MPI_Wtime();
    auto running_time = end - begin;
    if (rank == 0) {
        cout << "MPI" << endl;
        cout << "Parameters:" << endl;
        cout << "L_X=L_Y=L_Z=" << L_Z << endl;
        cout << "N=" << N << endl;
        cout << "T=" << T << endl;
        cout << "K=" << K << endl;
        cout << "Max delta=" << max_delta << endl;
        cout << "Running time=" << running_time << endl;
    }
    
    MPI_Finalize();
    return 0;
}