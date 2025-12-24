// main_openmp_mpi.cpp
// Параллельный вариант решения задачи с использованием OpenMP и MPI

#include <mpi.h>
#include <omp.h>
#include "utils.hpp"
#include "functions.hpp"

using namespace std;


double algorithm(double L, double T, int N, int K) 
{
    int rank, size;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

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

    double local_max_delta = 0.0;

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

    // Три 3D массива для временных срезов
    auto u0 = init_3d(N_x, N_y, N_z);
    auto u1 = init_3d(N_x, N_y, N_z);
    auto u2 = init_3d(N_x, N_y, N_z);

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

    // Инициализация начальных условий
    #pragma omp parallel for collapse(3)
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
                u0[i][j][k] = u_analytical(0, x, y, z);
            }
        }
    }

    // Функция обмена ячейками
    auto exchange = [&](const Grid3D& u) {
        // Обмен по x
        #pragma omp parallel for collapse(2)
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
        #pragma omp parallel for collapse(2)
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
        #pragma omp parallel for collapse(2)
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

    // Лапласиан с учётом ghost-ячеек 
    auto laplace = [&](const Grid3D& u, int i, int j, int k) {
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

    // Вычисление u^1
    exchange(u0);
    #pragma omp parallel for collapse(3) reduction(max:local_max_delta)
    for (int i = 0; i < N_x; ++i) {
        for (int j = 0; j < N_y; ++j) {
            for (int k = 0; k < N_z; ++k) {
                int gi = x_start + i;
                int gj = y_start + j;
                int gk = z_start + k;

                if (!(gi == 0 || gi == N || gj == 0 || gj == N || gk == 0 || gk == N)) {
                    u1[i][j][k] = u0[i][j][k] + (a_squared * tau * tau / 2.0) * coeff * u0[i][j][k];
                }
                double x = gi * h_x;
                double y = gj * h_y;
                double z = gk * h_z;
                double delta = fabs(u1[i][j][k] - u_analytical(tau, x, y, z));
                local_max_delta = max(local_max_delta, delta);
            }
        }
    }

    // Основной цикл по времени
    for (int n = 2; n <= K; ++n) {
        double t = n * tau;
        auto& u_prev = get_slice((n-1) % 3);
        exchange(u_prev);
        auto& u_prev2 = get_slice((n-2) % 3);
        auto& u_curr = get_slice(n % 3);
        #pragma omp parallel for collapse(3) reduction(max:local_max_delta)
        for (int i = 0; i < N_x; ++i) {
            for (int j = 0; j < N_y; ++j) {
                for (int k = 0; k < N_z; ++k) {
                    int gi = x_start + i;
                    int gj = y_start + j;
                    int gk = z_start + k;

                    if (!(gi == 0 || gi == N || gj == 0 || gj == N || gk == 0 || gk == N)) {
                        u_curr[i][j][k] = 2.0 * u_prev[i][j][k] - 
                                        u_prev2[i][j][k] + 
                                        a_squared * tau * tau * laplace(u_prev, i, j, k);
                    }
                    double x = gi * h_x;
                    double y = gj * h_y;
                    double z = gk * h_z;
                    double delta = fabs(u_curr[i][j][k] - u_analytical(t, x, y, z));
                    local_max_delta = max(local_max_delta, delta);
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


int main(int argc, char* argv[]) {
    MPI_Init(&argc, &argv);
    int rank;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);

    // Размеры пространства и времени
    double L = 1.0;
    double T = 0.01;
    // Количество итераций по пространству и времени (размер сетки)
    int N = 128;
    int K = 20;

    parse_arguments(argc, argv, L, T, N, K);

    double begin;
    if (rank == 0) begin = MPI_Wtime();
    double max_delta = algorithm(L, T, N, K);
    auto end = MPI_Wtime();

    auto running_time = end - begin;
    if (rank == 0) {
        print_parameters("OpenMP_MPI", L, T, N, K, max_delta, running_time);
    }
    
    MPI_Finalize();
    return 0;
}