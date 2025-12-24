// functions.hpp
// Частоиспользуемые функции для расчета

#include <vector>
#include <cmath>
#include <algorithm>
#include <functional>

using namespace std;

/// @brief Тип для 3D вектора
using Grid3D = std::vector<std::vector<std::vector<double>>>;

/// @brief Создание 3D вектора заданных размеров
/// @param nx Размер по x
/// @param ny Размер по y
/// @param nz Размер по z
/// @return 3D вектор, инициализированный нулями
inline Grid3D init_3d(int nx, int ny, int nz) {
    return Grid3D(nx, std::vector<std::vector<double>>(
            ny, std::vector<double>(nz, 0.0)));
}

/// @brief Аналитическое решение волнового уравнения
/// @param t Время
/// @param x Координата x
/// @param y Координата y
/// @param z Координата z
/// @param L_X Длина области по x
/// @param L_Y Длина области по y
/// @param L_Z Длина области по z
/// @param a_t Параметр a_t из таблицы
/// @return Значение аналитического решения
inline double u_analytical(
    double t, double x, double y, double z,
    double L_X, double L_Y, double L_Z, double a_t) {
    return sin(M_PI * x / L_X) *
           sin(M_PI * y / L_Y) *
           sin(M_PI * z / L_Z) *
           cos(a_t * t);
}

/// @brief Вычисление коэффициента для разностной схемы
/// @param L_X Длина области по x
/// @param L_Y Длина области по y
/// @param L_Z Длина области по z
/// @return Коэффициент coeff
inline double compute_coeff(double L_X, double L_Y, double L_Z) {
    return - M_PI * M_PI * (1.0/(L_X*L_X) + 1.0/(L_Y*L_Y) + 1.0/(L_Z*L_Z));
}

/// @brief Вычисление a_squared из таблицы
/// @param L_X Длина области по x
/// @param L_Y Длина области по y
/// @param L_Z Длина области по z
/// @return Параметр a^2
inline double compute_a_squared(double L_X, double L_Y, double L_Z) {
    return (L_X*L_X * L_Y*L_Y * L_Z*L_Z) / 
           (L_X*L_X*L_Y*L_Y + L_X*L_X*L_Z*L_Z + L_Y*L_Y*L_Z*L_Z);
}


