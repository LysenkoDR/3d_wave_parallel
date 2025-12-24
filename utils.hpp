// utils.hpp
// Утилиты для парсинга аргументов командной строки и вывода параметров

#include <iostream>
#include <string>
#include <cstdlib>
#include <cmath>

using namespace std;

/// @brief Парсинг аргументов командной строки
/// @param argc Количество аргументов
/// @param argv Массив аргументов
/// @param L Размер пространства
/// @param T Общее время 
/// @param N Размер сетки
/// @param K Количество временных шагов 
void parse_arguments(int argc, char* argv[], 
    double& L, double& T, int& N, int& K)
{
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        
        if (arg == "--L" && i + 1 < argc) {
            string value = argv[++i];
            if (value == "pi") {
                L = M_PI;
            } else {
                L = stod(value);
            }
        }
        else if (arg == "--N" && i + 1 < argc) {
            N = stoi(argv[++i]);
        }
        else if (arg == "--T" && i + 1 < argc) {
            T = stod(argv[++i]);
        }
        else if (arg == "--K" && i + 1 < argc) {
            K = stoi(argv[++i]);
        }
        else if (arg == "--help") {
            cout << "Usage: " << argv[0] << " [options]" << endl;
            cout << "Options:" << endl;
            cout << "  --L VALUE        Set space size (default: 1.0, use 'pi' for π)" << endl;
            cout << "  --N VALUE        Grid size (default: 128)" << endl;
            cout << "  --T VALUE        Total time (default: 0.01)" << endl;
            cout << "  --K VALUE        Time steps (default: 20)" << endl;
            exit(0);
        }
    }
}

/// @brief Парсинг аргументов командной строки для визуализации
/// @param argc Количество аргументов
/// @param argv Массив аргументов
/// @param L Размер пространства
/// @param T Общее время 
/// @param N Размер сетки
/// @param K Количество временных шагов 
/// @param output_dir Директория для вывода результатов 
void parse_arguments_vis(int argc, char* argv[], 
    double& L, double& T, int& N, int& K, std::string& output_dir)
{
    for (int i = 1; i < argc; i++) {
        string arg = argv[i];
        
        if (arg == "--L" && i + 1 < argc) {
            string value = argv[++i];
            if (value == "pi") {
                L = M_PI;
            } else {
                L = stod(value);
            }
        }
        else if (arg == "--N" && i + 1 < argc) {
            N = stoi(argv[++i]);
        }
        else if (arg == "--T" && i + 1 < argc) {
            T = stod(argv[++i]);
        }
        else if (arg == "--K" && i + 1 < argc) {
            K = stoi(argv[++i]);
        }
        else if (arg == "--output_dir" && i + 1 < argc) {
            output_dir = argv[++i];
        }
        else if (arg == "--help") {
            cout << "Usage: " << argv[0] << " [options]" << endl;
            cout << "Options:" << endl;
            cout << "  --L VALUE        Set space size (default: 1.0, use 'pi' for π)" << endl;
            cout << "  --N VALUE        Grid size (default: 128)" << endl;
            cout << "  --T VALUE        Total time (default: 0.01)" << endl;
            cout << "  --K VALUE        Time steps (default: 20)" << endl;
            cout << "  --output_dir PATH  Output directory for results" << endl;
            exit(0);
        }
    }
}

/// @brief  Вывод параметров выполнения
/// @param version Версия программы
/// @param L Размер пространства
/// @param T Общее время 
/// @param N Размер сетки
/// @param K Количество временных шагов 
/// @param max_delta Максимальная ошибка
/// @param running_time Время выполнения
void print_parameters(const std::string& version,
                     double L, double T, int N, int K,
                     double max_delta, double running_time)
{
    cout << version << endl;
    cout << "Parameters:" << endl;
    cout << "L=" << L << endl;
    cout << "N=" << N << endl;
    cout << "T=" << T << endl;
    cout << "K=" << K << endl;
    cout << "Max delta=" << max_delta << endl;
    cout << "Running time=" << running_time << endl;
}