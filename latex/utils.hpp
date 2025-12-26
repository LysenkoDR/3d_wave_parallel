// utils.hpp

#include <iostream>
#include <string>
#include <cstdlib>
#include <cmath>

using namespace std;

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
            cout << "  --L VALUE        Set space size (default: 1.0, use 'pi' for 3.14)" << endl;
            cout << "  --N VALUE        Grid size (default: 128)" << endl;
            cout << "  --T VALUE        Total time (default: 0.01)" << endl;
            cout << "  --K VALUE        Time steps (default: 20)" << endl;
            exit(0);
        }
    }
}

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
            cout << "  --L VALUE        Set space size (default: 1.0, use 'pi' for 3.14)" << endl;
            cout << "  --N VALUE        Grid size (default: 128)" << endl;
            cout << "  --T VALUE        Total time (default: 0.01)" << endl;
            cout << "  --K VALUE        Time steps (default: 20)" << endl;
            cout << "  --output_dir PATH  Output directory for results" << endl;
            exit(0);
        }
    }
}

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