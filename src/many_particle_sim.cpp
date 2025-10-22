#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <fstream>
#include <string>
#include <filesystem>
#include <random>
#include <omp.h>

#include "penning_trap.hpp"

using namespace std;

void print_usage(char* filename) {
    cerr << "Usage: " << filename << " <T> <omega_min> <omega_max> <n_omega_values> <filename> [options]\n"
         << "Arguments:\n"
         << "  T: Total simulation time in micro seconds\n"
         << "  omega_min: Minimum applied angular frequency\n"
         << "  omega_max: Maximum applied angular frequency\n"
         << "  n_omega_values: Angular frequency step count\n"
         << "  filename: output filename without extension\n"
         << "Options:\n"
         << "  --enable-interactions: Enable Coulomb interactions\n"
         << "  --enable-time-dependent-E: Enable time dependend field E\n"
         << "Example: \n"
         << "  " << filename << " 500.0 0.2 2.5 1024 resonance_scan --enable-time-dependent-E\n";
}

int main(int argc, char* argv[]) {
    
    arma::arma_rng::set_seed_random();
    
    //
    // Reading cmd-arguments
    //
    
    int min_argument_count = 6;
    if (argc < min_argument_count) {
        print_usage(argv[0]);
        return 1;
    }
    
    double T = atof(argv[1]);
    double omega_min = atof(argv[2]);
    double omega_max = atof(argv[3]);
    int n_omega_values = atoi(argv[4]);
    string file_name_prefix = argv[5];
    bool enable_interactions = false;
    bool enable_time_dependent_E = false;
    
    // Handle optional flags
    for (int i = min_argument_count; i < argc; i++) {
        string arg = argv[i];
        if (arg == "--enable-interactions") {
            enable_interactions = true;
        }
        else if (arg == "--enable-time-dependent-E") {
            enable_time_dependent_E = true;
        }
        else {
            print_usage(argv[0]);
            return 1;
        }
    }
    
    //
    // Determining the output folder
    //
    
    string folder_path = filesystem::exists("../output/") ? "../output/" : "output/";
    while (!filesystem::exists(folder_path)) {
        cout << "Enter path to output folder: ";
        getline(cin, folder_path);
        
        if (!folder_path.empty())
        {
            if (folder_path.back() != '/') {
                folder_path.push_back('/');
            }
        }
    }
    
    //
    // Configuration of specified setup
    //
    
    // Ca+ particles
    double q = 1.0;
    double m = 40.078;
    
    double B0 = 9.65e1;
    double V0 = 2.41e6;
    double d = 500.0;
    
    vector<double> f_amplitudes = {0.1, 0.4, 0.7};
    const arma::vec omega_values = arma::linspace(omega_min, omega_max, n_omega_values);
    
    int n_particles = 100; // Number of particles
    int n_steps = 32000;   // Number of RK4 simulation steps
    int n_run = 16;        // Number of run per frequency
    
    //
    // Simulate and Write output for the different f amplitudes
    //
    
    for (const double f : f_amplitudes) {
        string file_name = file_name_prefix + "_" + to_string(f) + ".csv";
        
        ofstream file(folder_path + file_name);
        file << setprecision(12) << scientific;
        file << "frequency,fraction_trapped\n";
        
        vector<double> fraction_trapped_avg(omega_values.n_elem, 0.0);
        
        #pragma omp parallel for
        for (arma::uword i = 0; i < omega_values.n_elem; i++) {
            // construct a thread‑local RNG
            mt19937_64 rng(1234 + omp_get_thread_num() + 7919 * i);
            
            const double omega_v = omega_values(i);
            double sum_fraction = 0.0;
            
            PenningTrap trap(B0, V0, d, T, n_steps,
                             enable_interactions, enable_time_dependent_E,
                             f, omega_v);
            // #pragma omp parallel for reduction(+:sum_fraction)
            for (int run = 0; run < n_run; run++) {
                trap.populate_random(n_particles, q, m, 0.1, 0.1, rng);
                
                while (!trap.finished()) {
                    trap.evolve_RK4();
                }
                
                sum_fraction += trap.fraction_trapped();
                trap.reset(); // Reusing trap for performance
            }
            fraction_trapped_avg[i] = sum_fraction / n_run; // Average Fraction
        }
        for (arma::uword i = 0; i < omega_values.n_elem; i++) {
            file << omega_values(i) << "," << fraction_trapped_avg[i] << "\n";
        }
        file.close();
    }
    return 0;
}
