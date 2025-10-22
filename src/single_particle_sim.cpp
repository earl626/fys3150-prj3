
#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <fstream>
#include <string>
#include <filesystem>

#include "penning_trap.hpp"

using namespace std;

void print_usage(char* filename) {
    cerr << "Usage: " << filename << " <T> <n>\n";
    cerr << "Arguments:\n";
    cerr << "\tT: Total simulation time in micro seconds\n";
    cerr << "\tn: Number of integration steps\n";
}

int main(int argc, char* argv[]) {
    
    //
    // Reading cmd-arguments
    //
    
    if (argc != 3) {
        print_usage(argv[0]);
        return 1;
    }
    
    double T = atof(argv[1]);
    int n_steps = atoi(argv[2]);
    
    //
    // Configuration of specified setup
    //
    
    double q = 1.0;
    double m = 40.078;
    
    double B0 = 9.65e1;
    double V0 = 2.41e6;
    double d = 500.0;
    
    arma::vec r0 = {20.0, 0.0, 20.0};
    arma::vec v0 = {0.0, 25.0, 0.0};
    
    PenningTrap trap(B0, V0, d, T, n_steps, false, false);
    trap.add_particle(Particle(q, m, r0, v0));
    
    //
    // Output Variables
    //
    
    arma::vec t_values(n_steps, arma::fill::zeros);
    arma::vec r_num_z_values(n_steps, arma::fill::zeros);
    
    //
    // Integrating using RK4
    //
    
    while (!trap.finished()) {
        int i = trap.get_current_step();
        
        t_values[i] = trap.get_current_time();
        r_num_z_values[i] = trap.particles[0].r(2);
        
        trap.evolve_RK4();
    }
    
    //
    // Writing Output to CSV file
    //
    
    // Open file stream
    string file_name = "single_particle_z.csv";
    string folder_path = filesystem::exists("../output/") ? "../output/" : "output/";
    ofstream file(folder_path + file_name);
    while (!file.is_open()) {
        cout << "Enter path to output folder: ";
        std::getline(std::cin, folder_path);
        
        if (!folder_path.empty())
        {
            if (folder_path.back() != '/') {
                folder_path.push_back('/');
            }
            file.open(folder_path + file_name);
        }
    }
    
    file << setprecision(12) << scientific;
    
    // Write header
    file << "t_values,r_num_z_values\n";
    
    // Write data row by row
    for (int i = 0; i < n_steps; i++) {
        file << t_values(i) << "," << r_num_z_values(i) << "\n";
    }
    
    file.close();
    return 0;
}
