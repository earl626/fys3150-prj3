
#include <iostream>
#include <cstdlib>
#include <iomanip>
#include <fstream>
#include <string>
#include <filesystem>

#include "penning_trap.hpp"

using namespace std;

void print_usage(char* filename) {
    cerr << "Usage: " << filename << " <T> <n>\n"
         << "Arguments:\n"
         << "  T: Total simulation time in micro seconds\n"
         << "  n: Number of integration steps\n"
         << "Options:\n"
         << "  --enable-interactions: Enable Coulomb interactions\n"
         << "Example: \n"
         << "  " << filename << " 50 8000\n";
}

int main(int argc, char* argv[]) {
    
    //
    // Reading cmd-arguments
    //
    
    if (argc < 3) {
        print_usage(argv[0]);
        return 1;
    }
    
    double T = atof(argv[1]);
    int n_steps = atoi(argv[2]);
    bool enable_interactions = false;
    
    // Handle optional flags
    for (int i = 3; i < argc; i++) {
        string arg = argv[i];
        if (arg == "--enable-interactions") {
            enable_interactions = true;
        }
    }
    
    //
    // Configuration of specified setup
    //
    
    double q = 1.0;
    double m = 40.078;
    
    double B0 = 9.65e1;
    double V0 = 2.41e6;
    double d = 500.0;
    
    arma::vec r1 = {20.0, 0.0, 20.0};
    arma::vec v1 = {0.0, 25.0, 0.0};
    
    arma::vec r2 = {25.0, 25.0, 0.0};
    arma::vec v2 = {0.0, 40.0, 5.0};
    
    PenningTrap trap(B0, V0, d, T, n_steps, enable_interactions, false);
    trap.add_particle(Particle(q, m, r1, v1));
    trap.add_particle(Particle(q, m, r2, v2));
    
    //
    // Output Variables
    //
    
    arma::vec t_values(n_steps+1, arma::fill::zeros);
    arma::mat r1_num_values(3, n_steps+1, arma::fill::zeros);
    arma::mat v1_num_values(3, n_steps+1, arma::fill::zeros);
    arma::mat r2_num_values(3, n_steps+1, arma::fill::zeros);
    arma::mat v2_num_values(3, n_steps+1, arma::fill::zeros);
    
    //
    // Integrating using RK4
    //
    
    while (!trap.finished()) {
        int i = trap.get_current_step();
        
        t_values[i] = trap.get_current_time();
        r1_num_values.col(i) = trap.particles[0].r;
        v1_num_values.col(i) = trap.particles[0].v;
        r2_num_values.col(i) = trap.particles[1].r;
        v2_num_values.col(i) = trap.particles[1].v;
        
        trap.evolve_RK4();
    }
    
    //
    // Writing Output to CSV file
    //
    
    // Open file stream
    string file_name;
    if (enable_interactions) {
        file_name = "two_particles_with_coulomb.csv";
    }
    else {
        file_name = "two_particles_without_coulomb.csv";
    }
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
    file << "t_values,"
         << "r1_x,r1_y,r1_z,"
         << "r2_x,r2_y,r2_z,"
         << "v1_x,v1_y,v1_z,"
         << "v2_x,v2_y,v2_z\n";
    
    // Write data row by row
    for (int i = 0; i < n_steps; i++) {
        file << t_values(i) << ","
             << r1_num_values(0,i) << "," << r1_num_values(1,i) << "," << r1_num_values(2,i) << ","
             << r2_num_values(0,i) << "," << r2_num_values(1,i) << "," << r2_num_values(2,i) << ","
             << v1_num_values(0,i) << "," << v1_num_values(1,i) << "," << v1_num_values(2,i) << ","
             << v2_num_values(0,i) << "," << v2_num_values(1,i) << "," << v2_num_values(2,i) << "\n";
    }
    
    file.close();
    
    //////////////////////////////////////////////////////////////////////////////////////////////////////
    //
    // Comparison of analytical and numerical solutions
    //
    
    //
    // Calculating constants for analytical solution
    //
    
    double x0 = 20.0;
    double v0 = 25.0;
    double z0 = 20.0;
    
    double omega0 = q * B0 / m;
    double omegaz2 = 2 * q * V0 / (m * d * d);
    double omegaz = sqrt(omegaz2);
    
    double omega_plus  = (omega0 + sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    double omega_minus = (omega0 - sqrt(omega0*omega0 - 2*omegaz2)) / 2.0;
    
    double A_plus  = (v0 + omega_minus * x0) / (omega_minus - omega_plus);
    double A_minus = (-v0 - omega_plus * x0) / (omega_minus - omega_plus);
    
    //
    // Running simulation with different step counts
    //
    
    array<int, 4> time_step_counts = {4000, 8000, 16000, 32000};
    
    for (int n_steps : time_step_counts) {
        
        // forward_euler
        PenningTrap trap_fe(B0, V0, d, T, n_steps, false, false);
        trap_fe.add_particle(Particle(q, m, r1, v1));
        
        // RK4
        PenningTrap trap_rk4(B0, V0, d, T, n_steps, false, false);
        trap_rk4.add_particle(Particle(q, m, r1, v1));
        
        //
        // Output variables
        //
        
        arma::vec t_values(n_steps+1, arma::fill::zeros);
        arma::vec rel_err_fe_values(n_steps+1, arma::fill::zeros);
        arma::vec rel_err_rk4_values(n_steps+1, arma::fill::zeros);
        
        //
        // Integrating and calculating relative error for solutions
        //
        
        double dt = T/n_steps;
        for (int i = 0; i <= n_steps; i++) {
            double t = i * dt;
            
            // Calculate the analytical solution for r(t)
            complex<double> f = A_plus * exp(-1i * omega_plus * t) + A_minus * exp(-1i * omega_minus * t);
            arma::vec r_exact = {real(f), imag(f), z0 * cos(omegaz * t)};
            
            // Calculate the numerical solutions for r(t)
            arma::vec r_num_fe   = trap_fe.particles[0].r;
            arma::vec r_num_rk4   = trap_rk4.particles[0].r;
            
            // Storing the relative error
            t_values[i] = t;
            rel_err_fe_values[i] = arma::norm(r_exact - r_num_fe) / arma::norm(r_exact);
            rel_err_rk4_values[i] = arma::norm(r_exact - r_num_rk4) / arma::norm(r_exact);
            
            // Evolving the simulation
            trap_fe.evolve_forward_Euler();
            trap_rk4.evolve_RK4();
        }
        
        //
        // Write output to csv
        //
        
        // Open file stream
        file_name = "single_particle_analytical_rel_error_" + to_string(n_steps) + ".csv";
        file.open(folder_path + file_name);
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
        file << "t_values,rel_err_fe_values, rel_err_rk4_values\n";
        
        // Write data row by row
        for (int i = 0; i < n_steps; i++) {
            file << t_values(i) << "," << rel_err_fe_values(i) << "," << rel_err_rk4_values(i) << "\n";
        }
    
    file.close();        
        
    }
    
    return 0;
}
