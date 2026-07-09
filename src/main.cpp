#include <iostream>
#include <chrono>
#include <iomanip> 
#include "physics.hpp"

int main() {
    md::ParticleSystem particles;
    int n_particles = 10648;
    particles.reserve(n_particles);

    auto add_particle = [&](double x, double y, double z) {
        particles.x.push_back(x); particles.y.push_back(y); particles.z.push_back(z);
        particles.vx.push_back(0.0); particles.vy.push_back(0.0); particles.vz.push_back(0.0);
        particles.fx.push_back(0.0); particles.fy.push_back(0.0); particles.fz.push_back(0.0);
        particles.mass.push_back(1.0); 
    };

    double box_size = 20.0;

    std::cout << "Generating N=1000 Simple Cubic Lattice...\n";
    int n_side = 22;
    double spacing = box_size / n_side;
    for (int i = 0; i < n_side; ++i) {
        for (int j = 0; j < n_side; ++j) {
            for (int k = 0; k < n_side; ++k) {
                add_particle((i + 0.5) * spacing, 
                             (j + 0.5) * spacing, 
                             (k + 0.5) * spacing);
            }
        }
    }

    double epsilon = 1.0;
    double sigma = 1.0;
    double dt = 0.005; 
    
    int max_iter = 1000;
    double alpha = 0.01;
    double d_max = 0.1;

    std::cout << "Running Steepest Descent Energy Minimization...\n";
    md::minimizeEnergy(particles, epsilon, sigma, box_size, max_iter, alpha, d_max);

    double target_temperature = 1.0; 
    md::initializeTemperature(particles, target_temperature);
    std::cout << "System Thermalized to T = " << target_temperature << "\n\n";

    md::computeForces(particles, epsilon, sigma, box_size);

    std::cout << "Starting Simulation Loop (100 steps). Checking Thermodynamics...\n";
    auto start_time = std::chrono::high_resolution_clock::now();

    for (int step = 1; step <= 100; ++step) {
        md::integrateStep(particles, dt, epsilon, sigma, box_size);
        
        // Print thermodynamic observables every 10 steps
        if (step % 10 == 0) {
            double K = 0.0, U = 0.0, T = 0.0, P = 0.0;
            md::computeObservables(particles, epsilon, sigma, box_size, K, U, T, P);
            double E = K + U;
            
            std::cout << std::fixed << std::setprecision(5);
            std::cout << "Step " << step 
                      << " | E: " << E 
                      << " | T: " << T 
                      << " | P: " << P << "\n";
        }
    }

    auto end_time = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> elapsed = end_time - start_time;
    
    std::cout << "\n--- CPU PROFILING ---\n";
    std::cout << "100 steps of N=1000 completed in " << elapsed.count() << " seconds.\n";
    std::cout << "Algorithm Time Complexity: O(N)\n";

    return 0;
}