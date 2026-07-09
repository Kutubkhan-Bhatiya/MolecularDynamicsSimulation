#include <iostream>
#include <chrono>
#include <iomanip>
#include <cmath>
#include "physics.hpp"

// A strict O(N^2) brute-force function injected solely for benchmark comparison.
void computeForcesON2(md::ParticleSystem& system, double epsilon, double sigma, double box_size) {
    size_t n_particles = system.x.size();
    for (size_t i = 0; i < n_particles; ++i) {
        system.fx[i] = 0.0; system.fy[i] = 0.0; system.fz[i] = 0.0;
    }
    for (size_t i = 0; i < n_particles; ++i) {
        for (size_t j = i + 1; j < n_particles; ++j) {
            double dx = system.x[i] - system.x[j];
            double dy = system.y[i] - system.y[j];
            double dz = system.z[i] - system.z[j];

            dx -= box_size * std::round(dx / box_size);
            dy -= box_size * std::round(dy / box_size);
            dz -= box_size * std::round(dz / box_size);

            double r_sq = dx*dx + dy*dy + dz*dz;
            if (r_sq < 1e-6) continue;

            double term_sq = (sigma * sigma) / r_sq;
            double term_6 = term_sq * term_sq * term_sq;
            double force_coeff = (24.0 * epsilon / r_sq) * (2.0 * term_6 * term_6 - term_6);

            double fx = force_coeff * dx;
            double fy = force_coeff * dy;
            double fz = force_coeff * dz;

            system.fx[i] += fx; system.fy[i] += fy; system.fz[i] += fz;
            system.fx[j] -= fx; system.fy[j] -= fy; system.fz[j] -= fz;
        }
    }
}

int main() {
    std::cout << "--- ASYMPTOTIC SCALING BENCHMARK ---\n";
    std::cout << std::setw(10) << "N" 
              << std::setw(20) << "O(N^2) Time [ms]" 
              << std::setw(20) << "O(N) Time [ms]" 
              << std::setw(15) << "Speedup (X)\n";
    std::cout << std::string(65, '-') << "\n";

    std::vector<int> N_values = {1000, 2000, 4000, 8000, 16000};
    double density = 1.0; 
    
    for (int N : N_values) {
        md::ParticleSystem particles;
        particles.reserve(N);
        
        // Keep density constant so the physics remains identical, expanding the box.
        double box_size = std::cbrt(N / density);

        for (int i = 0; i < N; ++i) {
            particles.x.push_back(static_cast<double>(rand()) / RAND_MAX * box_size);
            particles.y.push_back(static_cast<double>(rand()) / RAND_MAX * box_size);
            particles.z.push_back(static_cast<double>(rand()) / RAND_MAX * box_size);
            particles.vx.push_back(0.0); particles.vy.push_back(0.0); particles.vz.push_back(0.0);
            particles.fx.push_back(0.0); particles.fy.push_back(0.0); particles.fz.push_back(0.0);
            particles.mass.push_back(1.0);
            particles.next.push_back(-1);
        }

        // Benchmark O(N^2)
        auto start_n2 = std::chrono::high_resolution_clock::now();
        computeForcesON2(particles, 1.0, 1.0, box_size);
        auto end_n2 = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double, std::milli> time_n2 = end_n2 - start_n2;

        // Benchmark O(N) (Cell Linked-List)
        auto start_n = std::chrono::high_resolution_clock::now();
        md::computeForces(particles, 1.0, 1.0, box_size);
        auto end_n = std::chrono::high_resolution_clock::now();
        std::chrono::duration<double, std::milli> time_n = end_n - start_n;

        std::cout << std::setw(10) << N 
                  << std::setw(20) << std::fixed << std::setprecision(3) << time_n2.count() 
                  << std::setw(20) << time_n.count() 
                  << std::setw(15) << (time_n2.count() / time_n.count()) << "\n";
    }

    return 0;
}
