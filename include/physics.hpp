#pragma once
#include <vector>
#include <cstddef>

namespace md {
    struct ParticleSystem {
        std::vector<double> x, y, z;
        std::vector<double> vx, vy, vz;
        std::vector<double> fx, fy, fz;
        std::vector<double> mass;

        // O(N) Spatial Hashing Grid arrays
        std::vector<int> head;
        std::vector<int> next;

        void reserve(size_t capacity) {
            x.reserve(capacity); y.reserve(capacity); z.reserve(capacity);
            vx.reserve(capacity); vy.reserve(capacity); vz.reserve(capacity);
            fx.reserve(capacity); fy.reserve(capacity); fz.reserve(capacity);
            mass.reserve(capacity);
            next.reserve(capacity);
        }
    };

    void calculateLJForce(double dx, double dy, double dz, 
                          double epsilon, double sigma, 
                          double& fx, double& fy, double& fz);

    void computeForces(ParticleSystem& system, double epsilon, double sigma, double box_size);

    void minimizeEnergy(ParticleSystem& system, double epsilon, double sigma, double box_size, int max_iter, double alpha, double d_max);

    void initializeTemperature(ParticleSystem& system, double target_temperature);

    // Upgraded: Diagnostic function to calculate K, U, T, and P
    void computeObservables(const ParticleSystem& system, double epsilon, double sigma, double box_size, 
                            double& kinetic, double& potential, double& temperature, double& pressure);

    void integrateStep(ParticleSystem& system, double dt, double epsilon, double sigma, double box_size);
}