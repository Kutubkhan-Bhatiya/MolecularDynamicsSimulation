#include "physics.hpp"
#include <cmath> 
#include <random> 

namespace md {
    void calculateLJForce(double dx, double dy, double dz, 
                          double epsilon, double sigma, 
                          double& fx, double& fy, double& fz) {
        
        double r_sq = dx*dx + dy*dy + dz*dz;
        if (r_sq < 1e-6) return;

        double sigma_sq = sigma * sigma;
        double term_sq = sigma_sq / r_sq;
        double term_6 = term_sq * term_sq * term_sq;
        double term_12 = term_6 * term_6;

        double force_coeff = (24.0 * epsilon / r_sq) * (2.0 * term_12 - term_6);

        fx = force_coeff * dx;
        fy = force_coeff * dy;
        fz = force_coeff * dz;
    }

    void computeForces(ParticleSystem& system, double epsilon, double sigma, double box_size) {
        size_t n_particles = system.x.size();

        for (size_t i = 0; i < n_particles; ++i) {
            system.fx[i] = 0.0;
            system.fy[i] = 0.0;
            system.fz[i] = 0.0;
        }

        double r_cut = 2.5 * sigma;
        double r_cut_sq = r_cut * r_cut;
        int M = std::floor(box_size / r_cut);
        double cell_width = box_size / M;

        system.head.assign(M * M * M, -1);
        system.next.assign(n_particles, -1);

        for (size_t i = 0; i < n_particles; ++i) {
            int cx = (int)std::floor(system.x[i] / cell_width) % M;
            if (cx < 0) cx += M; 
            int cy = (int)std::floor(system.y[i] / cell_width) % M;
            if (cy < 0) cy += M;
            int cz = (int)std::floor(system.z[i] / cell_width) % M;
            if (cz < 0) cz += M;

            int c = cx + cy * M + cz * M * M;
            
            system.next[i] = system.head[c];
            system.head[c] = i;
        }

        double inv_box = 1.0 / box_size;

        for (int cx = 0; cx < M; ++cx) {
         for (int cy = 0; cy < M; ++cy) {
          for (int cz = 0; cz < M; ++cz) {
            int c = cx + cy * M + cz * M * M;
            int i = system.head[c];

            while (i != -1) {
                for (int dx = -1; dx <= 1; ++dx) {
                 for (int dy = -1; dy <= 1; ++dy) {
                  for (int dz = -1; dz <= 1; ++dz) {
                    
                    int ncx = (cx + dx + M) % M;
                    int ncy = (cy + dy + M) % M;
                    int ncz = (cz + dz + M) % M;
                    int nc = ncx + ncy * M + ncz * M * M;

                    int j = system.head[nc];
                    while (j != -1) {
                        if (i < j) {
                            double dx_pos = system.x[i] - system.x[j];
                            double dy_pos = system.y[i] - system.y[j];
                            double dz_pos = system.z[i] - system.z[j];

                            // OPTIMIZED: Minimum Image Convention
                            dx_pos -= box_size * std::floor(dx_pos * inv_box + 0.5);
                            dy_pos -= box_size * std::floor(dy_pos * inv_box + 0.5);
                            dz_pos -= box_size * std::floor(dz_pos * inv_box + 0.5);

                            double r_sq = dx_pos*dx_pos + dy_pos*dy_pos + dz_pos*dz_pos;
                            
                            if (r_sq < r_cut_sq && r_sq > 1e-6) {
                                double fx = 0.0, fy = 0.0, fz = 0.0;
                                calculateLJForce(dx_pos, dy_pos, dz_pos, epsilon, sigma, fx, fy, fz);

                                system.fx[i] += fx;
                                system.fy[i] += fy;
                                system.fz[i] += fz;

                                system.fx[j] -= fx;
                                system.fy[j] -= fy;
                                system.fz[j] -= fz;
                            }
                        }
                        j = system.next[j]; 
                    }
                  }
                 }
                }
                i = system.next[i]; 
            }
          }
         }
        }
    }

    void minimizeEnergy(ParticleSystem& system, double epsilon, double sigma, double box_size, int max_iter, double alpha, double d_max) {
        size_t n_particles = system.x.size();
        double d_max_sq = d_max * d_max; 

        for (int iter = 0; iter < max_iter; ++iter) {
            computeForces(system, epsilon, sigma, box_size);

            for (size_t i = 0; i < n_particles; ++i) {
                double dx = alpha * system.fx[i];
                double dy = alpha * system.fy[i];
                double dz = alpha * system.fz[i];

                double disp_sq = dx * dx + dy * dy + dz * dz;
                
                if (disp_sq > d_max_sq) {
                    double scale = d_max / std::sqrt(disp_sq);
                    dx *= scale;
                    dy *= scale;
                    dz *= scale;
                }

                system.x[i] += dx;
                system.y[i] += dy;
                system.z[i] += dz;

                system.x[i] -= box_size * std::floor(system.x[i] / box_size);
                system.y[i] -= box_size * std::floor(system.y[i] / box_size);
                system.z[i] -= box_size * std::floor(system.z[i] / box_size);
            }
        }

        for (size_t i = 0; i < n_particles; ++i) {
            system.vx[i] = 0.0;
            system.vy[i] = 0.0;
            system.vz[i] = 0.0;
        }
    }

    void initializeTemperature(ParticleSystem& system, double target_temperature) {
        size_t n_particles = system.x.size();
        if (n_particles == 0) return;

        std::mt19937 generator(42); 
        
        double sum_vx = 0.0, sum_vy = 0.0, sum_vz = 0.0;
        double total_mass = 0.0;

        for (size_t i = 0; i < n_particles; ++i) {
            double stddev = std::sqrt(target_temperature / system.mass[i]);
            std::normal_distribution<double> dist(0.0, stddev);

            system.vx[i] = dist(generator);
            system.vy[i] = dist(generator);
            system.vz[i] = dist(generator);

            sum_vx += system.vx[i] * system.mass[i];
            sum_vy += system.vy[i] * system.mass[i];
            sum_vz += system.vz[i] * system.mass[i];
            total_mass += system.mass[i];
        }

        double com_vx = sum_vx / total_mass;
        double com_vy = sum_vy / total_mass;
        double com_vz = sum_vz / total_mass;

        for (size_t i = 0; i < n_particles; ++i) {
            system.vx[i] -= com_vx;
            system.vy[i] -= com_vy;
            system.vz[i] -= com_vz;
        }
    }

    void computeObservables(const ParticleSystem& system, double epsilon, double sigma, double box_size, 
                            double& kinetic, double& potential, double& temperature, double& pressure) {
        kinetic = 0.0;
        potential = 0.0;
        double virial = 0.0;
        size_t n_particles = system.x.size();
        double V = box_size * box_size * box_size;

        for (size_t i = 0; i < n_particles; ++i) {
            double v2 = system.vx[i]*system.vx[i] + system.vy[i]*system.vy[i] + system.vz[i]*system.vz[i];
            kinetic += 0.5 * system.mass[i] * v2;
        }
        temperature = (2.0 * kinetic) / (3.0 * n_particles);

        double r_cut = 2.5 * sigma;
        double r_cut_sq = r_cut * r_cut;
        double term_sq_cut = (sigma * sigma) / r_cut_sq;
        double term_6_cut = term_sq_cut * term_sq_cut * term_sq_cut;
        double term_12_cut = term_6_cut * term_6_cut;
        double u_cut = 4.0 * epsilon * (term_12_cut - term_6_cut);

        int M = std::floor(box_size / r_cut);
        double sigma_sq = sigma * sigma;
        double inv_box = 1.0 / box_size;

        for (int cx = 0; cx < M; ++cx) {
         for (int cy = 0; cy < M; ++cy) {
          for (int cz = 0; cz < M; ++cz) {
            int c = cx + cy * M + cz * M * M;
            int i = system.head[c];

            while (i != -1) {
                for (int dx = -1; dx <= 1; ++dx) {
                 for (int dy = -1; dy <= 1; ++dy) {
                  for (int dz = -1; dz <= 1; ++dz) {
                    
                    int ncx = (cx + dx + M) % M;
                    int ncy = (cy + dy + M) % M;
                    int ncz = (cz + dz + M) % M;
                    int nc = ncx + ncy * M + ncz * M * M;

                    int j = system.head[nc];
                    while (j != -1) {
                        if (i < j) {
                            double dx_pos = system.x[i] - system.x[j];
                            double dy_pos = system.y[i] - system.y[j];
                            double dz_pos = system.z[i] - system.z[j];

                            // OPTIMIZED: Minimum Image Convention
                            dx_pos -= box_size * std::floor(dx_pos * inv_box + 0.5);
                            dy_pos -= box_size * std::floor(dy_pos * inv_box + 0.5);
                            dz_pos -= box_size * std::floor(dz_pos * inv_box + 0.5);

                            double r_sq = dx_pos*dx_pos + dy_pos*dy_pos + dz_pos*dz_pos;
                            
                            if (r_sq < r_cut_sq && r_sq > 1e-6) {
                                double term_sq = sigma_sq / r_sq;
                                double term_6 = term_sq * term_sq * term_sq;
                                double term_12 = term_6 * term_6;

                                potential += 4.0 * epsilon * (term_12 - term_6) - u_cut;
                                virial += 24.0 * epsilon * (2.0 * term_12 - term_6);
                            }
                        }
                        j = system.next[j];
                    }
                  }
                 }
                }
                i = system.next[i];
            }
          }
         }
        }

        pressure = (n_particles * temperature) / V + (virial) / (3.0 * V);
    }

    void integrateStep(ParticleSystem& system, double dt, double epsilon, double sigma, double box_size) {
        size_t n_particles = system.x.size();

        for (size_t i = 0; i < n_particles; ++i) {
            double ax = system.fx[i] / system.mass[i];
            double ay = system.fy[i] / system.mass[i];
            double az = system.fz[i] / system.mass[i];

            system.vx[i] += 0.5 * ax * dt;
            system.vy[i] += 0.5 * ay * dt;
            system.vz[i] += 0.5 * az * dt;

            system.x[i] += system.vx[i] * dt;
            system.y[i] += system.vy[i] * dt;
            system.z[i] += system.vz[i] * dt;

            system.x[i] -= box_size * std::floor(system.x[i] / box_size);
            system.y[i] -= box_size * std::floor(system.y[i] / box_size);
            system.z[i] -= box_size * std::floor(system.z[i] / box_size);
        }

        computeForces(system, epsilon, sigma, box_size);

        for (size_t i = 0; i < n_particles; ++i) {
            double ax = system.fx[i] / system.mass[i];
            double ay = system.fy[i] / system.mass[i];
            double az = system.fz[i] / system.mass[i];

            system.vx[i] += 0.5 * ax * dt;
            system.vy[i] += 0.5 * ay * dt;
            system.vz[i] += 0.5 * az * dt;
        }
    }
}