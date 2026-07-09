cmake_minimum_required(VERSION 3.10)
project(MolecularDynamicsEngine)

# Enforce C++17 and strict warnings. 
# -O3 tells the compiler to maximize speed. 
# -march=native tells the compiler to use your specific CPU's vector registers.
set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -Wall -Wextra -O3 -march=native")

include_directories(include)

# The primary MD simulation executable
add_executable(md_sim src/main.cpp src/physics.cpp)

# The asymptotic scaling benchmark executable
add_executable(benchmark_sim src/benchmark.cpp src/physics.cpp)