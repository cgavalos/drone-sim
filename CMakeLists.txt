cmake_minimum_required(VERSION 4.4)
project(DroneSimulator)

find_package(SDL3 REQUIRED CONFIG REQUIRED COMPONENTS SDL3-shared)
find_package(Eigen3 REQUIRED NO_MODULE)

add_executable(sim src/sim.cpp)
target_include_directories(sim PRIVATE include)
target_link_libraries(sim PRIVATE SDL3::SDL3 Eigen3::Eigen)
target_compile_options(sim PRIVATE -Wall -Wextra -Wpedantic -Werror 
    -Wold-style-cast)
