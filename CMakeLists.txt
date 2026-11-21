cmake_minimum_required(VERSION 4.0)
project(DroneSimulator)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/$<CONFIGURATION>")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/$<CONFIGURATION>")

add_subdirectory(SDL EXCLUDE_FROM_ALL)
add_subdirectory(eigen)

find_package(OpenGL COMPONENTS OpenGL GLES2)

add_executable(sim src/main.cpp src/models.cpp src/render.cpp)
target_include_directories(sim PRIVATE include)
target_link_libraries(sim PRIVATE SDL3::SDL3 Eigen3::Eigen)
target_compile_options(sim PRIVATE 
    -Wall -Wextra -Wpedantic -Werror 
    -O3 
    -sSTRICT
    -flto)
target_compile_features(sim PUBLIC cxx_std_23)
set(CMAKE_EXECUTABLE_SUFFIX ".html")