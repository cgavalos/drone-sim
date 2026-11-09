cmake_minimum_required(VERSION 4.0)
project(DroneSimulator)

add_subdirectory("SDL")
add_subdirectory("eigen")

add_executable(sim src/main.cpp src/models.cpp src/render.cpp)
target_include_directories(sim PRIVATE include)
target_link_libraries(sim PRIVATE SDL3::SDL3 Eigen3::Eigen)
target_compile_options(sim PRIVATE -Wall -Wextra -Wpedantic -Werror)

option(EMSCRIPTEN "Use emscripten?" OFF)

if(EMSCRIPTEN)
    set(CMAKE_EXECUTABLE_SUFFIX ".html")
endif()