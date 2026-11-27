cmake_minimum_required(VERSION 4.0)
project(DroneSimulator)

set(CMAKE_RUNTIME_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/$<CONFIGURATION>")
set(CMAKE_LIBRARY_OUTPUT_DIRECTORY "${CMAKE_BINARY_DIR}/$<CONFIGURATION>")

add_subdirectory(eigen)

# add_subdirectory(SDL EXCLUDE_FROM_ALL)

# find_package(OpenGL COMPONENTS OpenGL GLES2)

# add_executable(sim src/main.cpp src/models.cpp src/eigen_util.cpp)
# target_include_directories(sim PRIVATE include)
# target_link_libraries(sim PRIVATE SDL3::SDL3 Eigen3::Eigen)
# target_compile_options(sim PRIVATE 
#     -Wall -Wextra -Wpedantic -Werror 
#     -O3 
#     -sSTRICT
#     -flto)
# target_compile_features(sim PUBLIC cxx_std_23)
# set(CMAKE_EXECUTABLE_SUFFIX ".html")

# add_executable(test src/test.cpp)
# target_include_directories(test PRIVATE include)
# target_link_libraries(test PRIVATE Eigen3::Eigen)
# target_compile_options(test PRIVATE -Wall -Wextra -Wpedantic -Werror -g3 -O0)
# target_compile_features(test PUBLIC cxx_std_23)

# add_executable(checkup_dbg src/checkup.cpp src/models.cpp)
# target_include_directories(checkup_dbg PRIVATE include)
# target_link_libraries(checkup_dbg PRIVATE Eigen3::Eigen)
# target_compile_options(checkup_dbg PRIVATE -Wall -Wextra -Wpedantic -Werror -g3 -O0)
# target_compile_features(checkup_dbg PUBLIC cxx_std_23)

add_executable(checkup src/checkup.cpp src/models.cpp)
target_include_directories(checkup PRIVATE include)
target_link_libraries(checkup PRIVATE Eigen3::Eigen)
target_compile_options(checkup PRIVATE -Wall -Wextra -Wpedantic -Werror -g3 -O3)
target_compile_features(checkup PUBLIC cxx_std_23)