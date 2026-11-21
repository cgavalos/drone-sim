#ifndef MODELS_HPP__
#define MODELS_HPP__

#include <vector>
#include <Eigen/Core>

std::vector<Eigen::Vector3f> make_cylinder(int n_panels);

// Fits in a unit cube, chord along x, trailing edge at x=+1, z out of page
std::vector<Eigen::Vector3f> make_foil(int divisor);

// Makes unit cube
std::vector<Eigen::Vector3f> make_cube();

// Returns the top surface of the 0012 foil we have (maybe -H?)
std::vector<Eigen::Vector2d> foil_section();

#endif