#ifndef MODELS_HPP__
#define MODELS_HPP__

#include <vector>
#include <Eigen/Core>
#include <SDL3/SDL_opengles2.h>

// Fits within a cube of unit side length, symmetric axis along z.
std::vector<Eigen::Vector3f> make_cylinder(int n_panels);

// Fits in a unit cube, chord along x, trailing edge at x=+1, z out of page
std::vector<Eigen::Vector3f> make_foil(int divisor);

// Makes unit cube
std::vector<Eigen::Vector3f> make_cube();

// Returns the top surface of the 0012 foil we have (maybe -H?)
std::vector<Eigen::Vector2d> foil_section();

struct vertex_data {
	GLfloat a_position[3];
	GLfloat a_normal[3];
	GLfloat a_color[4];
};

std::vector<vertex_data> make_normal_cylinder(
	int n_panels, float D, float L, Eigen::Vector4f color);

std::vector<vertex_data> make_foil(
	float chord, float span, Eigen::Vector4f color);

std::vector<vertex_data> make_normal_cube(
	float side_length, Eigen::Vector4f color);

/// @brief Returns a mesh for a plane with side length one centered around the
/// origin.
/// @param num_squares Number of divisions along each axis. For value 10, 200
/// triangles will be output.
/// @return
std::vector<vertex_data> make_plane(int num_squares, Eigen::Vector4f color);

#endif