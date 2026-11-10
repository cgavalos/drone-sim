#ifndef RENDER_HPP__
#define RENDER_HPP__

#include <SDL3/SDL_render.h>
#include <vector>
#include <Eigen/Core>

#include "main.hpp"

struct color {
	Uint8 r, g, b, a;
};

Eigen::Matrix4f perspective(
	float n, float f, float l, float r, float t, float b);

Eigen::Matrix4f simple_perspective(
	float near, float far, float vfov, float aspect_ratio);

Eigen::Matrix4f look_at(
	Eigen::Vector3f at, Eigen::Vector3f from, Eigen::Vector3f up);

void draw_lines(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &original_line_points,
	std::vector<SDL_FPoint> &transformed_line_points,
	Eigen::Matrix4f transform, color c);

void draw_craft(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &foil_points,
	std::vector<SDL_FPoint> &transformed_foil_points,
	std::vector<Eigen::Vector3f> const &cylinder_points,
	std::vector<SDL_FPoint> &transformed_cylinder_points,
	Eigen::Matrix4f world_to_screen, craft_layout<float> layout,
	Eigen::Matrix4f hull_to_world, color rudder_color,
	color daggerboard_color, color sail_color, color hull_color);

#endif