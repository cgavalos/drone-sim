#include "render.hpp"

#include <Eigen/Geometry>

Eigen::Matrix4f perspective(float n, float f, float w, float h)
{
	Eigen::Matrix4f mat;
	mat << 2 * n / w, 0, 0, 0, //
		0, 2 * n / h, 0, 0, //
		0, 0, (f + n) / (f - n), -2 * f * n / (f - n), //
		0, 0, 1, 0;
	return mat;
}

Eigen::Matrix4f simple_perspective(
	float near, float far, float vfov, float aspect_ratio)
{
	float tanv = std::tan(vfov * (M_PI / 180) / 2);
	float h = 2 * near * tanv;
	float w = 2 * near * aspect_ratio * tanv;

	return perspective(near, far, w, h);
}

Eigen::Matrix4f look_at(
	Eigen::Vector3f at, Eigen::Vector3f from, Eigen::Vector3f up)
{
	auto f = (at - from).normalized();
	auto r = f.cross(up).normalized();
	auto u = r.cross(f).normalized();

	Eigen::Matrix4f camera_to_world;
	camera_to_world << r.x(), f.x(), u.x(), 0, //
		r.y(), f.y(), u.y(), 0, //
		r.z(), f.z(), u.z(), 0, //
		0, 0, 0, 1;

	Eigen::Matrix4f trans;
	trans << 1, 0, 0, -from.x(), //
		0, 1, 0, -from.y(), //
		0, 0, 1, -from.z(), //
		0, 0, 0, 1;

	return camera_to_world.transpose() * trans;

	// Eigen::Matrix4f ret;
	// ret << r.x(), r.y(), r.z(), -from.x(),
	// 	   f.x(), f.y(), f.z(), -from.y(),
	// 	   u.x(), u.y(), u.z(), -from.z(),
	// 	   0, 0, 0, 1;
	// return ret;
}

void draw_lines(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &original_line_points,
	std::vector<SDL_FPoint> &transformed_line_points,
	Eigen::Matrix4f transform, color c)
{
	transformed_line_points.clear();
	transformed_line_points.reserve(original_line_points.size());

	for (auto p : original_line_points) {
		auto p2 = Eigen::Vector4f(p.x(), p.y(), p.z(), 1);
		Eigen::Vector4f transformed = transform * p2;
		transformed /= transformed.w();
		transformed_line_points.push_back(
			{ transformed.x(), transformed.y() });
	}

	SDL_SetRenderDrawColor(renderer, c.r, c.g, c.b, c.a);
	SDL_RenderLines(renderer, transformed_line_points.data(),
		transformed_line_points.size());
}

void draw_craft(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &foil_points,
	std::vector<SDL_FPoint> &transformed_foil_points,
	std::vector<Eigen::Vector3f> const &cylinder_points,
	std::vector<SDL_FPoint> &transformed_cylinder_points,
	Eigen::Matrix4f world_to_screen, craft_layout<float> layout,
	Eigen::Matrix4f hull_to_world, color rudder_color,
	color daggerboard_color, color sail_color, color hull_color)
{
	// draw hull
	auto hull_transform =
		Eigen::AngleAxisf(-M_PI_2, Eigen::Vector3f::UnitX()) *
		Eigen::Scaling(Eigen::Vector3f{ layout.outer_diameter_hull,
			layout.outer_diameter_hull, layout.length_hull }) *
		Eigen::Translation3f(Eigen::Vector3f(0, 0, 0.5f));

	draw_lines(renderer, cylinder_points, transformed_cylinder_points,
		world_to_screen * hull_to_world * hull_transform.matrix(),
		hull_color);

	Eigen::Matrix3f foil_flat_to_vertical;
	foil_flat_to_vertical << 0, 1, 0, //
		-1, 0, 0, //
		0, 0, 1;

	auto common_foil_transform =
		foil_flat_to_vertical * Eigen::Translation3f(-0.25f, 0, 0);

	auto rudder_transform = Eigen::Translation3f(Eigen::Vector3f{ 0,
					layout.rear_hull_distance_root_rudder,
					-layout.radial_distance_rudder -
						layout.span_rudder / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_rudder,
			layout.chord_rudder, layout.span_rudder)) *
		common_foil_transform;

	auto daggerboard_transform =
		Eigen::Translation3f(Eigen::Vector3f{ 0,
			layout.rear_hull_distance_root_daggerboard,
			-layout.radial_distance_daggerboard -
				layout.span_daggerboard / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_daggerboard,
			layout.chord_daggerboard, layout.span_daggerboard)) *
		common_foil_transform;

	auto sail_transform =
		Eigen::Translation3f(Eigen::Vector3f{ 0,
			layout.rear_hull_distance_root_sail,
			layout.radial_distance_sail + layout.span_sail / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_sail,
			layout.chord_sail, layout.span_sail)) *
		common_foil_transform;

	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world * rudder_transform.matrix(),
		rudder_color);
	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world *
			daggerboard_transform.matrix(),
		daggerboard_color);
	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world * sail_transform.matrix(),
		sail_color);
}