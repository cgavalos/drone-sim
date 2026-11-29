#ifndef OLD_CODE_HPP_
#define OLD_CODE_HPP_

#include <Eigen/Core>

#include "sim.hpp"

template <class T>
Eigen::Vector3<T> compute_numerical_buoyancy(sim_state<T> state)
{
	using v3 = Eigen::Vector3<T>;
	v3 total_force = v3::Zero();
	const v3 s_rear_com = { 0, -state.layout.length_hull / 2, 0 };
	const T rho = state.seawater_density;

	for (const diff_area<T> &diff_area : *state.hull_body_points) {
		const v3 s_p_com = diff_area.body_position + s_rear_com;
		const v3 world_position =
			state.position + state.attitude * s_p_com;

		const Eigen::Vector2<T> wave_position{ world_position.x(), 0 };
		const wave_result<T> wave_res = fifth_order_stokes_deep_water(
			wave_position, state.k, state.eps, state.g);

		const T depth = wave_res.height - world_position.z();

		if (depth < 0) {
			depth = 0;
		}

		const T pressure = rho * state.g * depth;

		const v3 world_normal = state.attitude * diff_area.body_normal;

		total_force -= world_normal * (pressure * diff_area.area);

		// std::cout << total_force << std::endl;
	}

	return total_force;
}

template <class T> Eigen::Vector3<T> compute_hull_drag(sim_state<T> state)
{
	Eigen::Vector3<T> total_force = Eigen::Vector3<T>::Zero();
	const T rho = state.seawater_density;
	const T v = state.velocity.norm();
	const T q = rho * v * v / 2;
	const T Cd = 1.2f;
	const T S = state.layout.length_hull * state.layout.diameter_hull;
	const T drag = -state.velocity.normalized() * Cd * q * S;

	total_force += drag;

	const T m = 5; // kg
	total_force += Eigen::Vector3<T>::UnitZ() * -state.g * m;
}

template <class T>
void gen_hull_body_points(
	std::vector<diff_area<T> > &hull_body_points, craft_layout<T> layout)
{
	T L = layout.length_hull;
	T D = layout.outer_diameter_hull;

	T side_area = std::numbers::pi * D * L;
	T circle_area = std::numbers::pi * D * D / 4;

	int decimate = 2;

	int div_circle = 6 / decimate;
	T circle_element_length = 1.0 / div_circle;

	std::vector<diff_area<T> > circle_side_areas;

	for (int x = 0; x < div_circle; x++) {
		for (int y = 0; y < div_circle; y++) {
			T xp = circle_element_length / 2 +
				x * circle_element_length;
			xp = xp * 2 - 1;
			T yp = circle_element_length / 2 +
				y * circle_element_length;
			yp = yp * 2 - 1;

			if (xp * xp + yp * yp > 1) {
				continue;
			}

			diff_area<T> thisn;
			thisn.body_normal = Eigen::Vector3<T>{ 0, -1, 0 };
			thisn.body_position =
				Eigen::Vector3<T>{ xp * D / 2, 0, yp * D / 2 };
			circle_side_areas.push_back(thisn);
		}
	}

	T each_area = circle_area / circle_side_areas.size();

	for (diff_area<T> &a : circle_side_areas) {
		a.area = each_area;
	}

	for (diff_area<T> const &a : circle_side_areas) {
		hull_body_points.push_back(a);
		diff_area<T> front_a = a;
		front_a.body_normal.y() = 1;
		front_a.body_position.y() = L;
		hull_body_points.push_back(front_a);
	}

	int div_side_ang = 10 / decimate;
	int div_side_length = 20 / decimate;

	std::vector<diff_area<T> > side_ones;

	for (int t = 0; t < div_side_ang; t++) {
		for (int l = 0; l < div_side_length; l++) {
			T theta = 2 * std::numbers::pi * t / div_side_ang;
			T x = std::sin(theta) * D / 2;
			T z = std::cos(theta) * D / 2;
			T dl = L / div_side_length;
			T y = dl / 2 + dl * l;

			Eigen::Vector3<T> n{ x, 0, z };
			n = n.normalized();

			diff_area<T> thisn;
			thisn.body_position = { x, y, z };
			thisn.body_normal = n;
			side_ones.push_back(thisn);
		}
	}

	T side_each_area = side_area / side_ones.size();

	for (diff_area<T> &a : side_ones) {
		a.area = side_each_area;
	}

	for (diff_area<T> const &a : side_ones) {
		hull_body_points.push_back(a);
	}

	// for (Eigen::Vector3<T> a : hull_body_points) {
	// 	std::cout << a.body_position.x() << "," << a.body_position.y() <<
	// 		"," << a.body_position.z() << std::endl;
	// }
}

#endif