#ifndef SIM_HPP__
#define SIM_HPP__

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>

// This shouldn't be here!
// Simulation should receive precomputed MOI tensors that only need to be
// rotated, etc.
// TODO: Profile and work on fastest way to get MOI information into sim.
// I bet we'll remove this eventually.
#include "models.hpp"

#include "stokes.hpp"
#include "naca0012.hpp"
#include "interpolation.hpp"
#include "cylinder_plane.hpp"
#include "error.hpp"

template <class T>
Eigen::Quaternion<T> quat_add(Eigen::Quaternion<T> a, Eigen::Quaternion<T> b)
{
	return Eigen::Quaternion<T>{ a.w() + b.w(), a.x() + b.x(),
		a.y() + b.y(), a.z() + b.z() };
}

template <class T>
Eigen::Quaternion<T> quaternion_derivative(
	Eigen::Quaternion<T> quat, Eigen::Vector3<T> omega)
{
	T two = 2;
	T p = omega.x();
	T q = omega.y();
	T r = omega.z();
	T q0 = quat.w();
	T q1 = quat.x();
	T q2 = quat.y();
	T q3 = quat.z();

	return {
		(0 - p * q1 - q * q2 - r * q3) / two,
		(p * q0 + 0 + r * q2 - q * q3) / two,
		(q * q0 - r * q1 + 0 + p * q3) / two,
		(r * q0 + q * q1 - p * q2 + 0) / two,
	};
}

template <class T> struct sim_deriv {
	Eigen::Vector3<T> velocity;
	Eigen::Vector3<T> acceleration;
	Eigen::Vector3<T> angular_velocity;
	Eigen::Vector3<T> angular_acceleration;

	T rudder_angular_velocity;
	T daggerboard_angular_velocity;
	T sail_angular_velocity;

	T roll_error;
	T yaw_error;

	sim_deriv<T> operator+(sim_deriv<T> o);
	sim_deriv<T> operator*(T f);
};

template <class T> struct craft_layout {
	T length_hull;
	T inner_diameter_hull;
	T outer_diameter_hull;
	T density_hull_wall;

	T density_hull_innards;

	T chord_rudder;
	T chord_daggerboard;
	T chord_sail;
	T chord_canard;

	T span_rudder;
	T span_daggerboard;
	T span_sail;
	T span_canard;

	T rear_hull_distance_root_rudder;
	T rear_hull_distance_root_daggerboard;
	T rear_hull_distance_root_sail;
	T rear_hull_distance_root_canard;

	// Positive
	T radial_distance_rudder;
	// Positive
	T radial_distance_daggerboard;
	// Positive
	T radial_distance_sail;
	// Positive
	T radial_distance_canard;

	T diameter_ballast;
	T density_ballast;

	T density_sail;
	T density_daggerboard;
	T density_rudder;
	T density_canard;
};

template <class T> struct diff_area {
	Eigen::Vector3<T> body_position;
	Eigen::Vector3<T> body_normal;
	T area;
};

template <class T> struct PID {
	T p;
	T i;
	T d;
};

template <class T> struct sim_state {
	// Stored in inertial coordinates.
	Eigen::Vector3<T> position;
	// Stored in inertial coordinates.
	Eigen::Vector3<T> velocity;
	// This transforms craft coordinates to inertial.
	Eigen::Quaternion<T> attitude;
	// Stored in craft coordinates.
	Eigen::Vector3<T> angular_velocity;

	// Rotates around craft up axis. Positive is counter-clockwise.
	T rudder_angle;
	// Rotates around craft up axis. Positive is counter-clockwise.
	T daggerboard_angle;
	// Rotates around craft up axis. Positive is counter-clockwise.
	T sail_angle;

	T command_yaw;
	T command_roll;

	PID<T> yaw_pid;
	PID<T> roll_pid;

	T roll_error_integrated;
	T yaw_error_integrated;

	craft_layout<T> layout;

	// Hull points for numerical buoyancy calculation
	std::vector<diff_area<T> > *hull_body_points;

	T wave_period;
	T wavelength;
	T wave_height;
	/// @brief In radians. Same convention as wind direction
	T wave_direction;
	// Gravitational acceleration
	T g;

	T dynamic_viscosity_air;
	T density_air;

	T dynamic_viscosity_seawater;
	T density_seawater;

	/// @brief In radians. Refer to https://en.wikipedia.org/wiki/Wind_direction
	T wind_direction;
	/// @brief In m/s.
	T wind_speed;

	/// @brief In radians. Same convention as wind direction
	T water_current_direction;
	/// @brief In m/s.
	T water_current_speed;

	naca0012<T> *foil;

	Eigen::Vector3<T> s_COM_R_C() const;

	sim_state<T> operator+(sim_deriv<T> deriv) const;

	Eigen::Vector3<T> velocity_through_water_craft(T time) const;

	Eigen::Vector3<T> pyr() const;
};

template <class T>
sim_state<T> sim_state<T>::operator+(sim_deriv<T> deriv) const
{
	sim_state<T> ret = *this;
	ret.position = position + deriv.velocity;
	ret.velocity = velocity + deriv.acceleration;
	ret.attitude = quat_add(attitude,
		quaternion_derivative(attitude, deriv.angular_velocity))
			       .normalized();
	ret.angular_velocity = angular_velocity + deriv.angular_acceleration;
	ret.rudder_angle = rudder_angle + deriv.rudder_angular_velocity;
	ret.daggerboard_angle =
		daggerboard_angle + deriv.daggerboard_angular_velocity;
	ret.sail_angle = sail_angle + deriv.sail_angular_velocity;
	ret.roll_error_integrated = roll_error_integrated + deriv.roll_error;
	ret.yaw_error_integrated = yaw_error_integrated + deriv.yaw_error;
	return ret;
}

template <class T> sim_deriv<T> sim_deriv<T>::operator+(sim_deriv<T> o)
{
	return { velocity + o.velocity, acceleration + o.acceleration,
		angular_velocity + o.angular_velocity,
		angular_acceleration + o.angular_acceleration,
		rudder_angular_velocity + o.rudder_angular_velocity,
		daggerboard_angular_velocity + o.daggerboard_angular_velocity,
		sail_angular_velocity + o.sail_angular_velocity,
		roll_error + o.roll_error, yaw_error + o.yaw_error };
}

template <class T> sim_deriv<T> sim_deriv<T>::operator*(T f)
{
	return { velocity * f, acceleration * f, angular_velocity * f,
		angular_acceleration * f, rudder_angular_velocity * f,
		daggerboard_angular_velocity * f, sail_angular_velocity * f,
		roll_error * f, yaw_error * f };
}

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

template <class T> void null_check(Eigen::Vector3<T> total_force)
{
	if (std::isnan(total_force.x()) || std::isnan(total_force.y()) ||
		std::isnan(total_force.z())) {
		exit(EXIT_FAILURE);
	}
}

// Given along axis of symmetry and off it.
template <class T> struct hollow_cylinder_moi {
	T along_axis;
	T off_axis;
};

template <class T>
T volume_hollow_cylinder(T inner_radius, T outer_radius, T length)
{
	const T pi = M_PI;
	return pi *
		(outer_radius * outer_radius - inner_radius * inner_radius) *
		length;
}

template <class T>
hollow_cylinder_moi<T> moi_hollow_cylinder(
	T mass, T inner_radius, T outer_radius, T length)
{
	const T q2 = outer_radius * outer_radius + inner_radius * inner_radius;
	return { mass * (q2) / 2, mass * (3 * q2 + length * length) / 12 };
}

template <class T> T moi_sphere(T mass, T radius)
{
	return 2 * mass * radius * radius / 5;
}

// Computes the volume of a symmetric trapezoid.
// (x1, y1), (x2, y2) defines one side of the trapezoid.
// (x1, -y1), (x2, -y2) defines the other.
// It is symmetric along the xz and xy plane.
// It has a span along the z axis of b.
template <class T> T symmetric_trapezoid_volume(T b, T x1, T x2, T y1, T y2)
{
	return b * (-x1 * y1 - x1 * y2 + x2 * y1 + x2 * y2);
}

template <class T>
T symmetric_trapezoid_center_of_volume_x(T x1, T x2, T y1, T y2)
{
	return (2 * x1 * y1 + x1 * y2 + x2 * y1 + 2 * x2 * y2) /
		(3 * (y1 + y2));
}

template <class T> Eigen::Matrix3<T> diag(Eigen::Vector3<T> v)
{
	Eigen::Matrix3<T> ret;
	ret << v.x(), 0, 0, 0, v.y(), 0, 0, 0, v.z();
	return ret;
}

// Computes the AREA moment of inertia of a symmetric trapezoid.
// MUST BE MULTIPLIED BY A DENSITY TO YIELD REAL MOI!!!!!!
// (x1, y1), (x2, y2) defines one side of the trapezoid.
// (x1, -y1), (x2, -y2) defines the other.
// It is symmetric along the xz and xy plane.
// It has a span along the z axis of b.
template <class T>
Eigen::Matrix3<T> symmetric_trapezoid_area_moi(T b, T x1, T x2, T y1, T y2)
{
	T Ixx = b *
		(b * b * (-x1 * y1 - x1 * y2 + x2 * y1 + x2 * y2) -
			2 * x1 * y1 * y1 * y1 - 2 * x1 * y1 * y1 * y2 -
			2 * x1 * y1 * y2 * y2 - 2 * x1 * y2 * y2 * y2 +
			2 * x2 * y1 * y1 * y1 + 2 * x2 * y1 * y1 * y2 +
			2 * x2 * y1 * y2 * y2 + 2 * x2 * y2 * y2 * y2) /
		12;
	T Iyy = b *
		(b * b * (-x1 * y1 - x1 * y2 + x2 * y1 + x2 * y2) -
			6 * x1 * x1 * x1 * y1 - 2 * x1 * x1 * x1 * y2 +
			2 * x1 * x1 * x2 * y1 - 2 * x1 * x1 * x2 * y2 +
			2 * x1 * x2 * x2 * y1 - 2 * x1 * x2 * x2 * y2 +
			2 * x2 * x2 * x2 * y1 + 6 * x2 * x2 * x2 * y2) /
		12;
	T Izz = b *
		(-3 * x1 * x1 * x1 * y1 - x1 * x1 * x1 * y2 +
			x1 * x1 * x2 * y1 - x1 * x1 * x2 * y2 +
			x1 * x2 * x2 * y1 - x1 * x2 * x2 * y2 -
			x1 * y1 * y1 * y1 - x1 * y1 * y1 * y2 -
			x1 * y1 * y2 * y2 - x1 * y2 * y2 * y2 +
			x2 * x2 * x2 * y1 + 3 * x2 * x2 * x2 * y2 +
			x2 * y1 * y1 * y1 + x2 * y1 * y1 * y2 +
			x2 * y1 * y2 * y2 + x2 * y2 * y2 * y2) /
		6;

	return diag(Eigen::Vector3<T>{ Ixx, Iyy, Izz });
}

template <class T> struct symmetric_foil_mat_props {
	Eigen::Matrix3<T> Icom;
	// Distance from leading edge to com.
	// As foil is symmetric about two other planes, com is on chord at half
	// span.
	T com;
	T mass;
};

template <class T> Eigen::Matrix3<T> cross(Eigen::Vector3<T> v)
{
	Eigen::Matrix3<T> ret;
	const T x = v.x();
	const T y = v.y();
	const T z = v.z();
	ret << 0, -z, y, z, 0, -x, -y, x, 0;
	return ret;
}

// Returns material properties in FOIL FRAME.
template <class T, class U>
symmetric_foil_mat_props<T> compute_foil_mat_props(
	std::vector<Eigen::Vector2<U> > const &profile, T chord, T span,
	T density)
{
	Eigen::Matrix3<T> I_L = Eigen::Matrix3<T>::Zero();
	T total_volume = 0;
	T com = 0;

	for (size_t i = 0; i < profile.size() - 1; i++) {
		const T x1 = profile[i].x() * chord;
		const T x2 = profile[i + 1].x() * chord;
		const T y1 = profile[i].y() * chord;
		const T y2 = profile[i + 1].y() * chord;
		I_L += symmetric_trapezoid_area_moi(span, x1, x2, y1, y2);
		const T V = symmetric_trapezoid_volume(span, x1, x2, y1, y2);
		total_volume += V;
		com += symmetric_trapezoid_center_of_volume_x(x2, x2, y1, y2) *
			V;
	}

	I_L *= density;
	com /= total_volume;
	const T m = total_volume * density;
	const Eigen::Vector3<T> s_com_L{ com, 0, 0 };

	symmetric_foil_mat_props<T> ret;
	ret.Icom = I_L - m * cross(s_com_L).transpose() * cross(s_com_L);
	ret.com = com;
	ret.mass = m;
	return ret;
}

template <class T> Eigen::Matrix3<T> rotz(T angle)
{
	return Eigen::AngleAxis<T>(angle, Eigen::Vector3<T>::UnitZ()).matrix();
}

template <class T>
Eigen::Matrix3<T> huygens(Eigen::Matrix3<T> I_Bk, T m, Eigen::Vector3<T> s_Bk_R)
{
	return I_Bk + m * cross(s_Bk_R).transpose() * cross(s_Bk_R);
}

template <class T> struct foil_contribution {
	Eigen::Vector3<T> inertial_force;
	Eigen::Vector3<T> body_moment;
	T aoa;
};

// Based on frontal area.
// Valid for Re > 1e4
template <class T> T cd_finite_cylinder_axial_flow(T L_D)
{
	std::array<T, 5> l_d_v{ 0.5, 1, 2, 4, 8 };
	std::array<T, 5> c_d_v{ 1.1, 0.9, 0.9, 0.9, 1.0 };
	L_D = std::clamp(L_D, l_d_v.front(), l_d_v.back());

	for (size_t i = 0; i < l_d_v.size() - 1; i++) {
		if (l_d_v[i] <= L_D && L_D <= l_d_v[i + 1]) {
			return linear(c_d_v[i], c_d_v[i + 1],
				quality(L_D, l_d_v[i], l_d_v[i + 1]));
		}
	}

	PROGRAMMER_ERROR;
}

/// Some Cd calc for axial flow at Re >1e4 or 1e5 or something.
/// Didn't have info for low Re. Blows up at low Re.
template <class T> T cd_axial_cylinder(T re, T L_D)
{
	return 0.78 +
		0.29 * std::pow(re, -1.0 / 5.0) * std::pow(L_D, 4.0 / 5.0);
}

// This is called "average" in the text
// p.624 gives a table of representative drag coefficients for many shapes,
// including finite cylinders. The finite values--for Re <~ 2e5 by the way--
// decrease as the length to diameter ratio shrinks.
// Our expected ratio ~3ft/4in ~= 9 if applied stupidly to the graph would
// reduce the average drag--which fits the L/D_infinity -> 1.2 value--by a
// factor of somethigng like 0.9/1.2 ~= 0.75
template <class T> T cd_smooth_cylinder_cross_flow(T re)
{
	std::array<T, 38> re_v{ 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0, 4.0, 6.0,
		8.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0, 200.0, 400.0, 600.0,
		800.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0, 10000.0, 20000.0,
		40000.0, 60000.0, 80000.0, 100000.0, 200000.0, 300000.0,
		400000.0, 500000.0, 600000.0, 800000.0, 1000000.0 };
	std::array<T, 38> cd_v{ 55.5, 32.459016393442624, 17.258064516129032,
		12.741935483870968, 9.703703703703704, 8.592592592592592, 5.6,
		3.9, 3.3666666666666667, 3.033333333333333, 2.8, 2.4,
		2.2333333333333334, 2.066666666666667, 1.9384615384615385,
		1.8615384615384616, 1.5538461538461539, 1.2153846153846155,
		1.0461538461538462, 0.9461538461538461, 0.9076923076923077,
		0.8384615384615385, 0.9230769230769231, 1.1692307692307693,
		1.323076923076923, 1.3692307692307693, 1.2615384615384615,
		1.0461538461538462, 1.0461538461538462, 1.1076923076923078,
		1.1692307692307693, 1.2923076923076924, 1.0, 0.7083333333333334,
		0.3125, 0.31875000000000003, 0.34375, 0.359375 };

	re = std::clamp(re, re_v.front(), re_v.back());

	for (size_t i = 0; i < re_v.size() - 1; i++) {
		if (re_v[i] <= re && re <= re_v[i + 1]) {
			return linear(cd_v[i], cd_v[i + 1],
				quality(std::log(re), std::log(re_v[i]),
					std::log(re_v[i + 1])));
		}
	}

	PROGRAMMER_ERROR;
}

template <class T> T cd_smooth_sphere_cross_flow(T re)
{
	std::array<T, 20> re_v{ 0.1, 0.4, 1.0, 4.0, 10.0, 40.0, 100.0, 400.0,
		1000.0, 4000.0, 10000.0, 40000.0, 100000.0, 200000.0,
		283076.92307692306, 316923.07692307694, 400000.0, 600000.0,
		800000.0, 1000000.0 };
	std::array<T, 20> cd_v{ 219.17808219178082, 58.5, 27.096774193548388,
		8.444444444444445, 4.45, 1.803030303030303, 1.1363636363636362,
		0.6583333333333333, 0.5135135135135135, 0.4, 0.4,
		0.4972972972972973, 0.4648648648648649, 0.4,
		0.34769230769230774, 0.15500000000000003, 0.08448979591836735,
		0.08857142857142858, 0.11666666666666667, 0.13833333333333334 };

	re = std::clamp(re, re_v.front(), re_v.back());

	for (size_t i = 0; i < re_v.size() - 1; i++) {
		if (re_v[i] <= re && re <= re_v[i + 1]) {
			return linear(cd_v[i], cd_v[i + 1],
				quality(std::log(re), std::log(re_v[i]),
					std::log(re_v[i + 1])));
		}
	}

	PROGRAMMER_ERROR;
}

template <class T> bool isnan(Eigen::Vector3<T> const &vec)
{
	return std::isnan(vec.x()) || std::isnan(vec.y()) ||
		std::isnan(vec.z());
}

template <class T> void aan(Eigen::Vector3<T> const &vec)
{
	if (isnan(vec)) {
		PROGRAMMER_ERROR;
	}
}

// Needs to be useful for all foils
template <class T>
foil_contribution<T> compute_foil_contribution(
	Eigen::Vector3<T> fluid_velocity_inertial,
	Eigen::Matrix3<T> foil_frame_to_craft,
	Eigen::Quaternion<T> craft_frame_to_inertial,
	Eigen::Vector3<T> craft_inertial_velocity,
	Eigen::Vector3<T> craft_angular_velocity_craft_frame,
	Eigen::Vector3<T>
		displacement_foil_force_center_rel_com_craft_coordinates,
	T fluid_density, T fluid_dynamic_viscosity, T chord, T span,
	naca0012<T> const &foil)
{
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;

	const m3 foil_frame_to_inertial =
		craft_frame_to_inertial * foil_frame_to_craft;
	const v3 foil_velocity_inertial = craft_inertial_velocity +
		craft_frame_to_inertial *
			(craft_angular_velocity_craft_frame.cross(
				displacement_foil_force_center_rel_com_craft_coordinates));
	const v3 relative_fluid_velocity_inertial =
		fluid_velocity_inertial - foil_velocity_inertial;
	const v3 fluid_velocity_foil_frame =
		foil_frame_to_inertial.transpose() *
		relative_fluid_velocity_inertial;
	// ASSUMPTION: We only care about planar wind! This is WRONG!
	const v3 planar_foil_fluid_vel{ fluid_velocity_foil_frame.x(),
		fluid_velocity_foil_frame.y(), 0 };
	const T u_fluid = planar_foil_fluid_vel.norm();
	const v3 drag_dir_air_planar = planar_foil_fluid_vel.normalized();

	// https://en.wikipedia.org/wiki/Reynolds_number
	const T re_foil =
		fluid_density * u_fluid * chord / fluid_dynamic_viscosity;
	// dot product of negative wind with forward foil vector
	constexpr T deg = M_PI / 180;
	const T aoa_foil = std::acos(-drag_dir_air_planar.y()) / deg;

	const T cl_foil = foil.cl(aoa_foil, re_foil);
	const T cd_foil = foil.cd(aoa_foil, re_foil);
	const T cmc4_foil = foil.cmc4(aoa_foil, re_foil);

	// How do we get lift and drag vectors?
	// Drag is directly along wind direction.
	// Lift is perpendicular. It's
	const v3 dd = drag_dir_air_planar;
	const T foil_q = fluid_density * u_fluid * u_fluid / 2;
	const v3 lift_dir_air_planar = dd.x() >= 0 ? v3{ -dd.y(), dd.x(), 0 } :
						     v3{ dd.y(), -dd.x(), 0 };
	const T foil_area = chord * span;

	const v3 moment_dir = v3::UnitZ() * (dd.x() >= 0 ? -1 : 1);

	const v3 lift_foil_frame =
		cl_foil * foil_q * foil_area * lift_dir_air_planar;
	const v3 drag_foil_frame =
		cd_foil * foil_q * foil_area * drag_dir_air_planar;
	const v3 moment_foil_frame =
		cmc4_foil * foil_q * foil_area * chord * moment_dir;

	const v3 lift_foil_inertial = foil_frame_to_inertial * lift_foil_frame;
	const v3 drag_foil_inertial = foil_frame_to_inertial * drag_foil_frame;
	const v3 moment_foil_inertial =
		foil_frame_to_inertial * moment_foil_frame;

	const v3 foil_force = lift_foil_inertial + drag_foil_inertial;
	const v3 foil_moment =
		craft_frame_to_inertial.inverse() * moment_foil_inertial +
		displacement_foil_force_center_rel_com_craft_coordinates.cross(
			craft_frame_to_inertial.inverse() *
			lift_foil_inertial) +
		displacement_foil_force_center_rel_com_craft_coordinates.cross(
			craft_frame_to_inertial.inverse() * drag_foil_inertial);

	foil_contribution<T> ret;
	ret.inertial_force = foil_force;
	ret.body_moment = foil_moment;
	ret.aoa = aoa_foil;

	aan(ret.inertial_force);
	aan(ret.body_moment);

	return ret;
}

template <class T>
T angle_between(Eigen::Vector3<T> const &v1, Eigen::Vector3<T> const &v2)
{
	return std::acos(v1.dot(v2) / v1.norm() / v2.norm());
}

template <class T> struct water_state {
	Eigen::Vector3<T> normal;
	Eigen::Vector3<T> velocity;
	T height;
	T clip_depth;
	T density_factor;
	T mean_fluid_speed;
};

template <class T>
water_state<T> compute_water_state(T time, Eigen::Vector3<T> position,
	T current_direction, T current_speed, T wave_direction, T wave_height,
	T wavelength, T wave_period, T gravitational_acceleration)
{
	using v3 = Eigen::Vector3<T>;
	const T pi = M_PI;

	const v3 water_velocity_inertial =
		rotz(-current_direction) * -v3::UnitY() * current_speed;

	const v3 wave_direction_vector = rotz(-wave_direction) * -v3::UnitY();

	const T x = wave_direction_vector.dot(position);
	const T y = position.z();
	const Eigen::Vector2<T> wave_position{ x, y };

	const T k = 2 * pi / wavelength;
	const T eps = k * wave_height / 2;
	const T omega = 2 * pi / wave_period;

	// We're not clamping y even though we possibly should.
	// We're taking the velocity beyond the top of the wave.
	// We expect to sit very near the surface so this shouldn't matter.

	const wave_result<T> res = fifth_order_stokes_deep_water(
		wave_position, k, eps, gravitational_acceleration, omega, time);

	water_state<T> ret;
	ret.normal = (v3::UnitZ() - res.d_eta_dx * wave_direction_vector)
			     .normalized();
	ret.velocity = water_velocity_inertial +
		wave_direction_vector * res.velocity.x() +
		v3::UnitZ() * res.velocity.y() +
		wave_direction_vector * res.mean_fluid_speed;
	ret.height = res.height;
	// clip_depth = true_depth * cos(off_vertical_angle) = true_depth * normal.z()?
	ret.clip_depth = (res.height - position.z()) * ret.normal.z();
	ret.density_factor = T(1) / ret.normal.z();
	ret.mean_fluid_speed = res.mean_fluid_speed;
	return ret;
}

#include <iostream>

template <class T, class F>
std::optional<T> bisection(F zero_func, T low, T high, T eps)
{
	T lv = zero_func(low);
	T hv = zero_func(high);

	if (lv == 0) {
		return low;
	}

	if (hv == 0) {
		return high;
	}

	// std::cout << low << ", " << lv << ", " << high << ", " << hv << "\n";

	if (lv * hv > 0) {
		return std::nullopt;
	}

	while (high - low > eps) {
		const T mid = (low + high) / 2;
		const T mv = zero_func(mid);

		if (mv == 0) {
			return mid;
		}

		if (mv * lv < 0) {
			high = mid;
		} else if (mv * hv < 0) {
			low = mid;
		} else {
			assert(false);
		}
	}

	return (low + high) / 2;
}

template <class T>
Eigen::Vector3<T> sim_state<T>::velocity_through_water_craft(T time) const
{
	using v3 = Eigen::Vector3<T>;
	const sim_state<T> &state = *this;
	const craft_layout<T> &L = state.layout;
	const v3 s_hull_cof_craft = v3{ 0, L.length_hull / 2, 0 } - s_COM_R_C();
	const v3 hull_cof_position_inertial =
		state.position + state.attitude * s_hull_cof_craft;
	const water_state<T> hull_water_state = compute_water_state(time,
		hull_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const v3 relative_velocity_hull_inertial =
		hull_water_state.velocity - state.velocity;
	const v3 relative_velocity_hull_craft =
		state.attitude.inverse() * relative_velocity_hull_inertial;
	return -relative_velocity_hull_craft;
}

template <class T> Eigen::Vector3<T> sim_state<T>::pyr() const
{
	using v3 = Eigen::Vector3<T>;
	const sim_state<T> &state = *this;
	const v3 forward = (state.attitude * v3::UnitY()).normalized();
	const T pitch = M_PI_2 - std::acos(forward.z());
	const v3 world_up_in_craft =
		(state.attitude.inverse() * v3::UnitZ()).normalized();
	const T roll =
		std::atan2(-world_up_in_craft.x(), world_up_in_craft.z());
	const T yaw = std::atan2(forward.x(), forward.y());
	return { pitch, yaw, roll };
}

template <class T> Eigen::Vector3<T> sim_state<T>::s_COM_R_C() const
{
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;
	const T pi = M_PI;

	sim_state<T> const &state = *this;

	const craft_layout<T> &L = state.layout;

	// Compute mass and com in body coordinates

	const std::vector<Eigen::Vector2d> foil_profile = foil_section();

	m3 foil_moi_frame_to_foil_frame;
	foil_moi_frame_to_foil_frame << 0, 1, 0, -1, 0, 0, 0, 0, 1;

	// Sub bodies:
	// Sail
	const symmetric_foil_mat_props<T> sail_props = compute_foil_mat_props(
		foil_profile, L.chord_sail, L.span_sail, L.density_sail);
	const m3 sail_frame_to_craft = rotz(state.sail_angle);
	const v3 s_SaiCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_sail +
		v3::UnitZ() * (L.radial_distance_sail + L.span_sail / 2) +
		sail_frame_to_craft * v3::UnitY() *
			(L.chord_sail / 4 - sail_props.com);
	// const m3 sail_moi_frame_to_craft =
	// 	sail_frame_to_craft * foil_moi_frame_to_foil_frame; // T^{CS}
	// const m3 sail_moi_in_craft = sail_moi_frame_to_craft * sail_props.Icom *
	// 	sail_moi_frame_to_craft.transpose();

	// Rudder
	const symmetric_foil_mat_props<T> rudder_props = compute_foil_mat_props(
		foil_profile, L.chord_rudder, L.span_rudder, L.density_rudder);
	const m3 rudder_frame_to_craft = rotz(state.rudder_angle);
	const v3 s_RudCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_rudder +
		v3::UnitZ() * -(L.radial_distance_rudder + L.span_rudder / 2) +
		rudder_frame_to_craft * v3::UnitY() *
			(L.chord_rudder / 4 - rudder_props.com);

	// Daggerboard
	const symmetric_foil_mat_props<T> daggerboard_props =
		compute_foil_mat_props(foil_profile, L.chord_daggerboard,
			L.span_daggerboard, L.density_daggerboard);
	const m3 daggerboard_frame_to_craft = rotz(state.daggerboard_angle);
	const v3 s_DagCOM_R_C =
		v3::UnitY() * L.rear_hull_distance_root_daggerboard +
		v3::UnitZ() *
			(L.radial_distance_daggerboard +
				L.span_daggerboard / 2) +
		daggerboard_frame_to_craft * v3::UnitY() *
			(L.chord_daggerboard / 4 - daggerboard_props.com);

	// Ballast
	const T br = L.diameter_ballast / 2.0;
	const T ballast_volume = 4.0 / 3.0 * pi * br * br * br;
	const T ballast_mass = L.density_ballast * ballast_volume;
	const v3 s_B_R_C{ 0, L.rear_hull_distance_root_daggerboard,
		-(L.radial_distance_daggerboard + L.span_daggerboard +
			L.diameter_ballast / 2) };

	// Hull wall
	const T mass_hull_outer =
		volume_hollow_cylinder(L.inner_diameter_hull / 2,
			L.outer_diameter_hull / 2, L.length_hull) *
		L.density_hull_wall;

	// Hull Innards
	const T mass_hull_inner = volume_hollow_cylinder(T(0),
					  L.inner_diameter_hull / 2,
					  L.length_hull) *
		L.density_hull_innards;

	const v3 s_HCOM_R_C{ T(0), L.length_hull / 2, T(0) };

	// Compute COM
	// Rear point of craft is R
	// COM is C
	// Vector naming convention is s_point_P_relative_to_R_in_frame_F
	const T craft_mass = mass_hull_inner + mass_hull_outer +
		rudder_props.mass + daggerboard_props.mass + sail_props.mass +
		ballast_mass;
	const v3 s_C_R_C = (s_HCOM_R_C * (mass_hull_inner + mass_hull_outer) +
				   s_RudCOM_R_C * rudder_props.mass +
				   s_DagCOM_R_C * daggerboard_props.mass +
				   s_SaiCOM_R_C * sail_props.mass +
				   s_B_R_C * ballast_mass) /
		craft_mass;

	return s_C_R_C;
}

float best_sail_angle = 0;
float best_sail_angle_score = 0;
float axial_re = 0;

template <class T> sim_deriv<T> compute_sim_deriv(T time, sim_state<T> state)
{
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;
	(void)time;
	const T pi = M_PI;

	// Sources of forces:
	// Sail
	// Rudder
	// Daggerboard
	// Hull
	// Craft
	// Ballast

	// Assumptions:
	// Mass is constant
	// Change in MOI due to control surface movement is so small as to be
	// dynamically irrelevant for derivative purposes. MOI does change from
	// time step to time step however.
	// Control surfaces are kinematic parts of overall craft, mass, MOI subsumed
	// Control surface velocities are small

	// Control surface assumptions:
	// Flow is treated as if it is planar over foil even if it isn't
	// Rotation of control surfaces is considered dynamically irrelevant
	// Even if a CS is moving like a helicopter blade, it won't be treated as
	// such.

	// Sail assumptions:
	// Sail touches air alone

	// Rudder assumptions:
	// Rudder touches water alone

	// Daggerboard assumptions:
	// Daggerboard touches water alone

	// Control surface forces: Lift, Drag, Moment due to fluid flow

	// Hull assumptions:
	// For the purposes of lift and drag, the hull is fully immersed in the
	// water.
	// Hull experiences only drag forces.
	// Drag comes in two components, along-bow-axis and normal to along-bow-axis
	// This is to allow us to use standard drag graphs of cylinders.
	// For the purposes of buoyancy, the hull is treated normally.

	// Hull forces:
	// Buoyancy
	// Drag

	// Craft forces:
	// Gravity

	const craft_layout<T> &L = state.layout;

	// Compute mass and com in body coordinates

	const std::vector<Eigen::Vector2d> foil_profile = foil_section();

	m3 foil_moi_frame_to_foil_frame;
	foil_moi_frame_to_foil_frame << 0, 1, 0, -1, 0, 0, 0, 0, 1;

	// Sub bodies:
	// Sail
	const symmetric_foil_mat_props<T> sail_props = compute_foil_mat_props(
		foil_profile, L.chord_sail, L.span_sail, L.density_sail);
	const m3 sail_frame_to_craft = rotz(state.sail_angle);
	const v3 s_SaiCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_sail +
		v3::UnitZ() * (L.radial_distance_sail + L.span_sail / 2) +
		sail_frame_to_craft * v3::UnitY() *
			(L.chord_sail / 4 - sail_props.com);
	const m3 sail_moi_frame_to_craft =
		sail_frame_to_craft * foil_moi_frame_to_foil_frame; // T^{CS}
	const m3 sail_moi_in_craft = sail_moi_frame_to_craft * sail_props.Icom *
		sail_moi_frame_to_craft.transpose();

	// Rudder
	const symmetric_foil_mat_props<T> rudder_props = compute_foil_mat_props(
		foil_profile, L.chord_rudder, L.span_rudder, L.density_rudder);
	const m3 rudder_frame_to_craft = rotz(state.rudder_angle);
	const v3 s_RudCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_rudder +
		v3::UnitZ() * -(L.radial_distance_rudder + L.span_rudder / 2) +
		rudder_frame_to_craft * v3::UnitY() *
			(L.chord_rudder / 4 - rudder_props.com);
	const m3 rudder_moi_frame_to_craft =
		rudder_frame_to_craft * foil_moi_frame_to_foil_frame;
	const m3 rudder_moi_in_craft = rudder_moi_frame_to_craft *
		rudder_props.Icom * rudder_moi_frame_to_craft.transpose();

	// Canard
	const symmetric_foil_mat_props<T> canard_props = compute_foil_mat_props(
		foil_profile, L.chord_canard, L.span_canard, L.density_canard);
	const m3 canard_frame_to_craft = m3::Identity();
	const v3 s_CanCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_canard +
		v3::UnitZ() * -(L.radial_distance_canard + L.span_canard / 2) +
		canard_frame_to_craft * v3::UnitY() *
			(L.chord_canard / 4 - canard_props.com);
	const m3 canard_moi_frame_to_craft =
		canard_frame_to_craft * foil_moi_frame_to_foil_frame;
	const m3 canard_moi_in_craft = canard_moi_frame_to_craft *
		canard_props.Icom * canard_moi_frame_to_craft.transpose();

	// Daggerboard
	const symmetric_foil_mat_props<T> daggerboard_props =
		compute_foil_mat_props(foil_profile, L.chord_daggerboard,
			L.span_daggerboard, L.density_daggerboard);
	const m3 daggerboard_frame_to_craft = rotz(state.daggerboard_angle);
	const v3 s_DagCOM_R_C =
		v3::UnitY() * L.rear_hull_distance_root_daggerboard +
		v3::UnitZ() *
			(L.radial_distance_daggerboard +
				L.span_daggerboard / 2) +
		daggerboard_frame_to_craft * v3::UnitY() *
			(L.chord_daggerboard / 4 - daggerboard_props.com);
	const m3 daggerboard_moi_frame_to_craft =
		daggerboard_frame_to_craft * foil_moi_frame_to_foil_frame;
	const m3 daggerboard_moi_in_craft = daggerboard_moi_frame_to_craft *
		daggerboard_props.Icom *
		daggerboard_moi_frame_to_craft.transpose();

	// Ballast
	const T br = L.diameter_ballast / 2.0;
	const T ballast_volume = 4.0 / 3.0 * pi * br * br * br;
	const T ballast_mass = L.density_ballast * ballast_volume;
	const T ballast_moi = moi_sphere(ballast_mass, br);
	const m3 ballast_moi_craft =
		diag(v3{ ballast_moi, ballast_moi, ballast_moi });
	const v3 s_B_R_C{ 0, L.rear_hull_distance_root_daggerboard,
		-(L.radial_distance_daggerboard + L.span_daggerboard +
			L.diameter_ballast / 2) };

	// Hull wall
	const T mass_hull_outer =
		volume_hollow_cylinder(L.inner_diameter_hull / 2,
			L.outer_diameter_hull / 2, L.length_hull) *
		L.density_hull_wall;
	const hollow_cylinder_moi<T> moi_hull_outer =
		moi_hollow_cylinder(mass_hull_outer, L.inner_diameter_hull / 2,
			L.outer_diameter_hull / 2, L.length_hull);
	const m3 moi_hull_outer_craft = diag(v3{ moi_hull_outer.off_axis,
		moi_hull_outer.along_axis, moi_hull_outer.off_axis });

	// Hull Innards
	const T mass_hull_inner = volume_hollow_cylinder(T(0),
					  L.inner_diameter_hull / 2,
					  L.length_hull) *
		L.density_hull_innards;
	const hollow_cylinder_moi<T> moi_hull_inner =
		moi_hollow_cylinder(mass_hull_outer, T(0),
			L.inner_diameter_hull / 2, L.length_hull);
	const m3 moi_hull_inner_craft = diag(v3{ moi_hull_inner.off_axis,
		moi_hull_inner.along_axis, moi_hull_inner.off_axis });

	const v3 s_Hull_R_C = v3::UnitY() * L.length_hull / 2;

	const v3 s_HCOM_R_C{ T(0), L.length_hull / 2, T(0) };

	// Compute COM
	// Rear point of craft is R
	// COM is C
	// Vector naming convention is s_point_P_relative_to_R_in_frame_F
	const T craft_mass = mass_hull_inner + mass_hull_outer +
		rudder_props.mass + daggerboard_props.mass + sail_props.mass +
		ballast_mass + canard_props.mass;
	const v3 s_C_R_C = (s_HCOM_R_C * (mass_hull_inner + mass_hull_outer) +
				   s_RudCOM_R_C * rudder_props.mass +
				   s_DagCOM_R_C * daggerboard_props.mass +
				   s_SaiCOM_R_C * sail_props.mass +
				   s_CanCOM_R_C * canard_props.mass +
				   s_B_R_C * ballast_mass) /
		craft_mass;

	// Compute MOI about craft COM
	const v3 s_DagCOM_C_C = s_DagCOM_R_C - s_C_R_C;
	const v3 s_RudCOM_C_C = s_RudCOM_R_C - s_C_R_C;
	const v3 s_CanCOM_C_C = s_CanCOM_R_C - s_C_R_C;
	const m3 moi = huygens(moi_hull_inner_craft, mass_hull_inner,
			       v3{ s_Hull_R_C - s_C_R_C }) +
		huygens(moi_hull_outer_craft, mass_hull_outer,
			v3{ s_Hull_R_C - s_C_R_C }) +
		huygens(rudder_moi_in_craft, rudder_props.mass, s_RudCOM_C_C) +
		huygens(canard_moi_in_craft, canard_props.mass, s_CanCOM_C_C) +
		huygens(daggerboard_moi_in_craft, daggerboard_props.mass,
			s_DagCOM_C_C) +
		huygens(sail_moi_in_craft, sail_props.mass,
			v3{ s_SaiCOM_R_C - s_C_R_C }) +
		huygens(ballast_moi_craft, ballast_mass,
			v3{ s_B_R_C - s_C_R_C });

	// Compute lift, drag, and moment for each foil.
	const v3 wind_velocity_inertial =
		rotz(-state.wind_direction) * -v3::UnitY() * state.wind_speed;
	const v3 s_sail_cof_craft = v3{ 0, L.rear_hull_distance_root_sail,
		L.radial_distance_sail + L.span_sail / 2 } -
		s_C_R_C;
	const foil_contribution<T> sail_contribution =
		compute_foil_contribution(wind_velocity_inertial,
			sail_frame_to_craft, state.attitude, state.velocity,
			state.angular_velocity, s_sail_cof_craft,
			state.density_air, state.dynamic_viscosity_air,
			L.chord_sail, L.span_sail, *state.foil);

	// TODO: Have this water velocity vary and account for wave velocity!
	// No single water velocity!
	const v3 s_rudder_cof_craft = v3{ 0, L.rear_hull_distance_root_rudder,
		-L.radial_distance_rudder - L.span_rudder / 2 } -
		s_C_R_C;
	const v3 rudder_cof_position_inertial =
		state.position + state.attitude * s_rudder_cof_craft;
	const water_state<T> rudder_water_state = compute_water_state(time,
		rudder_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const foil_contribution<T> rudder_contribution =
		compute_foil_contribution(rudder_water_state.velocity,
			rudder_frame_to_craft, state.attitude, state.velocity,
			state.angular_velocity, s_rudder_cof_craft,
			state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_rudder,
			L.span_rudder, *state.foil);

	const v3 s_canard_cof_craft = v3{ 0, L.rear_hull_distance_root_canard,
		-L.radial_distance_canard - L.span_canard / 2 } -
		s_C_R_C;
	const v3 canard_cof_position_inertial =
		state.position + state.attitude * s_canard_cof_craft;
	const water_state<T> canard_water_state = compute_water_state(time,
		canard_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const foil_contribution<T> canard_contribution =
		compute_foil_contribution(canard_water_state.velocity,
			canard_frame_to_craft, state.attitude, state.velocity,
			state.angular_velocity, s_canard_cof_craft,
			state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_canard,
			L.span_canard, *state.foil);

	const v3 s_daggerboard_cof_craft = v3{ 0,
		L.rear_hull_distance_root_daggerboard,
		-L.radial_distance_daggerboard - L.span_daggerboard / 2 } -
		s_C_R_C;
	const v3 daggerboard_cof_position_inertial =
		state.position + state.attitude * s_daggerboard_cof_craft;
	const water_state<T> daggerboard_water_state = compute_water_state(time,
		daggerboard_cof_position_inertial,
		state.water_current_direction, state.water_current_speed,
		state.wave_direction, state.wave_height, state.wavelength,
		state.wave_period, state.g);
	const foil_contribution<T> daggerboard_contribution =
		compute_foil_contribution(daggerboard_water_state.velocity,
			daggerboard_frame_to_craft, state.attitude,
			state.velocity, state.angular_velocity,
			s_daggerboard_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_daggerboard,
			L.span_daggerboard, *state.foil);

	// Ballast Drag
	const v3 s_B_C_C = s_B_R_C - s_C_R_C;
	const v3 ballast_velocity_inertial = state.velocity +
		state.attitude * (state.angular_velocity.cross(s_B_C_C));
	const v3 ballast_cof_position_inertial =
		state.position + state.attitude * s_B_C_C;
	const water_state<T> ballast_water_state = compute_water_state(time,
		ballast_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const v3 relative_velocity_ballast_inertial =
		ballast_water_state.velocity - ballast_velocity_inertial;
	const T u_ballast = relative_velocity_ballast_inertial.norm();
	const v3 ballast_drag_dir_inertial =
		relative_velocity_ballast_inertial.normalized();

	// const T ballast_re = state.density_seawater * u_ballast *
	// 	L.diameter_ballast / state.dynamic_viscosity_seawater;
	const T ballast_q = state.density_seawater * u_ballast * u_ballast / 2;

	// const T ballast_cd = cd_smooth_sphere_cross_flow(ballast_re);
	const T ballast_cd = 0.04;
	const T ballast_area = pi * L.diameter_ballast * L.diameter_ballast / 4;

	const v3 ballast_drag = ballast_q * ballast_area * ballast_cd *
		ballast_drag_dir_inertial;

	const v3 ballast_moment =
		s_B_C_C.cross(state.attitude.inverse() * ballast_drag);

	// TODO: Look into reducing drag across the board!

	// Gravity
	const v3 weight = -craft_mass * state.g * v3::UnitZ();

	// Hull drag:
	// Two components:
	// Along axis
	// Off axis
	const v3 s_hull_cof_craft = v3{ 0, L.length_hull / 2, 0 } - s_C_R_C;
	const v3 hull_cof_position_inertial =
		state.position + state.attitude * s_hull_cof_craft;
	const water_state<T> hull_water_state = compute_water_state(time,
		hull_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const v3 relative_velocity_hull_inertial =
		hull_water_state.velocity - state.velocity;
	const v3 relative_velocity_hull_craft =
		state.attitude.inverse() * relative_velocity_hull_inertial;

	const v3 along_axis_rel_vel_hull_craft{ 0,
		relative_velocity_hull_craft.y(), 0 };
	const T along_axis_u = along_axis_rel_vel_hull_craft.norm();
	const v3 along_axis_dir = along_axis_rel_vel_hull_craft.normalized();

	const v3 off_axis_rel_vel_hull_craft{ relative_velocity_hull_craft.x(),
		0, relative_velocity_hull_craft.z() };
	const T off_axis_u = off_axis_rel_vel_hull_craft.norm();
	const v3 off_axis_dir = off_axis_rel_vel_hull_craft.normalized();

	const T craft_frontal_area =
		pi * L.outer_diameter_hull * L.outer_diameter_hull / 4;
	// const T L_D = L.length_hull / L.outer_diameter_hull;
	axial_re = along_axis_u * L.outer_diameter_hull *
		state.density_seawater / state.dynamic_viscosity_seawater;
	(void)axial_re;
	// const T cd_frontal = cd_axial_cylinder(axial_re, L_D);
	// const T cd_frontal = cd_finite_cylinder_axial_flow(L_D);
	const T cd_frontal = 0.04; // Something more streamlined?
	const T q_along =
		state.density_seawater * along_axis_u * along_axis_u / 2;
	const v3 drag_along_axis = state.attitude *
		(cd_frontal * q_along * craft_frontal_area * along_axis_dir);

	const T off_axis_re = state.density_seawater * off_axis_u *
		L.outer_diameter_hull / state.dynamic_viscosity_seawater;
	const T cd_off_axis = cd_smooth_cylinder_cross_flow(off_axis_re);
	const T q_off_axis =
		state.density_seawater * off_axis_u * off_axis_u / 2;
	const T craft_side_area = L.length_hull * L.outer_diameter_hull;
	const v3 drag_off_axis = state.attitude *
		(cd_off_axis * q_off_axis * craft_side_area * off_axis_dir);

	// This is wrong as hell!
	// I'm going to assume the off-axis contribution will be minimal in general
	// due to buoyancy and keel effect of daggerboard and rudder.

	// We can plot these quantities assumed to be small--sweep angle,
	// off-plane wind, off-axis hull velocity, change in MOI/COM, etc.--and see
	// how small they really are.

	// Buoyancy applies to all bodies technically but we'll only compute it for
	// hull, rudder, daggerboard, and ballast.
	// Hull

	const v3 craft_forward = state.attitude * v3::UnitY();

	const v3 cylinder_axis = craft_forward.dot(hull_water_state.normal) <
			0 ?
		-craft_forward :
		craft_forward;

	const T off_vertical_angle =
		angle_between(cylinder_axis, hull_water_state.normal);
	const cylinder_plane_clip_result<T> clip_res =
		non_unit_cylinder_plane_clip(hull_water_state.clip_depth,
			L.outer_diameter_hull, L.length_hull,
			off_vertical_angle, cylinder_plane_clip_eps<T>());

	const v3 buoyancy_force_hull = hull_water_state.normal *
		state.density_seawater * state.g * clip_res.volume *
		hull_water_state.density_factor;

	const v3 right = cylinder_axis.cross(hull_water_state.normal);
	const v3 com_up = right.cross(cylinder_axis);
	const v3 origin_buoyancy_force = state.position +
		cylinder_axis * clip_res.cov_x + com_up * clip_res.cov_y;

	const v3 buoyancy_moment = state.attitude.inverse() *
		(origin_buoyancy_force - state.position)
			.cross(buoyancy_force_hull);

	const v3 buoyancy_force_ballast = ballast_water_state.normal *
		state.density_seawater * state.g * ballast_volume *
		ballast_water_state.density_factor;

	const v3 buoyancy_moment_ballast = s_B_C_C.cross(
		state.attitude.inverse() * buoyancy_force_ballast);

	const T rudder_volume = rudder_props.mass / L.density_rudder;
	const v3 buoyancy_force_rudder = rudder_water_state.normal *
		state.density_seawater * state.g * rudder_volume *
		rudder_water_state.density_factor;

	const v3 buoyancy_moment_rudder = s_RudCOM_C_C.cross(
		state.attitude.inverse() * buoyancy_force_rudder);

	const T canard_volume = canard_props.mass / L.density_canard;
	const v3 buoyancy_force_canard = canard_water_state.normal *
		state.density_seawater * state.g * canard_volume *
		canard_water_state.density_factor;

	const v3 buoyancy_moment_canard = s_CanCOM_C_C.cross(
		state.attitude.inverse() * buoyancy_force_canard);

	const T daggerboard_volume =
		daggerboard_props.mass / L.density_daggerboard;
	const v3 buoyancy_force_daggerboard = daggerboard_water_state.normal *
		state.density_seawater * state.g * daggerboard_volume *
		daggerboard_water_state.density_factor;

	const v3 buoyancy_moment_daggerboard = s_DagCOM_C_C.cross(
		state.attitude.inverse() * buoyancy_force_daggerboard);

	// Compute command velocities:

	// Ultimate goal: Maintain stability, achieve goals
	// TODO: Goal prioritization?
	// What happens when we can achieve lift goal but not roll stability goal?
	// E.g. Low speed, high wind. Sail can produce a bunch of lift (and thus
	// moment) but the daggerboard and rudder cannot compensate.
	// Deal with this later

	// TODO: These are all zero, fill them!
	aan(ballast_drag);
	aan(weight);
	aan(drag_along_axis);
	aan(drag_off_axis);
	aan(buoyancy_force_hull);
	aan(buoyancy_force_ballast);
	aan(buoyancy_force_rudder);
	aan(buoyancy_force_canard);
	aan(buoyancy_force_daggerboard);

	// TODO: Craft bobs forward and backward endlessly. Can we add some
	// rotational damping?

	// This hull fraction often results in the craft not floating properly.
	// It sinks rather fast where I think it shouldn't. Perhaps I'm wrong.
	const T total_hull_volume = M_PI * L.outer_diameter_hull *
		L.outer_diameter_hull / 4 * L.length_hull;
	const T hull_fraction = clip_res.volume / total_hull_volume;

	// Motor for testing
	// const T speed = state.velocity.norm();
	// const T target_speed = 2;
	// const T motor_p = 100;
	// const v3 motor_force = state.attitude *
	// 	(v3::UnitY() *
	// 		std::max(motor_p * (target_speed - speed), T(0)));

	const v3 pyr = state.pyr();

	// We need to handle slow starts!
	const v3 relative_velocity = hull_water_state.velocity - state.velocity;

	const bool slow_start = relative_velocity.norm() < 0.1f;

	// Roll control
	// It works like this:
	// 1. Stability: Counter roll moments produced by sail, rudder, etc. If it
	// can maintain roll at zero, it can keep it stable.
	// 2. Bring the roll gradually back to zero. Some PI on the roll error could
	// work here.
	//
	// Take these two output torques, compute the daggerboard angle necessary to
	// produce them, and command the daggerboard to that angle.
	constexpr T deg = M_PI / 180;
	const T maximum_daggerboard_angle = 30 * deg;
	const T maximum_rudder_angle = 30 * deg;

	const v3 moment_from_everything_minus_daggerboard =
		sail_contribution.body_moment +
		rudder_contribution.body_moment +
		canard_contribution.body_moment +
		// daggerboard_contribution.body_moment +
		ballast_moment + buoyancy_moment + buoyancy_moment_ballast +
		buoyancy_moment_rudder + buoyancy_moment_daggerboard;
	// Here's the computed moment from everything minus the daggerboard.
	// We should counter this (the craft roll component anyway).

	// Daggerboard control
	const T roll_error = state.command_roll - pyr.z();
	const T roll_error_derivative = -state.angular_velocity.y();

	const T righting_torque = state.roll_pid.p * roll_error +
		state.roll_pid.i * state.roll_error_integrated +
		state.roll_pid.d * roll_error_derivative;

	const T desired_torque_from_daggerboard =
		righting_torque + -moment_from_everything_minus_daggerboard.y();

	T low_command_angle = -maximum_daggerboard_angle;
	T high_command_angle = maximum_daggerboard_angle;

	auto moment_func = [&](T angle) {
		const m3 foil_frame_to_craft = rotz(angle);
		const foil_contribution<T> fc = compute_foil_contribution(
			daggerboard_water_state.velocity, foil_frame_to_craft,
			state.attitude, state.velocity, state.angular_velocity,
			s_daggerboard_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_daggerboard,
			L.span_daggerboard, *state.foil);

		return fc.body_moment.y() - desired_torque_from_daggerboard;
	};

	const std::optional<T> daggerboard_desired_angle =
		bisection(moment_func, low_command_angle, high_command_angle,
			T(1e-2 * deg));

	const T rpm = 2 * M_PI / 60;
	const T max_motor_speed = 6 * rpm;
	const T speed_scale = 10;
	const T really_desired_daggerboard_angle = slow_start ?
		T(0) :
		daggerboard_desired_angle.value_or(state.daggerboard_angle);
	const T angle_error =
		really_desired_daggerboard_angle - state.daggerboard_angle;
	const T command_motor_speed = angle_error * speed_scale;

	const T daggerboard_velocity = std::clamp(
		command_motor_speed, -max_motor_speed, max_motor_speed);

	// Rudder control
	const v3 moment_from_everything_minus_rudder =
		sail_contribution.body_moment +
		// rudder_contribution.body_moment +
		canard_contribution.body_moment +
		daggerboard_contribution.body_moment + ballast_moment +
		buoyancy_moment + buoyancy_moment_ballast +
		buoyancy_moment_rudder + buoyancy_moment_daggerboard;

	const v3 command_forward = rotz(-state.command_yaw) * v3::UnitY();
	const v3 command_forward_craft =
		state.attitude.inverse() * command_forward;
	const v3 command_forward_craft_flat =
		v3{ command_forward_craft.x(), command_forward_craft.y(), 0 };

	auto nice_sqrt = [](auto f) {
		if (f >= 0) {
			return std::sqrt(f);
		}

		return -std::sqrt(-f);
	};
	const T yaw_error =
		nice_sqrt(command_forward_craft_flat.cross(v3::UnitY()).z());
	// This also works.
	// const T yaw_error = std::atan2(command_forward_craft.x(), command_forward_craft.y());
	const T yaw_error_derivative = state.angular_velocity.z();

	const T yawing_torque = state.yaw_pid.p * yaw_error +
		state.yaw_pid.i * state.yaw_error_integrated +
		state.yaw_pid.d * yaw_error_derivative;

	const T desired_torque_from_rudder =
		-yawing_torque + -moment_from_everything_minus_rudder.z();

	auto rudder_moment_func = [&](T angle) {
		const m3 foil_frame_to_craft = rotz(angle);
		const foil_contribution<T> fc = compute_foil_contribution(
			rudder_water_state.velocity, foil_frame_to_craft,
			state.attitude, state.velocity, state.angular_velocity,
			s_rudder_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_rudder,
			L.span_rudder, *state.foil);

		return fc.body_moment.z() - desired_torque_from_rudder;
	};

	const std::optional<T> rudder_desired_angle =
		bisection(rudder_moment_func, -maximum_rudder_angle,
			maximum_rudder_angle, T(1e-2 * deg));

	const T rudder_really_desired_angle = false && slow_start ?
		0 :
		rudder_desired_angle.value_or(state.rudder_angle);
	const T rudder_angle_error =
		rudder_really_desired_angle - state.rudder_angle;
	const T command_rudder_motor_speed = rudder_angle_error * speed_scale;

	const T rudder_velocity = std::clamp(
		command_rudder_motor_speed, -max_motor_speed, max_motor_speed);

	const auto angle_increments = 360;

	auto score = [&](T angle) {
		const m3 foil_frame_to_craft = rotz(angle);
		const foil_contribution<T> fc = compute_foil_contribution(
			wind_velocity_inertial, foil_frame_to_craft,
			state.attitude, state.velocity, state.angular_velocity,
			s_sail_cof_craft, state.density_air,
			state.dynamic_viscosity_air, L.chord_sail, L.span_sail,
			*state.foil);
		const v3 craft_force =
			state.attitude.inverse() * fc.inertial_force;

		if (slow_start && fc.aoa > 25) {
			return T(-1000);
		}

		return craft_force.y();
	};

	std::vector<std::pair<T, T> > scores_by_angle;

	for (auto i = 0; i < angle_increments; i++) {
		const T angle =
			2 * M_PI * static_cast<float>(i) / angle_increments;
		scores_by_angle.push_back({ angle, score(angle) });
	}

	best_sail_angle = state.sail_angle;
	best_sail_angle_score = -1000;
	constexpr auto window_width = 2;
	std::array<T, window_width * 2 + 1> window;

	auto safe_mod = [](auto v, auto m) {
		if (v < 0) {
			return (v + m) % m;
		}

		return v % m;
	};

	auto to_pos_ang = [](T ang) {
		ang = fmod(ang, 2 * M_PI);

		if (ang < 0) {
			ang += 2 * M_PI;
		}

		return ang;
	};

	auto angle_distance = [&](T frm, T to) -> T {
		frm = to_pos_ang(frm);
		to = to_pos_ang(to);

		const T sail_angle_error_direct = to - frm;

		if (sail_angle_error_direct > M_PI) {
			return 2 * M_PI - sail_angle_error_direct;
		} else if (sail_angle_error_direct < -M_PI) {
			return 2 * M_PI + sail_angle_error_direct;
		} else {
			return sail_angle_error_direct;
		}
	};

	const T sail_angle_threshold = 45 * deg;

	for (size_t i = 0; i < scores_by_angle.size(); i++) {
		if (std::abs(angle_distance(scores_by_angle[i].first,
			    state.sail_angle)) > sail_angle_threshold) {
			continue;
		}

		for (auto j = -window_width; j <= window_width; j++) {
			window[j + window_width] =
				scores_by_angle[safe_mod(i + j,
							scores_by_angle.size())]
					.second;
		}

		std::nth_element(window.begin(), window.begin() + window_width,
			window.end());

		if (window[window_width] > best_sail_angle_score) {
			best_sail_angle = scores_by_angle[i].first;
			best_sail_angle_score = window[window_width];
		}
	}

	const T sail_angle_error =
		angle_distance(state.sail_angle, best_sail_angle);
	const T command_sail_motor_speed = sail_angle_error * speed_scale;

	const T sail_velocity = std::clamp(
		command_sail_motor_speed, -max_motor_speed, max_motor_speed);

	// std::cerr << time << ": " << rudder_desired_angle.value_or(404 * deg) / deg << "\n";

	const v3 inertial_forces = sail_contribution.inertial_force +
		rudder_contribution.inertial_force +
		canard_contribution.inertial_force +
		daggerboard_contribution.inertial_force + ballast_drag +
		weight + (drag_along_axis + drag_off_axis) * hull_fraction +
		buoyancy_force_hull + buoyancy_force_ballast +
		buoyancy_force_rudder + buoyancy_force_canard +
		buoyancy_force_daggerboard; // + motor_force;
	const v3 craft_moments = sail_contribution.body_moment +
		rudder_contribution.body_moment +
		canard_contribution.body_moment +
		daggerboard_contribution.body_moment + ballast_moment +
		buoyancy_moment + buoyancy_moment_ballast +
		buoyancy_moment_rudder + buoyancy_moment_canard +
		buoyancy_moment_daggerboard;

	aan(inertial_forces);
	aan(craft_moments);

	const Eigen::Vector3<T> accel = inertial_forces / craft_mass;

	const Eigen::Vector3<T> ang_accel = moi.inverse() *
		(-(state.angular_velocity.cross(moi * state.angular_velocity)) +
			craft_moments); // (10.10)

	sim_deriv<T> ret;
	ret.velocity = state.velocity;
	ret.acceleration = accel;
	ret.angular_velocity = state.angular_velocity;
	ret.angular_acceleration = ang_accel,
	ret.rudder_angular_velocity = rudder_velocity;
	ret.daggerboard_angular_velocity = daggerboard_velocity;
	ret.sail_angular_velocity = sail_velocity;
	ret.roll_error = roll_error;
	ret.yaw_error = yaw_error;

	return ret;
}

template <class T>
void gen_hull_body_points(
	std::vector<diff_area<T> > &hull_body_points, craft_layout<T> layout)
{
	T L = layout.length_hull;
	T D = layout.outer_diameter_hull;

	T side_area = M_PI * D * L;
	T circle_area = M_PI * D * D / 4;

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
			T theta = 2 * M_PI * t / div_side_ang;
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