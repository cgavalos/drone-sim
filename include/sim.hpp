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
#include "craft_layout.hpp"
#include "aero_shapes.hpp"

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

	sim_state<T> operator+(sim_deriv<T> const &deriv) const;
};

template <class T> struct foil_contribution {
	Eigen::Vector3<T> inertial_force;
	Eigen::Vector3<T> body_moment;
	T re;
	T aoa;
};

template <class T> struct water_state {
	Eigen::Vector3<T> normal;
	Eigen::Vector3<T> velocity;
	T height;
	T clip_depth;
	T density_factor;
	T mean_fluid_speed;
};

template <class T> struct control_response {
	T rudder_velocity;
	T daggerboard_velocity;
	T sail_velocity;
	T roll_error;
	T yaw_error;
};

enum stw_regime {
	STW_REGIME_REVERSE,
	STW_REGIME_VERY_SLOW,
	STW_REGIME_SLOW,
	STW_REGIME_NORMAL
};

template <class T> struct debug_quantities {
	T best_sail_angle = 0;
	T best_sail_angle_score = 0;
	T axial_re = 0;
	std::optional<T> rudder_desired_angle = std::nullopt;
	std::optional<T> daggerboard_desired_angle = std::nullopt;
	T effective_command_yaw;
	enum stw_regime regime;
	T rudder_re;
	Eigen::Vector3<T> rudder_force;
	T rudder_aoa;
	T sail_aoa;
	T sail_re;
	T daggerboard_aoa;
	T daggerboard_re;
	T canard_aoa;
	T canard_re;
};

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

template <class T>
Eigen::Vector3<T> wind_velocity_inertial(sim_state<T> const &state)
{
	return rotz(-state.wind_direction) * -Eigen::Vector3<T>::UnitY() *
		state.wind_speed;
}

template <class T>
sim_state<T> sim_state<T>::operator+(sim_deriv<T> const &deriv) const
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
	assert(!std::isnan(deriv.yaw_error));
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

template <class T> void null_check(Eigen::Vector3<T> total_force)
{
	if (std::isnan(total_force.x()) || std::isnan(total_force.y()) ||
		std::isnan(total_force.z())) {
		exit(EXIT_FAILURE);
	}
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
	constexpr T deg = std::numbers::pi / 180;
	const T aoa_foil = std::acos(-drag_dir_air_planar.y()) / deg;

	const T cl_section_foil = foil.cl(aoa_foil, re_foil);
	const T cd_section_foil = foil.cd(aoa_foil, re_foil);
	const T cmc4_foil = foil.cmc4(aoa_foil, re_foil);

	// How do we get lift and drag vectors?
	// Drag is directly along wind direction.
	// Lift is perpendicular. It's
	const v3 dd = drag_dir_air_planar;
	const T foil_q = fluid_density * u_fluid * u_fluid / 2;
	const v3 lift_dir_air_planar = dd.x() >= 0 ? v3{ -dd.y(), dd.x(), 0 } :
						     v3{ dd.y(), -dd.x(), 0 };
	const T foil_area = chord * span;
	const T A = span / chord; // Aspect ratio

	// Let's use lifting line reduction of lift coefficient.
	// We're trying to add physical phenomena so that they're acknowledged.
	// This simulation is intended to assess potential for further study,
	// not final performance.
	// From p.137: C_L = C_l_alpha * (A / (A + 2)) * alpha
	// Because it's using the lift slope, this probably applies to the
	// region near zero AoA. Who cares!
	//
	// We'll apply the scaling factor to the whole lift curve.

	// From p.137 and purported to be more accurate.
	const T lift_reduction_factor = A / (A + 2 * (A + 4) / (A + 2));
	const T cl_foil = cl_section_foil * lift_reduction_factor;

	// Let's add induced drag. Nothing snooty...
	// Delta is a constant for a given planform shape...
	// p187 Aerodynamics, Aeronautics and Flight Mechanics, McCormick
	// Why not assume elliptical lift? It's wrong anyway.
	// const T delta = 0.000001234567;
	// Let's do Oswald efficiency factor.
	// That way we can just use the given value in the book.
	const T oswald = 0.89; // From p.194 of same.

	// Not sure if this is correct.
	// Induced drag is the reason for the reduction in lift.
	// Should this calculation use the section or the actual?
	// Let's be kind to ourselves.
	const T cl_for_induced_drag = cl_foil;

	const T cd_foil = cd_section_foil +
		cl_for_induced_drag * cl_for_induced_drag /
			(std::numbers::pi * A * oswald);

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
	ret.re = re_foil;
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

template <class T>
water_state<T> compute_water_state(T time, Eigen::Vector3<T> position,
	T current_direction, T current_speed, T wave_direction, T wave_height,
	T wavelength, T wave_period, T gravitational_acceleration)
{
	using v3 = Eigen::Vector3<T>;

	const v3 water_velocity_inertial =
		rotz(-current_direction) * -v3::UnitY() * current_speed;

	const v3 wave_direction_vector = rotz(-wave_direction) * -v3::UnitY();

	const T x = wave_direction_vector.dot(position);
	const T y = position.z();
	const Eigen::Vector2<T> wave_position{ x, y };

	const T k = 2 * std::numbers::pi / wavelength;
	const T eps = k * wave_height / 2;
	const T omega = 2 * std::numbers::pi / wave_period;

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
			return std::nullopt;
		}
	}

	return (low + high) / 2;
}

template <class T>
Eigen::Vector3<T> velocity_through_water_craft(
	sim_state<T> const &state, T time)
{
	using v3 = Eigen::Vector3<T>;
	const craft_layout<T> &L = state.layout;
	const v3 s_hull_cof_craft = v3{ 0, L.length_hull / 2, 0 } -
		mass_properties(L, state.sail_angle, state.daggerboard_angle,
			state.rudder_angle)
			.s_C_R_C;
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

template <class T>
Eigen::Vector3<T> compute_pitch_yaw_roll(sim_state<T> const &state)
{
	using v3 = Eigen::Vector3<T>;
	const v3 forward = (state.attitude * v3::UnitY()).normalized();
	const T pitch = std::numbers::pi / 2 - std::acos(forward.z());
	const v3 world_up_in_craft =
		(state.attitude.inverse() * v3::UnitZ()).normalized();
	const T roll =
		std::atan2(-world_up_in_craft.x(), world_up_in_craft.z());
	const T yaw = std::atan2(forward.x(), forward.y());
	return { pitch, yaw, roll };
}

template <class T> Eigen::Vector3<T> flat(Eigen::Vector3<T> v)
{
	return { v.x(), v.y(), 0 };
}

template <class T> T to_pos_ang(T ang)
{
	ang = fmod(ang, 2 * std::numbers::pi);

	if (ang < 0) {
		ang += 2 * std::numbers::pi;
	}

	return ang;
}

template <class T> T angle_distance(T frm, T to)
{
	frm = to_pos_ang(frm);
	to = to_pos_ang(to);

	const T sail_angle_error_direct = to - frm;

	if (sail_angle_error_direct > std::numbers::pi) {
		return 2 * std::numbers::pi - sail_angle_error_direct;
	} else if (sail_angle_error_direct < -std::numbers::pi) {
		return 2 * std::numbers::pi + sail_angle_error_direct;
	} else {
		return sail_angle_error_direct;
	}
}

template <class T> Eigen::Vector3<T> heading_direction(T heading)
{
	return rotz(-heading) * Eigen::Vector3<T>::UnitY();
}

template <class T> T nice_sqrt(T f)
{
	if (f >= 0) {
		return std::sqrt(f);
	}

	return -std::sqrt(-f);
}

template <class T>
control_response<T> compute_control_response(sim_state<T> const &state,
	water_state<T> const &hull_water_state,
	water_state<T> const &rudder_water_state,
	water_state<T> const &daggerboard_water_state,
	foil_contribution<T> const &daggerboard_contribution,
	foil_contribution<T> const &rudder_contribution,
	const Eigen::Vector3<T> moment_from_everything,
	const Eigen::Vector3<T> daggerboard_moment,
	const Eigen::Vector3<T> rudder_moment,
	const Eigen::Vector3<T> s_daggerboard_cof_craft,
	const Eigen::Vector3<T> s_rudder_cof_craft,
	const Eigen::Vector3<T> s_sail_cof_craft, debug_quantities<T> &debug)
{
	// Collected observations:
	// There are different regimes of operation:
	// * Very slow movement: where roll and yaw control are very limited
	// * Slow movement: where roll and yaw control are limited but present
	// * Normal movement: where STW is high enough to support proper control
	//
	// Ideally we'd remain in normal movement regime under all circumstances.
	// Worst case performance concerns require us to consider the other regimes
	// and plan for making our way out of them.
	//
	// Non-normal movement regimes are touchy and should be unburdened as much
	// as possible. Relax yaw constraints and aim to keep the craft in a good
	// mid-range tack--beam reach perhaps--to enable the gaining of speed before
	// following command yaw.
	//
	// L/D ratio matters for control surfaces.
	// It is likely better to operate a surface below desired lift for a time
	// than to create higher drag than necessary.
	//
	// We should have a smart sail setting when sailing into the wind.
	// We shouldn't sail into the wind in general but having an intelligent
	// setting when doing so would prevent dumb maneuvers.
	//
	// What happens if we're being swept backwards?
	// What are the goals for each regime?
	// To reach the next one up, or to maintain normal regime if in normal
	// regime.

	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;
	constexpr T deg = std::numbers::pi / 180;

	const v3 pyr = compute_pitch_yaw_roll(state);
	const craft_layout<T> &L = state.layout;

	// We need to handle slow starts!
	const T stw = (state.attitude.inverse() * state.velocity -
		hull_water_state.velocity)
			      .y();

	enum stw_regime regime;

	if (stw < 0) {
		regime = STW_REGIME_REVERSE;
	} else if (stw < T(0.25)) {
		regime = STW_REGIME_VERY_SLOW;
	} else if (stw < T(0.5)) {
		regime = STW_REGIME_SLOW;
	} else {
		regime = STW_REGIME_NORMAL;
	}

	const v3 wvi = wind_velocity_inertial(state);

	// const bool sailing_into_wind =
	// 	angle_between(flat(state.velocity), wvi) <= 45 * deg;

	debug.regime = regime;

	// Roll control
	// It works like this:
	// 1. Stability: Counter roll moments produced by sail, rudder, etc. If it
	// can maintain roll at zero, it can keep it stable.
	// 2. Bring the roll gradually back to zero. Some PI on the roll error could
	// work here.
	//
	// Take these two output torques, compute the daggerboard angle necessary to
	// produce them, and command the daggerboard to that angle.
	// Max L/D ratio for this foil occurs somewhere between 0 and 10deg.
	// Perhaps not limit to that much but design to stay well within that range?
	// Max lift is generally 45 degrees for NACA0012 until high Re.

	const v3 moment_from_everything_minus_daggerboard =
		moment_from_everything - daggerboard_moment;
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

	auto moment_func = [&](T angle) {
		const m3 foil_frame_to_craft = rotz(angle);
		const foil_contribution<T> fc = compute_foil_contribution(
			daggerboard_water_state.velocity, foil_frame_to_craft,
			state.attitude, state.velocity, state.angular_velocity,
			s_daggerboard_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_daggerboard,
			L.span_daggerboard, *state.foil);
		aan(fc.body_moment);

		return fc.body_moment.y() - desired_torque_from_daggerboard;
	};

	const T max_daggerboard_goal_angle =
		state.foil->aoa_max_l_d(daggerboard_contribution.re) * deg;
	const std::optional<T> daggerboard_desired_angle =
		bisection(moment_func, -max_daggerboard_goal_angle*2,
			max_daggerboard_goal_angle*2, T(1e-2 * deg));
	debug.daggerboard_desired_angle = daggerboard_desired_angle;

	const T rpm = 2 * std::numbers::pi / 60;
	const T max_motor_speed = 6 * rpm;
	const T speed_scale = 10;
	const T goal_daggerboard_angle = std::clamp(
		daggerboard_desired_angle.value_or(0),
		-max_daggerboard_goal_angle, max_daggerboard_goal_angle);
	const T angle_error = goal_daggerboard_angle - state.daggerboard_angle;
	const T command_motor_speed = angle_error * speed_scale;

	const T daggerboard_velocity = std::clamp(
		command_motor_speed, -max_motor_speed, max_motor_speed);

	// Rudder control
	const v3 moment_from_everything_minus_rudder =
		moment_from_everything - rudder_moment;

	// This varies by regime.
	T effective_command_yaw = state.command_yaw;
	const v3 flat_forward = flat(state.attitude * v3::UnitY()).normalized();

	if (regime != STW_REGIME_NORMAL) {
		// Pick closest beam reach.
		T beam_reach_1 = state.wind_direction + std::numbers::pi / 2;
		T beam_reach_2 = state.wind_direction - std::numbers::pi / 2;

		if (angle_between(
			    heading_direction(beam_reach_1), flat_forward) <
			angle_between(heading_direction(beam_reach_2),
				flat_forward)) {
			effective_command_yaw = beam_reach_1;
		} else {
			effective_command_yaw = beam_reach_2;
		}
	}

	debug.effective_command_yaw = effective_command_yaw;
	const v3 command_forward = heading_direction(effective_command_yaw);
	aan(command_forward);
	aan(flat_forward);
	const T Q = command_forward.cross(flat_forward).z();
	assert(!std::isnan(Q));
	const T heading_error = std::asin(std::clamp(Q, T(-1), T(1)));

	// Let's use angular velocity PID control rather than angle control.
	// Five seconds for a tacking maneuver.
	const T max_yawing_rate = 90 * deg / 5 * 2;
	// A heading error of 5 degrees should yield the maximum yawing rate.
	// 10 deg * scale = max_yawing_rate;
	const T heading_speed_scale = max_yawing_rate / (10 * deg);
	const T desired_yawing_rate = std::clamp(heading_error * heading_speed_scale, -max_yawing_rate, max_yawing_rate);

	const T current_yawing_rate = -(state.attitude * state.angular_velocity).z();
	const T yaw_error = desired_yawing_rate - current_yawing_rate;
	const T yaw_error_derivative = 0; // Zero for now.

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
		aan(fc.body_moment);

		return fc.body_moment.z() - desired_torque_from_rudder;
	};

	const T max_rudder_goal_angle =
		state.foil->aoa_max_l_d(rudder_contribution.re) * deg;
	const std::optional<T> rudder_desired_angle =
		bisection(rudder_moment_func, -max_rudder_goal_angle*2,
			max_rudder_goal_angle*2, T(1e-2 * deg));
	debug.rudder_desired_angle = rudder_desired_angle;

	const T goal_rudder_angle = std::clamp(rudder_desired_angle.value_or(0),
		-max_rudder_goal_angle, max_rudder_goal_angle);
	const T rudder_angle_error = goal_rudder_angle - state.rudder_angle;
	const T command_rudder_motor_speed = rudder_angle_error * speed_scale;

	const T rudder_velocity = std::clamp(
		command_rudder_motor_speed, -max_motor_speed, max_motor_speed);

	const auto angle_increments = 360;

	auto score = [&](T angle) {
		const m3 foil_frame_to_craft = rotz(angle);
		const foil_contribution<T> fc = compute_foil_contribution(wvi,
			foil_frame_to_craft, state.attitude, state.velocity,
			state.angular_velocity, s_sail_cof_craft,
			state.density_air, state.dynamic_viscosity_air,
			L.chord_sail, L.span_sail, *state.foil);
		const v3 craft_force =
			state.attitude.inverse() * fc.inertial_force;

		// TODO: Only choose low-aoa settings, for now...
		if (fc.aoa > 60) {
			return T(-1000);
		}

		switch (regime) {
		case STW_REGIME_REVERSE:
		case STW_REGIME_VERY_SLOW:
			// Avoid excessive off-keel force.
			return craft_force.normalized().y();
		case STW_REGIME_SLOW:
		case STW_REGIME_NORMAL:
			// Go for max forward force.
			return craft_force.y();
		}

		PROGRAMMER_ERROR;
		return T(404);
	};

	std::vector<std::pair<T, T> > scores_by_angle;

	for (auto i = 0; i < angle_increments; i++) {
		const T angle = 2 * std::numbers::pi * static_cast<float>(i) /
			angle_increments;
		scores_by_angle.push_back({ angle, score(angle) });
	}

	T best_sail_angle = state.sail_angle;
	T best_sail_angle_score = -1000;
	constexpr auto window_width = 5;
	std::array<T, window_width * 2 + 1> window;

	auto safe_mod = [](auto v, auto m) {
		if (v < 0) {
			return (v + m) % m;
		}

		return v % m;
	};

	const T sail_angle_threshold = 180 * deg;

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

	debug.best_sail_angle = best_sail_angle;
	debug.best_sail_angle_score = best_sail_angle_score;

	const T sail_angle_error =
		angle_distance(state.sail_angle, best_sail_angle);
	const T command_sail_motor_speed = sail_angle_error * speed_scale;

	const T sail_velocity = std::clamp(
		command_sail_motor_speed, -max_motor_speed, max_motor_speed);

	control_response<T> ret;
	ret.rudder_velocity = rudder_velocity;
	ret.daggerboard_velocity = daggerboard_velocity;
	ret.sail_velocity = sail_velocity;
	ret.roll_error = roll_error;
	ret.yaw_error = yaw_error;
	return ret;
}

template <class T>
sim_deriv<T> compute_sim_deriv(
	T time, sim_state<T> const &state, debug_quantities<T> &debug)
{
	using v3 = Eigen::Vector3<T>;
	// using m3 = Eigen::Matrix3<T>;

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

	const craft_mass_properties<T> mp = mass_properties(L, state.sail_angle,
		state.daggerboard_angle, state.rudder_angle);

	// Compute lift, drag, and moment for each foil.
	const v3 wvi = wind_velocity_inertial(state);
	const v3 s_sail_cof_craft = v3{ 0, L.rear_hull_distance_root_sail,
		L.radial_distance_sail + L.span_sail / 2 } -
		mp.s_C_R_C;
	const foil_contribution<T> sail_contribution =
		compute_foil_contribution(wvi, mp.sail_frame_to_craft,
			state.attitude, state.velocity, state.angular_velocity,
			s_sail_cof_craft, state.density_air,
			state.dynamic_viscosity_air, L.chord_sail, L.span_sail,
			*state.foil);

	// TODO: Have this water velocity vary and account for wave velocity!
	// No single water velocity!
	const v3 s_rudder_cof_craft = v3{ 0, L.rear_hull_distance_root_rudder,
		-L.radial_distance_rudder - L.span_rudder / 2 } -
		mp.s_C_R_C;
	const v3 rudder_cof_position_inertial =
		state.position + state.attitude * s_rudder_cof_craft;
	const water_state<T> rudder_water_state = compute_water_state(time,
		rudder_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const foil_contribution<T> rudder_contribution =
		compute_foil_contribution(rudder_water_state.velocity,
			mp.rudder_frame_to_craft, state.attitude,
			state.velocity, state.angular_velocity,
			s_rudder_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_rudder,
			L.span_rudder, *state.foil);

	debug.rudder_re = rudder_contribution.re;
	debug.rudder_force = rudder_contribution.inertial_force;

	const v3 s_canard_cof_craft = v3{ 0, L.rear_hull_distance_root_canard,
		-L.radial_distance_canard - L.span_canard / 2 } -
		mp.s_C_R_C;
	const v3 canard_cof_position_inertial =
		state.position + state.attitude * s_canard_cof_craft;
	const water_state<T> canard_water_state = compute_water_state(time,
		canard_cof_position_inertial, state.water_current_direction,
		state.water_current_speed, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);
	const foil_contribution<T> canard_contribution =
		compute_foil_contribution(canard_water_state.velocity,
			mp.canard_frame_to_craft, state.attitude,
			state.velocity, state.angular_velocity,
			s_canard_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_canard,
			L.span_canard, *state.foil);

	const v3 s_daggerboard_cof_craft = v3{ 0,
		L.rear_hull_distance_root_daggerboard,
		-L.radial_distance_daggerboard - L.span_daggerboard / 2 } -
		mp.s_C_R_C;
	const v3 daggerboard_cof_position_inertial =
		state.position + state.attitude * s_daggerboard_cof_craft;
	const water_state<T> daggerboard_water_state = compute_water_state(time,
		daggerboard_cof_position_inertial,
		state.water_current_direction, state.water_current_speed,
		state.wave_direction, state.wave_height, state.wavelength,
		state.wave_period, state.g);
	const foil_contribution<T> daggerboard_contribution =
		compute_foil_contribution(daggerboard_water_state.velocity,
			mp.daggerboard_frame_to_craft, state.attitude,
			state.velocity, state.angular_velocity,
			s_daggerboard_cof_craft, state.density_seawater,
			state.dynamic_viscosity_seawater, L.chord_daggerboard,
			L.span_daggerboard, *state.foil);

	// Ballast Drag
	const v3 ballast_velocity_inertial = state.velocity +
		state.attitude * (state.angular_velocity.cross(mp.s_B_C_C));
	const v3 ballast_cof_position_inertial =
		state.position + state.attitude * mp.s_B_C_C;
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
	const T ballast_area =
		std::numbers::pi * L.diameter_ballast * L.diameter_ballast / 4;

	const v3 ballast_drag = ballast_q * ballast_area * ballast_cd *
		ballast_drag_dir_inertial;

	const v3 ballast_moment =
		mp.s_B_C_C.cross(state.attitude.inverse() * ballast_drag);

	// TODO: Look into reducing drag across the board!

	// Gravity
	const v3 weight = -mp.mass * state.g * v3::UnitZ();

	// Hull drag:
	// Two components:
	// Along axis
	// Off axis
	const v3 s_hull_cof_craft = v3{ 0, L.length_hull / 2, 0 } - mp.s_C_R_C;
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

	const T craft_frontal_area = std::numbers::pi * L.outer_diameter_hull *
		L.outer_diameter_hull / 4;
	// const T L_D = L.length_hull / L.outer_diameter_hull;
	const T axial_re = along_axis_u * L.outer_diameter_hull *
		state.density_seawater / state.dynamic_viscosity_seawater;
	debug.axial_re = axial_re;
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
		state.density_seawater * state.g * mp.ballast_volume *
		ballast_water_state.density_factor;

	const v3 buoyancy_moment_ballast = mp.s_B_C_C.cross(
		state.attitude.inverse() * buoyancy_force_ballast);

	const v3 buoyancy_force_rudder = rudder_water_state.normal *
		state.density_seawater * state.g * mp.rudder_volume *
		rudder_water_state.density_factor;

	const v3 buoyancy_moment_rudder = mp.s_RudCOM_C_C.cross(
		state.attitude.inverse() * buoyancy_force_rudder);

	const v3 buoyancy_force_canard = canard_water_state.normal *
		state.density_seawater * state.g * mp.canard_volume *
		canard_water_state.density_factor;

	const v3 buoyancy_moment_canard = mp.s_CanCOM_C_C.cross(
		state.attitude.inverse() * buoyancy_force_canard);

	const v3 buoyancy_force_daggerboard = daggerboard_water_state.normal *
		state.density_seawater * state.g * mp.daggerboard_volume *
		daggerboard_water_state.density_factor;

	const v3 buoyancy_moment_daggerboard = mp.s_DagCOM_C_C.cross(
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

	// Motor for testing
	const T speed = state.velocity.norm();
	const T target_speed = 2;
	const T motor_p = 0;
	const v3 motor_force = state.attitude *
		(v3::UnitY() *
			std::max(motor_p * (target_speed - speed), T(0)));

	const v3 inertial_forces = sail_contribution.inertial_force +
		rudder_contribution.inertial_force +
		canard_contribution.inertial_force +
		daggerboard_contribution.inertial_force + ballast_drag +
		weight + drag_along_axis + drag_off_axis + buoyancy_force_hull +
		buoyancy_force_ballast + buoyancy_force_rudder +
		buoyancy_force_canard + buoyancy_force_daggerboard +
		motor_force;
	const v3 craft_moments = sail_contribution.body_moment +
		rudder_contribution.body_moment +
		canard_contribution.body_moment +
		daggerboard_contribution.body_moment + ballast_moment +
		buoyancy_moment + buoyancy_moment_ballast +
		buoyancy_moment_rudder + buoyancy_moment_canard +
		buoyancy_moment_daggerboard;

	const control_response<T> cresp = compute_control_response(state,
		hull_water_state, rudder_water_state, daggerboard_water_state,
		daggerboard_contribution, rudder_contribution, craft_moments,
		daggerboard_contribution.body_moment,
		rudder_contribution.body_moment, s_daggerboard_cof_craft,
		s_rudder_cof_craft, s_sail_cof_craft, debug);

	aan(inertial_forces);
	aan(craft_moments);

	const Eigen::Vector3<T> accel = inertial_forces / mp.mass;

	const Eigen::Vector3<T> ang_accel = mp.moi.inverse() *
		(-(state.angular_velocity.cross(
			 mp.moi * state.angular_velocity)) +
			craft_moments); // (10.10)

	debug.rudder_aoa = rudder_contribution.aoa;
	debug.sail_aoa = sail_contribution.aoa;
	debug.sail_re = sail_contribution.re;
	debug.daggerboard_aoa = daggerboard_contribution.aoa;
	debug.daggerboard_re = daggerboard_contribution.re;
	debug.canard_aoa = canard_contribution.aoa;
	debug.canard_re = canard_contribution.re;

	sim_deriv<T> ret;
	ret.velocity = state.velocity;
	ret.acceleration = accel;
	ret.angular_velocity = state.angular_velocity;
	ret.angular_acceleration = ang_accel,
	ret.rudder_angular_velocity = cresp.rudder_velocity;
	ret.daggerboard_angular_velocity = cresp.daggerboard_velocity;
	ret.sail_angular_velocity = cresp.sail_velocity;
	ret.roll_error = cresp.roll_error;
	ret.yaw_error = cresp.yaw_error;

	return ret;
}

#endif