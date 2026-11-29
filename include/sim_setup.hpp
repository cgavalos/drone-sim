#ifndef SIM_SETUP_HPP_
#define SIM_SETUP_HPP_

#include <optional>

#include "sim.hpp"
#include "constants.hpp"

template <class T>
std::optional<craft_layout<T> > standard_layout(T sail_infill_fraction,
	T rudder_daggerboard_infill_fraction,
	T approximate_draft_to_diameter_ratio)
{
	craft_layout<T> layout;
	layout.length_hull = 3 * foot;
	layout.inner_diameter_hull = pvc_4in_schedule_40_inner_diameter;
	layout.outer_diameter_hull = pvc_4in_schedule_40_outer_diameter;
	layout.density_hull_wall = pvc_density;

	layout.density_hull_innards = 0;

	const T aspect_ratio = 5;
	layout.span_sail = 2 * foot;
	layout.chord_sail = layout.span_sail / aspect_ratio;
	layout.radial_distance_sail = 3 * inch;

	layout.span_rudder = 1 * foot;
	layout.chord_rudder = layout.span_rudder / aspect_ratio;
	layout.radial_distance_rudder = 3 * inch;

	layout.span_daggerboard = 1.5 * foot;
	layout.chord_daggerboard = layout.span_daggerboard / aspect_ratio;
	layout.radial_distance_daggerboard = 3 * inch;

	layout.span_canard = 0.75 * foot;
	layout.chord_canard = layout.span_rudder / aspect_ratio;
	layout.radial_distance_canard = 3 * inch;

	layout.rear_hull_distance_root_rudder = 3 * inch;
	layout.rear_hull_distance_root_sail = 1.5 * foot;
	layout.rear_hull_distance_root_daggerboard = 1.5 * foot;
	layout.rear_hull_distance_root_canard = layout.length_hull - 3 * inch;

	layout.density_sail = pla_density_average * sail_infill_fraction;
	layout.density_daggerboard = layout.density_rudder =
		layout.density_canard = pla_density_average *
		rudder_daggerboard_infill_fraction;

	const std::vector<Eigen::Vector2d> foil_profile = foil_section();
	const symmetric_foil_mat_props<T> sail_props =
		compute_foil_mat_props(foil_profile, layout.chord_sail,
			layout.span_sail, layout.density_sail);
	const symmetric_foil_mat_props<T> rudder_props =
		compute_foil_mat_props(foil_profile, layout.chord_rudder,
			layout.span_rudder, layout.density_rudder);
	const symmetric_foil_mat_props<T> daggerboard_props =
		compute_foil_mat_props(foil_profile, layout.chord_daggerboard,
			layout.span_daggerboard, layout.density_daggerboard);
	const symmetric_foil_mat_props<T> canard_props =
		compute_foil_mat_props(foil_profile, layout.chord_canard,
			layout.span_canard, layout.density_canard);

	// calculate buoyant force
	const T draft_height = approximate_draft_to_diameter_ratio *
		layout.outer_diameter_hull;
	// 0 depth = D/2 draft
	// pos depth = more draft
	// neg depth = less draft
	const T depth = draft_height - layout.outer_diameter_hull / 2;
	const T volume_draft = non_unit_cylinder_plane_clip(depth,
		layout.outer_diameter_hull, layout.length_hull,
		T(std::numbers::pi / 2), cylinder_plane_clip_eps<T>())
				       .volume;
	const T buoyant_force = density_seawater_18c *
		gravitational_acceleration *
		(volume_draft + rudder_props.mass / layout.density_rudder +
			daggerboard_props.mass / layout.density_daggerboard +
			canard_props.mass / layout.density_canard);

	// calculate weight
	const T hull_mass =
		volume_hollow_cylinder(layout.inner_diameter_hull / 2,
			layout.outer_diameter_hull / 2, layout.length_hull) *
		layout.density_hull_wall;
	const T innard_mass = volume_hollow_cylinder(T(0),
				      layout.inner_diameter_hull / 2,
				      layout.length_hull) *
		layout.density_hull_innards;
	const T total_mass = hull_mass + innard_mass + sail_props.mass +
		rudder_props.mass + daggerboard_props.mass + canard_props.mass;
	const T weight = gravitational_acceleration * total_mass;

	// weight should be less than buoyant force
	if (weight >= buoyant_force) {
		std::cerr << "Weighs " << weight << "N but only has "
			  << buoyant_force << "N buoyancy to work with!\n";
		return std::nullopt;
	}

	// add remaining weight with ballast
	layout.density_ballast = lead_density;

	const T ballast_weight = buoyant_force - weight;
	// W = rho g V
	// V = W / rho / g
	const T ballast_volume = ballast_weight /
		(layout.density_ballast - density_seawater_18c) /
		gravitational_acceleration;
	// V = 4/3 pi r^3
	// r = cbrt(V/(4/3 pi))
	const T ballast_radius =
		std::cbrt(ballast_volume / (4.0 / 3.0) / std::numbers::pi);

	layout.diameter_ballast = ballast_radius * 2;

	return layout;
}

template <class T>
std::optional<craft_layout<T> > smart_layout(T sail_infill_fraction,
	T rudder_daggerboard_infill_fraction,
	T approximate_draft_to_diameter_ratio, T hull_length, T sail_span,
	T daggerboard_radial_distance, T daggerboard_span, T rudder_span,
	T canard_span)
{
	// Goals:
	// Majority of drag comes from canard and daggerboard.
	// Therefore: Minimize deflections of canard and daggerboard.
	//
	// Minimize drag from canard:
	// Therefore: Minimize right force, keep craft facing forward
	//
	// Minimize drag from daggerboard.
	// Therefore: minimize roll moment, maximize daggerboard L/D
	//
	// Sail and daggerboard should generate minimal yawing moment.
	// Pitch and roll moment are unavoidable.
	// Therefore: Sail and daggerboard are placed "coincident" with COM.
	// Rear hull distance of sail and daggerboard is equal.

	// Procedure: Find rear hull distance at which daggerboard and sail are
	// "coincident" with com.

	auto gen_layout = [=](T rear_distance, T diameter_ballast) {
		craft_layout<T> layout;
		layout.length_hull = hull_length;
		layout.inner_diameter_hull = pvc_4in_schedule_40_inner_diameter;
		layout.outer_diameter_hull = pvc_4in_schedule_40_outer_diameter;
		layout.density_hull_wall = pvc_density;

		layout.density_hull_innards = 0;

		const T aspect_ratio = 5;
		layout.span_sail = sail_span;
		layout.chord_sail = layout.span_sail / aspect_ratio;
		layout.radial_distance_sail = 3 * inch;

		layout.span_rudder = rudder_span;
		layout.chord_rudder = layout.span_rudder / aspect_ratio;
		layout.radial_distance_rudder = 3 * inch;

		layout.span_daggerboard = daggerboard_span;
		layout.chord_daggerboard =
			layout.span_daggerboard / aspect_ratio;
		layout.radial_distance_daggerboard =
			daggerboard_radial_distance;

		layout.span_canard = canard_span;
		layout.chord_canard = layout.span_canard / aspect_ratio;
		layout.radial_distance_canard = 3 * inch;

		layout.rear_hull_distance_root_rudder = 3 * inch;
		layout.rear_hull_distance_root_sail = rear_distance;
		layout.rear_hull_distance_root_daggerboard = rear_distance;
		layout.rear_hull_distance_root_canard =
			layout.length_hull - 3 * inch;

		layout.density_sail =
			pla_density_average * sail_infill_fraction;
		layout.density_daggerboard = layout.density_rudder =
			layout.density_canard = pla_density_average *
			rudder_daggerboard_infill_fraction;

		layout.density_ballast = lead_density;
		layout.diameter_ballast = diameter_ballast;

		return layout;
	};

	const craft_layout<T> buoyancy_layout = gen_layout(hull_length / 2, 0);
	const craft_mass_properties<T> imp =
		mass_properties<T>(buoyancy_layout, 0, 0, 0);

	// calculate buoyant force
	const T draft_height = approximate_draft_to_diameter_ratio *
		buoyancy_layout.outer_diameter_hull;
	// 0 depth = D/2 draft
	// pos depth = more draft
	// neg depth = less draft
	const T depth = draft_height - buoyancy_layout.outer_diameter_hull / 2;
	const T volume_draft = non_unit_cylinder_plane_clip(depth,
		buoyancy_layout.outer_diameter_hull,
		buoyancy_layout.length_hull, T(std::numbers::pi / 2),
		cylinder_plane_clip_eps<T>())
				       .volume;
	const T buoyant_force = density_seawater_18c *
		gravitational_acceleration *
		(volume_draft + imp.rudder_volume + imp.daggerboard_volume +
			imp.canard_volume);

	const T weight = gravitational_acceleration * imp.mass;

	// weight should be less than buoyant force
	if (weight >= buoyant_force) {
		std::cerr << "Weighs " << weight << "N but only has "
			  << buoyant_force << "N buoyancy to work with!\n";
		return std::nullopt;
	}

	// add remaining weight with ballast

	const T ballast_weight = buoyant_force - weight;
	// W = rho g V
	// V = W / rho / g
	const T ballast_volume = ballast_weight /
		(buoyancy_layout.density_ballast - density_seawater_18c) /
		gravitational_acceleration;
	// V = 4/3 pi r^3
	// r = cbrt(V/(4/3 pi))
	const T ballast_radius =
		std::cbrt(ballast_volume / (4.0 / 3.0) / std::numbers::pi);
	const T computed_ballast_diameter = ballast_radius * 2;

	// Place daggerboard and sail.

	auto disp_from_com = [=](T rear_distance) {
		const craft_layout<T> test_layout =
			gen_layout(rear_distance, computed_ballast_diameter);
		const craft_mass_properties<T> mp =
			mass_properties<T>(test_layout, 0, 0, 0);
		return mp.s_C_R_C.y() - rear_distance;
	};

	std::optional<T> centered_rear_dist =
		bisection<T>(disp_from_com, 0, hull_length, 1 * mm);

	if (!centered_rear_dist.has_value()) {
		std::cerr
			<< "Cannot place daggerboard and sail to match COM!\n";
		return std::nullopt;
	}

	return gen_layout(
		centered_rear_dist.value(), computed_ballast_diameter);
}

template <class T>
sim_state<T> default_sim_state(
	T start_time, craft_layout<T> layout, naca0012<T> &foil)
{
	using v3 = Eigen::Vector3<T>;
	sim_state<T> state;

	state.layout = layout;

	state.wave_period = 4.5f;
	state.wavelength = average_sea_wavelength;
	// TODO: At 18m this thing catches about three seconds of air!
	// The pitch bobbing is far too bouncy. It needs dampening!
	state.wave_height = 0; // Max 18m
	state.wave_direction = 0;

	state.g = gravitational_acceleration;

	state.dynamic_viscosity_air = dynamic_viscosity_air_18c;
	state.density_air = density_air_18c;

	state.dynamic_viscosity_seawater = dynamic_viscosity_seawater_18c;
	state.density_seawater = density_seawater_18c;

	state.wind_direction = 0;
	state.wind_speed = 0;

	state.water_current_direction = 0; // state.wave_direction;
	state.water_current_speed = 0; // wstate.mean_fluid_speed;

	state.attitude = Eigen::Quaternion<T>::Identity();
	state.angular_velocity = v3::Zero();

	// Positive rudder deflection should turn the craft right
	state.rudder_angle = 0;
	state.daggerboard_angle = 0;
	state.sail_angle = 0;

	state.roll_pid = { 10, 0.5, 12 };
	state.yaw_pid = { 8, 0.1, 12 };

	const water_state<T> wstate = compute_water_state(start_time,
		state.position, 0.0f, 0.0f, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);

	const craft_mass_properties<T> mp = mass_properties(state.layout,
		state.sail_angle, state.daggerboard_angle, state.rudder_angle);
	state.position = Eigen::Vector3f{ state.position.x(),
		state.position.y(), wstate.height + mp.s_C_R_C.z() };

	// const T ballast_weight = 4.0 / 3.0 * pi *
	// 	std::pow(state.layout.diameter_ballast, 3) / 8 *
	// 	state.layout.density_ballast;
	// std::cerr
	// 	<< "Ballast diameter: " << state.layout.diameter_ballast / inch
	// 	<< "in\n";
	// std::cerr << "Ballast weight: " << ballast_weight / lb << "lb\n";

	state.hull_body_points = nullptr;

	state.foil = &foil;

	// Start dunked:
	// state.position = v3::UnitZ() * -state.layout.outer_diameter_hull/2;
	state.velocity = v3::UnitY() * 0.0f;

	return state;
}

#endif