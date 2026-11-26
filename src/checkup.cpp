#include <iostream>
#include <fstream>
#include <optional>

#include "main.hpp"
#include "rk4.hpp"
#include "constants.hpp"

void output_header(std::ostream &o)
{
	o << "t,x,y,z,vx,vy,vz,p,y,r,ss\n";
}

template <class T>
void output_state(std::ostream &o, T time, sim_state<T> const &state)
{
	using v3 = Eigen::Vector3<T>;
	const v3 forward = (state.attitude * v3::UnitY()).normalized();
	const T pitch = M_PI_2 - std::acos(forward.z());
	const v3 world_up_in_craft =
		(state.attitude.inverse() * v3::UnitZ()).normalized();
	const T roll =
		std::atan2(-world_up_in_craft.x(), world_up_in_craft.z());
	const T yaw = std::atan2(forward.x(), forward.y());
	const v3 v_in_craft = state.attitude.inverse() * state.velocity;
	const T sideslip = std::atan2(-v_in_craft.x(), v_in_craft.y());
	std::vector<T> output{ time, state.position.x(), state.position.y(),
		state.position.z(), state.velocity.x(), state.velocity.y(),
		state.velocity.z(), pitch, yaw, roll, sideslip };

	o << output[0];

	for (size_t i = 1; i < output.size(); i++) {
		assert(!std::isnan(output[i]));
		o << "," << output[i];
	}

	o << "\n";
}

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
	layout.span_sail = 3 * foot;
	layout.chord_sail = layout.span_sail / aspect_ratio;
	layout.radial_distance_sail = 3 * inch;

	layout.span_rudder = 1.5 * foot;
	layout.chord_rudder = layout.span_rudder / aspect_ratio;
	layout.radial_distance_rudder = 3 * inch;

	layout.span_daggerboard = 2 * foot;
	layout.chord_daggerboard = layout.span_daggerboard / aspect_ratio;
	layout.radial_distance_daggerboard = 3 * inch;

	layout.rear_hull_distance_root_rudder = 3 * inch;
	layout.rear_hull_distance_root_sail = 1.5 * foot;
	layout.rear_hull_distance_root_daggerboard = 1.5 * foot;

	layout.density_sail = pla_density_average * sail_infill_fraction;
	layout.density_daggerboard = layout.density_rudder =
		pla_density_average * rudder_daggerboard_infill_fraction;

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

	// calculate buoyant force
	const T draft_height = approximate_draft_to_diameter_ratio *
		layout.outer_diameter_hull;
	// 0 depth = D/2 draft
	// pos depth = more draft
	// neg depth = less draft
	const T depth = draft_height - layout.outer_diameter_hull / 2;
	const T volume_draft = non_unit_cylinder_plane_clip(depth,
		layout.outer_diameter_hull, layout.length_hull, T(M_PI_2),
		cylinder_plane_clip_eps<T>())
				       .volume;
	const T buoyant_force = density_seawater_18c *
		gravitational_acceleration *
		(volume_draft + rudder_props.mass / layout.density_rudder +
			daggerboard_props.mass / layout.density_daggerboard);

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
		rudder_props.mass + daggerboard_props.mass;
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
	const T ballast_radius = std::cbrt(ballast_volume / (4.0 / 3.0) / pi);

	layout.diameter_ballast = ballast_radius * 2;

	return layout;
}

template <class T>
std::ostream &operator<<(std::ostream &o, Eigen::Vector3<T> v)
{
	o << v.x() << "," << v.y() << "," << v.z();
	return o;
}

int main()
{
	using T = float;
	using v3 = Eigen::Vector3<T>;

	naca0012<T> foil;

	sim_state<T> state;

	T t = 0;

	const auto prospective_layout = standard_layout<T>(0.25f, 0.55f, 0.5f);

	if (!prospective_layout.has_value()) {
		std::cerr
			<< "Craft weighs too much! Adjust layout to allow for requested draft!\n";
		exit(EXIT_FAILURE);
	}

	state.layout = prospective_layout.value();

	state.wave_period = high_sea_period;
	state.wavelength = average_sea_wavelength;
	// TODO: At 18m this thing catches about three seconds of air!
	// The pitch bobbing is far too bouncy. It needs dampening!
	state.wave_height = 15; // Max 18m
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

	state.rudder_angle = 0;
	state.daggerboard_angle = 0;
	state.sail_angle = 0;

	const water_state<T> wstate = compute_water_state(t, state.position,
		0.0f, 0.0f, state.wave_direction, state.wave_height,
		state.wavelength, state.wave_period, state.g);

	state.position = Eigen::Vector3f{ state.position.x(),
		state.position.y(), wstate.height + state.s_COM_R_C().z() };

	const T ballast_weight = 4.0 / 3.0 * pi *
		std::pow(state.layout.diameter_ballast, 3) / 8 *
		state.layout.density_ballast;
	std::cerr
		<< "Ballast diameter: " << state.layout.diameter_ballast / inch
		<< "in\n";
	std::cerr << "Ballast weight: " << ballast_weight / lb << "lb\n";

	state.hull_body_points = nullptr;

	state.foil = &foil;

	// Start dunked:
	// state.position = v3::UnitZ() * -state.layout.outer_diameter_hull/2;
	state.velocity = v3::Zero();
	// state.velocity = v3::UnitY() * 0.5f + v3::UnitX() * 0.05f;
	// state.velocity = wstate.velocity;

	const T h = 1e-3f;
	const T t_end = 120.0f;

	// std::ofstream fo("checkup.csv");
	std::ostream &fo = std::cout;

	output_header(fo);
	output_state(fo, t, state);

	while (t < t_end) {
		// if (t >= 2.0f) {
		// 	std::cout << "Large normal?\n";
		// }
		assert(std::abs(state.attitude.norm() - 1) < 1e-6f);
		const rk4_result<T, sim_state<T> > res =
			rk4_step(compute_sim_deriv<T>, t, state, h);
		t = res.t;
		state = res.y;
		output_state(fo, t, state);
	}
}