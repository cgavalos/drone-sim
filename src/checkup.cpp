#include <iostream>
#include <fstream>
#include <optional>

#include "sim.hpp"
#include "rk4.hpp"
#include "constants.hpp"
#include "sim_setup.hpp"

void output_header(std::ostream &o)
{
	o << "t,x,y,z,vx,vy,vz,p,y,r,ss,cy,yei,ra,rei,da,ruddder_re,"
	     "rudder_force_x,rudder_force_y,rudder_force_z,sail_aoa,sail_re,"
	     "daggerboard_aoa,daggerboard_re,rudder_aoa,canard_aoa,canard_re,"
	     "effective_command_yaw\n";
}

template <class T>
void output_state(std::ostream &o, T time, sim_state<T> const &state,
	debug_quantities<T> const &debug)
{
	using v3 = Eigen::Vector3<T>;
	const v3 forward = (state.attitude * v3::UnitY()).normalized();
	const T pitch = std::numbers::pi / 2 - std::acos(forward.z());
	const v3 world_up_in_craft =
		(state.attitude.inverse() * v3::UnitZ()).normalized();
	const T roll =
		std::atan2(-world_up_in_craft.x(), world_up_in_craft.z());
	const T yaw = std::atan2(forward.x(), forward.y());
	const v3 v_in_craft = state.attitude.inverse() * state.velocity;
	const T sideslip = std::atan2(-v_in_craft.x(), v_in_craft.y());
	std::vector<T> output{ time, state.position.x(), state.position.y(),
		state.position.z(), state.velocity.x(), state.velocity.y(),
		state.velocity.z(), pitch, yaw, roll, sideslip,
		state.command_yaw, state.yaw_error_integrated,
		state.rudder_angle, state.roll_error_integrated,
		state.daggerboard_angle, debug.rudder_re,
		debug.rudder_force.x(), debug.rudder_force.y(),
		debug.rudder_force.z(), debug.sail_aoa, debug.sail_re,
		debug.daggerboard_aoa, debug.daggerboard_re, debug.rudder_aoa,
		debug.canard_aoa, debug.canard_re,
		debug.effective_command_yaw };

	o << output[0];

	for (size_t i = 1; i < output.size(); i++) {
		if (std::isnan(output[i])) {
			std::cerr << "Output " << i << "is nan?\n";
			exit(EXIT_FAILURE);
		}

		o << "," << output[i];
	}

	o << "\n";
}

template <class T>
std::ostream &operator<<(std::ostream &o, Eigen::Vector3<T> v)
{
	o << v.x() << "," << v.y() << "," << v.z();
	return o;
}

int main(int argc, char *argv[])
{
	//
	// using v3 = Eigen::Vector3f;

	PID<float> yaw_pid;
	PID<float> roll_pid;
	float wind_speed = 0;

	if (argc == 1) {
		wind_speed = 7.5;
		yaw_pid = PID<float>{ 16, 0, 0 };
		roll_pid = PID<float>{ 16, 0.01, 16 };
	} else if (argc == 8) {
		wind_speed = std::stof(argv[1]);
		yaw_pid = PID<float>{ std::stof(argv[2]), std::stof(argv[3]),
			std::stof(argv[4]) };
		roll_pid = PID<float>{ std::stof(argv[5]), std::stof(argv[6]),
			std::stof(argv[7]) };
	} else {
		std::cerr
			<< "Usage: " << argv[0]
			<< " WIND_SPEED P_RUDDER I_RUDDER D_RUDDER P_DAGGERBOARD I_DAGGERBOARD D_DAGGERBOARD\n";
		exit(EXIT_FAILURE);
	}

	// std::string rotating = argv[1];

	// bool is_rotating = rotating == "y";

	naca0012<float> foil;

	const float daggerboard_to_sail_ratio = 1.0f;
	const float sail_span = 3 * foot;
	const float daggerboard_radial = 3 * foot;
	const float daggerboard_span = sail_span * daggerboard_to_sail_ratio;
	const float rudder_span = 4 * foot;
	const float canard_span = 1.5 * foot;
	const float hull_length = 5 * foot;
	const std::optional<craft_layout<float> > other_layout =
		smart_layout<float>(0.25f, 0.55f, 0.5f, hull_length, sail_span,
			daggerboard_radial, daggerboard_span, rudder_span,
			canard_span);

	if (!other_layout.has_value()) {
		std::cerr << "Failed to generate \"smart\" layout!\n";
		exit(EXIT_FAILURE);
	}

	const craft_mass_properties<float> cmp =
		mass_properties(other_layout.value(), 0.0f, 0.0f, 0.0f);
	(void)cmp;

	sim_state<float> state =
		default_sim_state(0.0f, other_layout.value(), foil);
	state.attitude = Eigen::AngleAxisf(
		std::numbers::pi / 2, Eigen::Vector3f::UnitZ());
	state.wind_direction = 0;
	state.wind_speed = wind_speed;

	// const float command_yaw_amplitude = 55 * deg;
	state.command_yaw = -90 * deg;

	state.sail_angle = -90 * deg;

	// Rudder 1 0 10 Daggerboard 8 0.01 8 work for 5 m/s wind.
	// Rudder 2 0 20 Daggerboard 16 0.01 16 work for 7.5 m/s wind.
	// Rudder 2 0 12 Daggerboard 16 0.01 16 work for 7.5 m/s wind after induced
	// drag.
	// Is is any coincidence that 1.5^2 == 2.25? Roughly 2?
	state.yaw_pid = yaw_pid;
	state.roll_pid = roll_pid;

	uint64_t step = 0;
	const float h = 1e-3f;
	const float t_end = 20.0f;

	// std::ofstream fo("checkup.csv");
	std::ostream &fo = std::cout;

	debug_quantities<float> debug;

	output_header(fo);
	compute_sim_deriv(0.0f, state, debug);
	output_state(fo, 0.0f, state, debug);

	// float omega = 0.5f;
	// // float max_yaw = 10.0f * std::numbers::pi / 180;
	// float max_rudder_angle = 4.0f * std::numbers::pi / 180;
	// const float command_yaw_oscillation_period = 20;

	while (step * h < t_end) {
		const float t = step * h;
		assert(std::abs(state.attitude.norm() - 1) < 1e-6f);

		// const int t_div = t / command_yaw_oscillation_period;

		// if (t_div % 2 == 0) {
		// 	state.command_yaw = -command_yaw_amplitude;
		// } else {
		// 	state.command_yaw = command_yaw_amplitude;
		// }

		// float& quant = state.rudder_angle;
		// float &quant = state.command_yaw;

		// if (is_rotating) {
		// 	quant = std::sin(t * omega) * max_rudder_angle;
		// } else {
		// 	quant = (1 - std::exp(-omega * t)) * max_rudder_angle;
		// }

		auto deriv = [&debug](float t, sim_state<float> const &state) {
			return compute_sim_deriv(t, state, debug);
		};

		const rk4_result<float, sim_state<float> > res =
			rk4_step(deriv, t, state, h);
		step++;
		state = res.y;
		output_state(fo, t, state, debug);
	}
}