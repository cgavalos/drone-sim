#include <iostream>
#include <fstream>
#include <optional>

#include "sim.hpp"
#include "rk4.hpp"
#include "constants.hpp"
#include "sim_setup.hpp"

void output_header(std::ostream &o)
{
	o << "t,x,y,z,vx,vy,vz,p,y,r,ss,cy,yei,ra\n";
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
		state.velocity.z(), pitch, yaw, roll, sideslip,
		state.command_yaw, state.yaw_error_integrated,
		state.rudder_angle };

	o << output[0];

	for (size_t i = 1; i < output.size(); i++) {
		assert(!std::isnan(output[i]));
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

int main()
{
	//int argc, char *argv[]
	using T = float;
	// using v3 = Eigen::Vector3f;

	// if (argc != 9) {
	// 	std::cerr << "Usage: " << argv[0]
	// 		  << " rotating v p i d yp yi yd\n";
	// 	exit(EXIT_FAILURE);
	// }

	// std::string rotating = argv[1];

	// bool is_rotating = rotating == "y";

	naca0012<T> foil;

	T t = 0;
	sim_state<T> state = default_sim_state(t, foil);
	state.wind_direction = M_PI / 4;
	state.wind_speed = 1.0f;

	state.sail_angle = 15 * deg - M_PI / 4;
	state.rudder_angle = 0;
	// state.velocity = v3::UnitY() * std::stof(argv[2]);
	state.command_yaw = 0;
	state.command_roll = 0;
	// 8 0.5 4 ok I guess
	// state.roll_pid = PID<float>{ std::stof(argv[3]), std::stof(argv[4]),
	// 	std::stof(argv[5]) };
	// state.yaw_pid = PID<float>{ std::stof(argv[6]), std::stof(argv[7]),
	// 	std::stof(argv[8]) };

	const T h = 1e-3f;
	const T t_end = 40.0f;

	// std::ofstream fo("checkup.csv");
	std::ostream &fo = std::cout;

	output_header(fo);
	output_state(fo, t, state);

	// float omega = 0.5f;
	// // float max_yaw = 10.0f * M_PI / 180;
	// float max_rudder_angle = 4.0f * M_PI / 180;

	while (t < t_end) {
		assert(std::abs(state.attitude.norm() - 1) < 1e-6f);

		// float& quant = state.rudder_angle;
		// float &quant = state.command_yaw;

		// if (is_rotating) {
		// 	quant = std::sin(t * omega) * max_rudder_angle;
		// } else {
		// 	quant = (1 - std::exp(-omega * t)) * max_rudder_angle;
		// }

		const rk4_result<T, sim_state<T> > res =
			rk4_step(compute_sim_deriv<T>, t, state, h);
		t = res.t;
		state = res.y;
		output_state(fo, t, state);
	}
}