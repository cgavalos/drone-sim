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
	// using v3 = Eigen::Vector3f;

	// if (argc != 9) {
	// 	std::cerr << "Usage: " << argv[0]
	// 		  << " rotating v p i d yp yi yd\n";
	// 	exit(EXIT_FAILURE);
	// }

	// std::string rotating = argv[1];

	// bool is_rotating = rotating == "y";

	naca0012<float> foil;

	const auto prospective_layout =
		standard_layout<float>(0.25f, 0.55f, 0.5f);

	const auto other_layout = smart_layout<float>(0.25f, 0.55f, 0.5f,
		3 * foot, 2 * foot, 3 * inch, 1.5 * foot, 1 * foot,
		0.75 * foot);

	if (!prospective_layout.has_value()) {
		std::cerr << "Failed to generate standard layout!\n";
		exit(EXIT_FAILURE);
	}

	if (!other_layout.has_value()) {
		std::cerr << "Failed to generate \"smart\" layout!\n";
		exit(EXIT_FAILURE);
	}

	const craft_mass_properties<float> cmp =
		mass_properties(other_layout.value(), 0.0f, 0.0f, 0.0f);
	(void)cmp;

	sim_state<float> state =
		default_sim_state(0.0f, prospective_layout.value(), foil);
	// state.wind_direction = M_PI / 2;
	// state.wind_speed = 5.0f;

	// state.sail_angle = -state.wind_direction;
	// state.command_yaw = 0;

	// auto &L = state.layout;
	// const float aspect_ratio = 5;
	// L.span_sail = 2.5 * foot;
	// L.chord_sail = L.span_sail / aspect_ratio;

	// L.length_hull = 4 * foot;
	// L.rear_hull_distance_root_canard = 3.5 * foot;

	// L.span_canard = 1.5 * foot;
	// L.chord_canard = L.span_canard / aspect_ratio;

	// L.span_rudder = 2 * foot;
	// L.chord_rudder = L.span_rudder / aspect_ratio;

	// L.radial_distance_daggerboard = 1 * foot;
	// L.span_daggerboard = 3 * foot;
	// L.chord_daggerboard = L.span_daggerboard / aspect_ratio;
	// state.layout.span_sail / aspect_ratio;

	// 8 0.5 4 ok I guess
	// state.roll_pid = PID<float>{ std::stof(argv[3]), std::stof(argv[4]),
	// 	std::stof(argv[5]) };
	// state.yaw_pid = PID<float>{ std::stof(argv[6]), std::stof(argv[7]),
	// 	std::stof(argv[8]) };

	uint64_t step = 0;
	const float h = 1e-3f;
	const float t_end = 40.0f;

	// std::ofstream fo("checkup.csv");
	std::ostream &fo = std::cout;

	output_header(fo);
	output_state(fo, 0.0f, state);

	// float omega = 0.5f;
	// // float max_yaw = 10.0f * M_PI / 180;
	// float max_rudder_angle = 4.0f * M_PI / 180;

	while (step * h < t_end) {
		const float t = step * h;
		assert(std::abs(state.attitude.norm() - 1) < 1e-6f);

		// float& quant = state.rudder_angle;
		// float &quant = state.command_yaw;

		// if (is_rotating) {
		// 	quant = std::sin(t * omega) * max_rudder_angle;
		// } else {
		// 	quant = (1 - std::exp(-omega * t)) * max_rudder_angle;
		// }

		const rk4_result<float, sim_state<float> > res =
			rk4_step(compute_sim_deriv<float>, t, state, h);
		step++;
		state = res.y;
		output_state(fo, t, state);
	}
}