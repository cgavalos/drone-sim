#ifndef SIM_HPP__
#define SIM_HPP__

#include <Eigen/Core>

constexpr double pi = M_PI;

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

	T span_rudder;
	T span_daggerboard;
	T span_sail;

	T rear_hull_distance_root_rudder;
	T rear_hull_distance_root_daggerboard;
	T rear_hull_distance_root_sail;

	T radial_distance_rudder;
	T radial_distance_daggerboard;
	T radial_distance_sail;

	T diameter_ballast;
	T density_ballast;

	T foil_section_area;
};

template <class T> struct diff_area {
	Eigen::Vector3<T> body_position;
	Eigen::Vector3<T> body_normal;
	T area;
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

	craft_layout<T> layout;

	// Hull points for numerical buoyancy calculation
	std::vector<diff_area<T> > *hull_body_points;

	// "Stokes wavelength": 2 * pi / wavelength
	T k;
	// "Stokes wave height": k * wave height / 2
	T eps;
	// Gravitational acceleration
	T g;

	T seawater_density;

	Eigen::Vector3<T> rear_of_craft() const;

	sim_state<T> operator+(sim_deriv<T> deriv) const;
};

template <class T> Eigen::Vector3<T> sim_state<T>::rear_of_craft() const
{
	return position +
		attitude * Eigen::Vector3<T>{ 0, -layout.length_hull / 2, 0 };
}

template <class T>
sim_state<T> sim_state<T>::operator+(sim_deriv<T> deriv) const
{
	return { position + deriv.velocity, velocity + deriv.acceleration,
		quat_add(attitude,
			quaternion_derivative(attitude, deriv.angular_velocity))
			.normalized(),
		angular_velocity + deriv.angular_acceleration,
		rudder_angle + deriv.rudder_angular_velocity,
		daggerboard_angle + deriv.daggerboard_angular_velocity,
		sail_angle + deriv.sail_angular_velocity, layout,
		hull_body_points, k, eps, g };
}

template <class T> sim_deriv<T> sim_deriv<T>::operator+(sim_deriv<T> o)
{
	return { velocity + o.velocity, acceleration + o.acceleration,
		angular_velocity + o.angular_velocity,
		angular_acceleration + o.angular_acceleration,
		rudder_angular_velocity + o.rudder_angular_velocity,
		daggerboard_angular_velocity + o.daggerboard_angular_velocity,
		sail_angular_velocity + o.sail_angular_velocity };
}

template <class T> sim_deriv<T> sim_deriv<T>::operator*(T f)
{
	return { velocity * f, acceleration * f, angular_velocity * f,
		angular_acceleration * f, rudder_angular_velocity * f,
		daggerboard_angular_velocity * f, sail_angular_velocity * f };
}

template <class T> struct step_minus_one {
	Eigen::Vector3<T> inertial_forces;
	Eigen::Vector3<T> craft_moments;

	T rudder_angular_velocity;
	T daggerboard_angular_velocity;
	T sail_angular_velocity;

	T mass;
	Eigen::Matrix3<T> inertia;
};

template <class T>
Eigen::Vector3<T> compute_numerical_buoyancy(sim_state<T> state)
{
	Eigen::Vector3<T> total_force = Eigen::Vector3<T>::Zero();
	auto s_rear_com =
		Eigen::Vector3<T>{ 0, -state.layout.length_hull / 2, 0 };
	auto rho = state.seawater_density;

	for (auto diff_area : *state.hull_body_points) {
		auto s_p_com = diff_area.body_position + s_rear_com;
		auto world_position = state.position + state.attitude * s_p_com;

		Eigen::Vector2f wave_position{ world_position.x(), 0 };
		auto wave_res = fifth_order_stokes_deep_water(
			wave_position, state.k, state.eps, state.g);

		auto depth = wave_res.height - world_position.z();

		if (depth < 0) {
			depth = 0;
		}

		auto pressure = rho * state.g * depth;

		auto world_normal = state.attitude * diff_area.body_normal;

		total_force -= world_normal * (pressure * diff_area.area);

		// std::cout << total_force << std::endl;
	}

	return total_force;
}

template <class T> Eigen::Vector3<T> compute_hull_drag(sim_state<T> state)
{
	Eigen::Vector3<T> total_force = Eigen::Vector3<T>::Zero();
	auto rho = state.seawater_density;
	auto v = state.velocity.norm();
	auto q = rho * v * v / 2;
	auto Cd = 1.2f;
	auto S = state.layout.length_hull * state.layout.diameter_hull;
	auto drag = -state.velocity.normalized() * Cd * q * S;

	total_force += drag;

	auto m = 5; // kg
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
	return pi *
		(outer_radius * outer_radius - inner_radius * inner_radius) *
		length;
}

template <class T>
hollow_cylinder_moi<T> moi_hollow_cylinder(
	T mass, T inner_radius, T outer_radius, T length)
{
	const auto q2 =
		outer_radius * outer_radius + inner_radius * inner_radius;
	return { mass * (q2) / 2, mass * (3 * q2 + length * length) / 12 };
}

template <class T> T moi_spehere(T mass, T radius)
{
	return 2 * mass * radius * radius / 5;
}

template <class T> step_minus_one<T> compute_rhs(T time, sim_state<T> state)
{
	(void)time;
	(void)state;

	// Sources of forces:
	// Sail
	// Rudder
	// Daggerboard
	// Hull
	// Craft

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

	const auto &L = state.layout;

	// Compute mass and com in body coordinates

	// Hull components (innards and wall)
	const auto mass_hull_outer =
		volume_hollow_cylinder(L.inner_diameter_hull / 2,
			L.outer_diameter_hull / 2, L.length_hull) *
		L.density_hull_wall;
	const auto mass_hull_inner = volume_hollow_cylinder(0,
					     L.inner_diameter_hull / 2,
					     L.length_hull) *
		L.density_hull_innards;
	const auto com_hull_inner_outer_rear_coords =
		Eigen::Vector3<T>{ 0, L.length_hull / 2, 0 };

	// Sail
	// Need to convert area moment of inertia and area into 3d quantities

	// Compute MOI

	// Compute command velocities:

	// Ultimate goal: Maintain stability, achieve goals
	// TODO: Goal prioritization?
	// What happens when we can achieve lift goal but not roll stability goal?
	// E.g. Low speed, high wind. Sail can produce a bunch of lift (and thus
	// moment) but the daggerboard and rudder cannot compensate.
	// Deal with this later

	// TODO: These are all zero, fill them!
	step_minus_one<T> ret;
	ret.inertial_forces = Eigen::Vector3<T>::Zero();
	ret.craft_moments = Eigen::Vector3<T>::Zero();
	ret.rudder_angular_velocity = 0;
	ret.sail_angular_velocity = 0;
	ret.daggerboard_angular_velocity = 0;

	ret.mass = 1;
	ret.inertia = Eigen::Matrix3<T>::Identity();
	return ret;
}

template <class T> sim_deriv<T> compute_sim_deriv(T time, sim_state<T> state)
{
	const auto rhs = compute_rhs(time, state);

	const auto accel = rhs.inertial_forces / rhs.mass;

	const auto ang_accel = rhs.inertia.inverse() *
		(-(state.angular_velocity.cross(
			 rhs.inertia * state.angular_velocity)) +
			rhs.craft_moments); // (10.10)

	return { state.velocity, accel, state.angular_velocity, ang_accel,
		rhs.rudder_angular_velocity, rhs.dagger_angular_velocity,
		rhs.sail_angular_velocity };
}

template <class T>
void gen_hull_body_points(
	std::vector<diff_area<T> > &hull_body_points, craft_layout<T> layout)
{
	auto L = layout.length_hull;
	auto D = layout.outer_diameter_hull;

	T side_area = M_PI * D * L;
	T circle_area = M_PI * D * D / 4;

	auto decimate = 2;

	auto div_circle = 6 / decimate;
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

	auto each_area = circle_area / circle_side_areas.size();

	for (auto &a : circle_side_areas) {
		a.area = each_area;
	}

	for (auto a : circle_side_areas) {
		hull_body_points.push_back(a);
		auto front_a = a;
		front_a.body_normal.y() = 1;
		front_a.body_position.y() = L;
		hull_body_points.push_back(front_a);
	}

	auto div_side_ang = 10 / decimate;
	auto div_side_length = 20 / decimate;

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

	auto side_each_area = side_area / side_ones.size();

	for (auto &a : side_ones) {
		a.area = side_each_area;
	}

	for (auto a : side_ones) {
		hull_body_points.push_back(a);
	}

	// for (auto a : hull_body_points) {
	// 	std::cout << a.body_position.x() << "," << a.body_position.y() <<
	// 		"," << a.body_position.z() << std::endl;
	// }
}

#endif