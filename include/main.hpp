#ifndef SIM_HPP__
#define SIM_HPP__

#include <Eigen/Core>

// This shouldn't be here!
// Simulation should receive precomputed MOI tensors that only need to be
// rotated, etc.
// TODO: Profile and work on fastest way to get MOI information into sim.
// I bet we'll remove this eventually.
#include <models.hpp>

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

	// Positive
	T radial_distance_rudder;
	// Positive
	T radial_distance_daggerboard;
	// Positive
	T radial_distance_sail;

	T diameter_ballast;
	T density_ballast;

	T foil_section_area;
	T density_foils;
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

	return diag({ Ixx, Iyy, Izz });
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
	const auto x = v.x();
	const auto y = v.y();
	const auto z = v.z();
	ret << 0, -z, y, z, 0, -x, -y, x, 0;
	return ret;
}

// Returns material properties in FOIL FRAME.
template <class T, class U>
symmetric_foil_mat_props<T> compute_foil_mat_props(
	std::vector<Eigen::Vector2<U> > const &profile, T chord, T span,
	T density)
{
	Eigen::Matrix3<T> I_L;
	T total_volume = 0;
	T com = 0;

	for (auto i = 0; i < profile.size() - 1; i++) {
		const auto x1 = profile[i].x() * chord;
		const auto x2 = profile[i + 1].x() * chord;
		const auto y1 = profile[i].y() * chord;
		const auto y2 = profile[i + 1].y() * chord;
		I_L += symmetric_trapezoid_area_moi(span, x1, x2, y1, y2);
		const auto V = symmetric_trapezoid_volume(span, x1, x2, y1, y2);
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
	return Eigen::AngleAxis<T>(angle, Eigen::Vector3<T>::UnitZ());
}

template <class T>
Eigen::Matrix3<T> huygens(Eigen::Matrix3<T> I_Bk, T m, Eigen::Vector3<T> s_Bk_R)
{
	return I_Bk + m * cross(s_Bk_R).transpose() * cross(s_Bk_R);
}

template <class T> step_minus_one<T> compute_rhs(T time, sim_state<T> state)
{
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;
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

	const craft_layout<T> &L = state.layout;

	// Compute mass and com in body coordinates

	std::vector<Eigen::Vector2d> foil_profile = foil_section();

	m3 foil_moi_frame_to_foil_frame;
	foil_moi_frame_to_foil_frame << 0, 1, 0, -1, 0, 0, 0, 0, 1;

	// Sub bodies:
	// Sail
	const auto sail_props = compute_foil_mat_props(
		foil_profile, L.chord_sail, L.span_sail, L.density_foils);
	const auto sail_frame_to_craft = rotz(state.sail_angle);
	const auto s_SaiCOM_R_C = v3::UnitY() * L.rear_hull_distance_root_sail +
		v3::UnitZ() * (L.radial_distance_sail + L.span_sail / 2) +
		sail_frame_to_craft * v3::UnitY() *
			(L.chord_sail / 4 - sail_props.com);
	const auto sail_moi_frame_to_craft =
		sail_frame_to_craft * foil_moi_frame_to_foil_frame; // T^{CS}
	const auto sail_moi_in_craft = sail_moi_frame_to_craft *
		sail_props.Icom * sail_moi_frame_to_craft.transpose();

	// Rudder
	const auto rudder_props = compute_foil_mat_props(
		foil_profile, L.chord_rudder, L.span_rudder, L.density_foils);
	const auto rudder_frame_to_craft = rotz(state.rudder_angle);
	const auto s_RudCOM_R_C =
		v3::UnitY() * L.rear_hull_distance_root_rudder +
		v3::UnitZ() * -(L.radial_distance_rudder + L.span_rudder / 2) +
		rudder_frame_to_craft * v3::UnitY() *
			(L.chord_rudder / 4 - rudder_props.com);
	const auto rudder_moi_frame_to_craft =
		rudder_frame_to_craft * foil_moi_frame_to_foil_frame;
	const auto rudder_moi_in_craft = rudder_moi_frame_to_craft *
		rudder_props.Icom * rudder_moi_frame_to_craft.transpose();

	// Daggerboard
	const auto daggerboard_props = compute_foil_mat_props(foil_profile,
		L.chord_daggerboard, L.span_daggerboard, L.density_foils);
	const auto daggerboard_frame_to_craft = rotz(state.daggerboard_angle);
	const auto s_DagCOM_R_C =
		v3::UnitY() * L.rear_hull_distance_root_daggerboard +
		v3::UnitZ() *
			(L.radial_distance_daggerboard +
				L.span_daggerboard / 2) +
		daggerboard_frame_to_craft * v3::UnitY() *
			(L.chord_daggerboard / 4 - daggerboard_props.com);
	const auto daggerboard_moi_frame_to_craft =
		daggerboard_frame_to_craft * foil_moi_frame_to_foil_frame;
	const auto daggerboard_moi_in_craft = daggerboard_moi_frame_to_craft *
		daggerboard_props.Icom *
		daggerboard_moi_frame_to_craft.transpose();

	// Ballast
	const auto br = L.diameter_ballast / 2.0;
	const auto ballast_mass =
		L.density_ballast * 4.0 / 3.0 * pi * br * br * br;
	const auto ballast_moi = moi_sphere(ballast_mass, br);
	const auto ballast_moi_craft = diag(v3::Unit() * ballast_moi);
	v3 s_B_R_C{ 0, L.rear_hull_distance_root_daggerboard,
		-(L.radial_distance_daggerboard + L.span_daggerboard +
			L.diameter_ballast / 2) };

	// Hull wall
	const auto mass_hull_outer =
		volume_hollow_cylinder(L.inner_diameter_hull / 2,
			L.outer_diameter_hull / 2, L.length_hull) *
		L.density_hull_wall;
	const auto moi_hull_outer = moi_hollow_cylinder(mass_hull_outer,
		L.inner_diameter_hull / 2, L.outer_diameter_hull / 2,
		L.length_hull);
	const auto moi_hull_outer_craft = diag({ moi_hull_outer.off_axis,
		moi_hull_outer.along_axis, moi_hull_outer.off_axis });

	// Hull Innards
	const auto mass_hull_inner = volume_hollow_cylinder(0,
					     L.inner_diameter_hull / 2,
					     L.length_hull) *
		L.density_hull_innards;
	const auto moi_hull_inner = moi_hollow_cylinder(
		mass_hull_outer, 0, L.inner_diameter_hull / 2, L.length_hull);
	const auto moi_hull_inner_craft = diag({ moi_hull_inner.off_axis,
		moi_hull_inner.along_axis, moi_hull_inner.off_axis });

	const auto s_Hull_R_C = v3::UnitY() * L.length_hull / 2;

	const v3 s_HCOM_R_C{ 0, L.length_hull / 2.0, 0 };

	// Compute COM
	// Rear point of craft is R
	// COM is C
	// Vector naming convention is s_point_P_relative_to_R_in_frame_F
	v3 s_C_R_C;

	s_C_R_C += s_HCOM_R_C * (mass_hull_inner + mass_hull_outer);
	s_C_R_C += s_RudCOM_R_C * rudder_props.mass;
	s_C_R_C += s_DagCOM_R_C * daggerboard_props.mass;
	s_C_R_C += s_SaiCOM_R_C * sail_props.mass;
	s_C_R_C += s_B_R_C * ballast_mass;

	const auto craft_mass = mass_hull_inner + mass_hull_outer +
		rudder_props.mass + daggerboard_props.mass + sail_props.mass +
		ballast_mass;
	s_C_R_C /= craft_mass;

	// Compute MOI about craft COM
	m3 moi;
	moi += huygens(
		moi_hull_inner_craft, mass_hull_inner, s_Hull_R_C - s_C_R_C);
	moi += huygens(
		moi_hull_outer_craft, mass_hull_outer, s_Hull_R_C - s_C_R_C);
	moi += huygens(
		rudder_moi_in_craft, rudder_props.mass, s_RudCOM_R_C - s_C_R_C);
	moi += huygens(daggerboard_moi_in_craft, daggerboard_props.mass,
		s_DagCOM_R_C - s_C_R_C);
	moi += huygens(
		sail_moi_in_craft, sail_props.mass, s_SaiCOM_R_C - s_C_R_C);
	moi += huygens(ballast_moi_craft, ballast_mass, s_B_R_C - s_C_R_C);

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

	ret.mass = craft_mass;
	ret.inertia = moi;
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