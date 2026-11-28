#ifndef CRAFT_LAYOUT_HPP_
#define CRAFT_LAYOUT_HPP_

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

template <class T> struct symmetric_foil_mat_props {
	Eigen::Matrix3<T> Icom;
	// Distance from leading edge to com.
	// As foil is symmetric about two other planes, com is on chord at half
	// span.
	T com;
	T mass;
};

template <class T> struct craft_mass_properties {
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;

	m3 sail_frame_to_craft;
	m3 daggerboard_frame_to_craft;
	m3 rudder_frame_to_craft;
	m3 canard_frame_to_craft;
	m3 moi;
	v3 s_C_R_C;
	v3 s_B_C_C;
	v3 s_RudCOM_C_C;
	v3 s_DagCOM_C_C;
	v3 s_SaiCOM_C_C;
	v3 s_CanCOM_C_C;
	T mass;
	T ballast_volume;
	T rudder_volume;
	T canard_volume;
	T daggerboard_volume;
};

// Given along axis of symmetry and off it.
template <class T> struct hollow_cylinder_moi {
	T along_axis;
	T off_axis;
};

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

template <class T> T moi_sphere(T mass, T radius)
{
	return 2 * mass * radius * radius / 5;
}

template <class T>
Eigen::Matrix3<T> huygens(Eigen::Matrix3<T> I_Bk, T m, Eigen::Vector3<T> s_Bk_R)
{
	return I_Bk + m * cross(s_Bk_R).transpose() * cross(s_Bk_R);
}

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

template <class T>
craft_mass_properties<T> mass_properties(craft_layout<T> const &L, T sail_angle,
	T daggerboard_angle, T rudder_angle)
{
	using v3 = Eigen::Vector3<T>;
	using m3 = Eigen::Matrix3<T>;
	const T pi = M_PI;

	const std::vector<Eigen::Vector2d> foil_profile = foil_section();

	m3 foil_moi_frame_to_foil_frame;
	foil_moi_frame_to_foil_frame << 0, 1, 0, -1, 0, 0, 0, 0, 1;

	// Sub bodies:
	// Sail
	const symmetric_foil_mat_props<T> sail_props = compute_foil_mat_props(
		foil_profile, L.chord_sail, L.span_sail, L.density_sail);
	const m3 sail_frame_to_craft = rotz(sail_angle);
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
	const m3 rudder_frame_to_craft = rotz(rudder_angle);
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
	const m3 daggerboard_frame_to_craft = rotz(daggerboard_angle);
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

	craft_mass_properties<T> ret;
	ret.sail_frame_to_craft = sail_frame_to_craft;
	ret.daggerboard_frame_to_craft = daggerboard_frame_to_craft;
	ret.rudder_frame_to_craft = rudder_frame_to_craft;
	ret.canard_frame_to_craft = canard_frame_to_craft;
	ret.moi = moi;
	ret.s_C_R_C = s_C_R_C;
	ret.s_B_C_C = s_B_R_C - s_C_R_C;
	ret.s_RudCOM_C_C = s_RudCOM_C_C;
	ret.s_DagCOM_C_C = s_DagCOM_C_C;
	ret.s_SaiCOM_C_C = s_SaiCOM_R_C;
	ret.s_CanCOM_C_C = s_CanCOM_C_C;
	ret.mass = craft_mass;
	ret.ballast_volume = ballast_volume;
	ret.rudder_volume = rudder_props.mass / L.density_rudder;
	ret.canard_volume = canard_props.mass / L.density_canard;
	ret.daggerboard_volume = daggerboard_props.mass / L.density_daggerboard;

	return ret;
}

#endif