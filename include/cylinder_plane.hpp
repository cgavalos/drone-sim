#ifndef CYLINDER_PLANE_HPP_
#define CYLINDER_PLANE_HPP_

#include <cmath>
#include <algorithm>
#include <cassert>

#include "constants.hpp"

template <class T> struct cylinder_plane_clip_result {
	/// Volume of the clipped region. Ranges from 0 to pi.
	T volume;
	/// X location of COV. Ranges from 0 to 1.
	T cov_x;
	/// Y location of COV. Ranges from 0 (bottom) to 2 (top)
	T cov_y;
};

template <class T> T safe_div(T num, T den)
{
	if (den == 0) {
		return num;
	}

	return num / den;
}

/// @brief Threshold below which the clip is considered completely flat. Flat
/// clip equations are used instead to avoid numeric instability.
/// @tparam T Numeric type
/// @return epsilon
template <class T> T cylinder_plane_clip_eps()
{
	static_assert(std::is_same_v<T, float> || std::is_same_v<T, double>);

	if (std::is_same_v<T, float>) {
		return 1e-2f;
	} else {
		return 1e-6;
	}
}

/// @brief Returns cylinder-plane clip quantities. Cylinder has unit radius and
/// length.
/// 0 <= h1 <= h2 <= 2
/// @tparam T Numeric type
/// @param h1 Height of left clip
/// @param h2 Height of right clip
/// @param eps Threshold of (h2 - h1) below which their difference is considered
/// zero.
/// @return Structure containing clipping results.
template <class T>
cylinder_plane_clip_result<T> cylinder_plane_clip(T h1, T h2, T eps)
{
	bool good = 0 <= h1 && h1 <= h2 && h2 <= 2;

	if (!good) {
		std::cerr << h1 << "," << h2 << "\n";
	}

	assert(good);
	const T d = h2 - h1;
	const T Q1 = std::sqrt(std::max(1 - (h2 - 1) * (h2 - 1), T(0)));
	const T Q4 = std::asin(std::clamp(h2 - 1, T(-1), T(1)));

	if (d < eps) {
		cylinder_plane_clip_result<T> ret;
		ret.volume = (h2 - 1) * Q1 + Q4 + std::numbers::pi / 2;
		ret.cov_x = 0.5;
		ret.cov_y = 1 - safe_div(2 * Q1 * Q1 * Q1 / 3, ret.volume);
		return ret;
	}

	const T h_0 = h1;
	const T Q2 = std::sqrt(std::max(2 - h_0, T(0)));
	const T Q3 = std::asin(std::clamp(h_0 - 1, T(-1), T(1)));
	const T Q5 = std::sqrt(std::max(h_0, T(0)));
	const T v_d_nonzero = ((d * d / 3 + 2 * h_0 * d / 3 - 2 * d / 3 +
				       h_0 * h_0 / 3 - 2 * h_0 / 3 + 1) *
					      Q1 +
				      d * std::numbers::pi / 2 +
				      (-(Q5 * Q5 * Q5 * Q5 * Q5) / 3 +
					      2 * Q5 * Q5 * Q5 / 3 - Q5) *
					      Q2 +
				      (1 - h_0) * Q3 + (h_0 - 1 + d) * Q4) /
		d;

	const T com_x_unscaled =
		(6 * d * d * d * Q1 + 10 * d * d * h_0 * Q1 - 10 * d * d * Q1 +
			12 * d * d * Q4 + 6 * std::numbers::pi * d * d +
			2 * d * h_0 * h_0 * Q1 - 4 * d * h_0 * Q1 + 5 * d * Q1 +
			2 * Q5 * Q5 * Q5 * Q5 * Q5 * Q5 * Q5 * Q2 -
			6 * Q5 * Q5 * Q5 * Q5 * Q5 * Q2 +
			19 * Q5 * Q5 * Q5 * Q2 - 15 * Q5 * Q2 -
			2 * h_0 * h_0 * h_0 * Q1 + 6 * h_0 * h_0 * Q1 +
			12 * h_0 * h_0 * Q3 - 12 * h_0 * h_0 * Q4 -
			19 * h_0 * Q1 - 24 * h_0 * Q3 + 24 * h_0 * Q4 +
			15 * Q1 + 15 * Q3 - 15 * Q4) /
		(24 * d * d);

	const T com_y_unscaled =
		(d * Q1 *
				(-2 * d * d - 6 * d * h_0 + 6 * d -
					6 * h_0 * h_0 + 12 * h_0 - 1) +
			2 * Q5 * Q5 * Q5 * Q5 * Q5 * Q5 * Q5 * Q2 -
			6 * Q5 * Q5 * Q5 * Q5 * Q5 * Q2 + Q5 * Q5 * Q5 * Q2 +
			3 * Q5 * Q2 - 2 * h_0 * h_0 * h_0 * Q1 +
			6 * h_0 * h_0 * Q1 - h_0 * Q1 - 3 * Q1 - 3 * Q3 +
			3 * Q4) /
		(12 * d);

	cylinder_plane_clip_result<T> ret;
	ret.volume = v_d_nonzero;
	ret.cov_x = safe_div(com_x_unscaled, ret.volume);
	ret.cov_y = 1 - safe_div(com_y_unscaled, ret.volume);
	return ret;
}

/// @brief Returns cylinder-plane clip quantities in cylinder coordinates.
/// Cylinder has given dimensions. X coordinate is along cylinder axis. Y is
/// normal to cylinder axis with a positive dot product with the vertical.
/// @tparam T Numeric type
/// @param depth Depth of cylinder geometric center below surface. Positive
/// numbers are below water's surface.
/// @param diameter Diameter of cylinder
/// @param length Length of cylinder
/// @param off_vertical_angle Angle between cylinder axis and the vertical. Must
/// be between 0 and pi/2 radians.
/// @return Clipping results. Note that COV is in cylinder coordinates!
template <class T>
cylinder_plane_clip_result<T> non_unit_cylinder_plane_clip(
	T depth, T diameter, T length, T off_vertical_angle, T eps)
{
	const T D = diameter;
	const T L = length;
	const T h = depth;
	const T theta = std::clamp(off_vertical_angle,
		T(std::numbers::pi / 180), T(std::numbers::pi / 2));

	if (std::abs(theta - std::numbers::pi / 2) < 1e-3) {
		// It's flat
		const T real_h = D / 2 + depth;
		const T h = std::clamp(real_h / D * 2, T(0), T(2));
		const cylinder_plane_clip_result<T> unit_result =
			cylinder_plane_clip(h, h, eps);

		const T V_mixed = (unit_result.volume / std::numbers::pi) *
			std::numbers::pi * D * D / 4 * L;
		const T mid_y_pos_com = (unit_result.cov_y - 1) * D / 2;
		cylinder_plane_clip_result<T> ret;
		ret.volume = V_mixed;
		ret.cov_x = 0;
		ret.cov_y = safe_div(mid_y_pos_com * V_mixed, ret.volume);
		return ret;
	}

	// const T lb_sub = c + t([lb_len, 0]);
	const T S = std::sin(theta);
	const T C = std::cos(theta);
	const T l_ent = (h - D / 2 * S) / C;
	const T rb_len = std::clamp(l_ent, -L / 2, L / 2);
	// const T rb_sub = c + t([rb_len, 0]);
	// Hypothesis:
	// Left bound of mixed region is right bound of submerged region
	const T l_exit = (h + D / 2 * S) / C;
	const T rb_mixed_len = std::clamp(l_exit, rb_len, L / 2);
	// const T rb_mixed = c + t([rb_mixed_len, 0]);

	const auto h_of_l_func = [S, C](T h_0, T l) {
		return (h_0 - l * C) / S;
	};

	const T h2 = std::clamp(
		(h_of_l_func(h, rb_len) + D / 2) * (2 / D), T(0), T(2));
	const T h1 = std::clamp(
		(h_of_l_func(h, rb_mixed_len) + D / 2) * (2 / D), T(0), T(2));

	const cylinder_plane_clip_result<T> unit_result =
		cylinder_plane_clip(h1, h2, eps);

	const T l_com =
		rb_mixed_len + unit_result.cov_x * (rb_len - rb_mixed_len);
	const T mid_y_pos_com = (unit_result.cov_y - 1) * D / 2;
	const T V_mixed = (unit_result.volume / std::numbers::pi) *
		std::numbers::pi * (D / 2) * (D / 2) * (rb_mixed_len - rb_len);

	const T l_subm_com = (-L / 2 + rb_len) / 2;
	const T subm_V =
		std::numbers::pi * (D / 2) * (D / 2) * (rb_len - (-L / 2));

	cylinder_plane_clip_result<T> ret;
	ret.volume = subm_V + V_mixed;
	ret.cov_x = safe_div(l_subm_com * subm_V + l_com * V_mixed, ret.volume);
	ret.cov_y = safe_div(mid_y_pos_com * V_mixed, ret.volume);
	return ret;
}

#endif