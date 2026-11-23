#ifndef CYLINDER_PLANE_HPP_
#define CYLINDER_PLANE_HPP_

#include <cmath>
#include <algorithm>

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
cylinder_plane_clip_result<T> cylinder_plane_clip(T h1, T h2, T eps = 1e-6)
{
	assert(0 <= h1);
	assert(h1 <= h2);
	assert(h2 <= 2);
	constexpr T pi = M_PI;
	const T d = h2 - h1;
	const T Q1 = std::sqrt(std::max(1 - (h2 - 1) * (h2 - 1), T(0)));
	const T Q4 = std::asin(std::clamp(h2 - 1, T(-1), T(1)));

	if (d < eps) {
		cylinder_plane_clip_result<T> ret;
		ret.volume = (h2 - 1) * Q1 + Q4 + pi / 2;
		ret.cov_x = 0;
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
				      d * pi / 2 +
				      (-(Q5 * Q5 * Q5 * Q5 * Q5) / 3 +
					      2 * Q5 * Q5 * Q5 / 3 - Q5) *
					      Q2 +
				      (1 - h_0) * Q3 + (h_0 - 1 + d) * Q4) /
		d;

	const T com_x_unscaled =
		(6 * d * d * d * Q1 + 10 * d * d * h_0 * Q1 - 10 * d * d * Q1 +
			12 * d * d * Q4 + 6 * pi * d * d +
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

#endif