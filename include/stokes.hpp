#ifndef STOKES_HPP__
#define STOKES_HPP__

#include <Eigen/Core>

template <class T> struct wave_result {
	T height;
	T d_eta_dx;
	Eigen::Vector2<T> velocity;
	T mean_fluid_speed;
};

/// @brief Wave position is: x = normal x position, y = height above mean
/// wave function: [wave positions] -> [(wave height, wave velocity)]
/// wave positions are (x, y)
/// @tparam T
/// @param wave_position
/// @param k
/// @param eps
/// @param g
/// @param omega
/// @param t
/// @return
template <class T>
wave_result<T> fifth_order_stokes_deep_water(
	Eigen::Vector2<T> wave_position, T k, T eps, T g, T omega, T t)
{
	const auto x = wave_position.x();
	const auto y = wave_position.y();

	const T theta = k * x - omega * t;

	const T c1 = std::cos(1 * theta);
	const T c2 = std::cos(2 * theta);
	const T c3 = std::cos(3 * theta);
	const T c4 = std::cos(4 * theta);
	const T c5 = std::cos(5 * theta);

	const T e2 = eps * eps;
	const T e3 = e2 * eps;
	const T e4 = e3 * eps;
	const T e5 = e4 * eps;

	const T k_eta = eps * c1 + e2 * c2 / 2 + e3 * (c3 - c1) * 3 / 8 +
		e4 * (c2 + c4) / 3 +
		e5 * (-422 * c1 + 297 * c3 + 125 * c5) / 384;

	const T eky = std::exp(k * y);
	const T e2ky = eky * eky;

	const T s1 = std::sin(1 * theta);
	const T s2 = std::sin(2 * theta);
	const T s3 = std::sin(3 * theta);
	const T s4 = std::sin(4 * theta);
	const T s5 = std::sin(5 * theta);

	const T grad_factor = std::sqrt(k * k * k / g);
	const T grad_x = k *
		(e5 * (6 * e2ky * c3 - 37 * c1) * eky + 24 * e4 * e2ky * c2 -
			3 * e4 - 12 * e3 * eky * c1 - 12 * e2 +
			24 * eps * eky * c1 - 24) /
		(24 * grad_factor);
	const T grad_y = eps * k *
		(e4 * (-6 * e2ky * -s3 + 37 * -s1) - 24 * e3 * eky * -s2 +
			12 * e2 * -s1 - 24 * -s1) *
		eky / (24 * grad_factor);

	const T B_22 = 1.0 / 2;
	const T B_31 = -3.0 / 8;
	const T B_42 = 1.0 / 3;
	const T B_44 = 1.0 / 3;
	const T B_53 = 99.0 / 128;
	const T B_55 = 125.0 / 384;

	const T d_eta_dx = eps * k *
		(2 * B_22 * eps * -s2 + B_31 * e2 * (-s1 - 3 * -s3) +
			e4 *
				(3 * B_53 * -s3 + 5 * B_55 * -s5 -
					(B_53 + B_55) * -s1) +
			2 * e3 * (B_42 * -s2 + 2 * B_44 * -s4) + -s1);

	const T mean_fluid_speed = (1 + e2 / 2 + e4 / 8) / std::sqrt(k / g);

	return { k_eta / k, d_eta_dx, { grad_x, grad_y }, mean_fluid_speed };
}

#endif