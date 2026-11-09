#ifndef STOKES_HPP__
#define STOKES_HPP__

#include <Eigen/Core>

template <class T>
struct wave_result {
	T height;
	Eigen::Vector2<T> velocity;
};

// Wave position is: x = normal x position, y = height above mean
// wave function: [wave positions] -> [(wave height, wave velocity)]
// wave positions are (x, y)
template <class T>
wave_result<T> fifth_order_stokes_deep_water(
	Eigen::Vector2<T> wave_position,
	T k,
	T eps,
	T g
) {
	auto x = wave_position.x();
	auto y = wave_position.y();

	T c1 = std::cos(1 * k * x);
	T c2 = std::cos(2 * k * x);
	T c3 = std::cos(3 * k * x);
	T c4 = std::cos(4 * k * x);
	T c5 = std::cos(5 * k * x);

	T e2 = eps * eps;
	T e3 = e2 * eps;
	T e4 = e3 * eps;
	T e5 = e4 * eps;

	T k_eta = eps * c1 +
		e2 * c2 / 2 +
		e3 * (c3 - c1) * 3 / 8 +
		e4 * (c2 + c4) / 3 +
		e5 * (-422 * c1 + 297 * c3 + 125 * c5) / 384;

	T eky = std::exp(k * y);
	T e2ky = eky * eky;
	T e3ky = e2ky * eky;

	T s1 = std::sin(1 * k * x);
	T s2 = std::sin(2 * k * x);
	T s3 = std::sin(3 * k * x);

	T grad_factor = std::sqrt(k * k * k / g);
	T grad_x = -k * (1 + e2 / 2 + e4 / 8) + eps * eky * k * c1 - e3 * eky * k * c1 / 2 +
		e4 * e2ky * k * c2 + e5 * (-37 * eky * k * c1 / 24 + e3ky * 3 * k * c3 / 12);
	T grad_y = eps * k * eky * s1 - e3 * k * eky * s1 / 2 +
		e4 * k * e2ky * s2 + e5 * (-37 * k * eky * s1 / 24 + 3 * k * e3ky * s3 / 12);

	return {
		k_eta / k,
		{grad_x / grad_factor, grad_y / grad_factor}
	};
}

#endif