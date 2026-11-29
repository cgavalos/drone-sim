#ifndef AERO_SHAPES_HPP_
#define AERO_SHAPES_HPP_

// Based on frontal area.
// Valid for Re > 1e4
template <class T> T cd_finite_cylinder_axial_flow(T L_D)
{
	std::array<T, 5> l_d_v{ 0.5, 1, 2, 4, 8 };
	std::array<T, 5> c_d_v{ 1.1, 0.9, 0.9, 0.9, 1.0 };
	L_D = std::clamp(L_D, l_d_v.front(), l_d_v.back());

	for (size_t i = 0; i < l_d_v.size() - 1; i++) {
		if (l_d_v[i] <= L_D && L_D <= l_d_v[i + 1]) {
			return linear(c_d_v[i], c_d_v[i + 1],
				quality(L_D, l_d_v[i], l_d_v[i + 1]));
		}
	}

	PROGRAMMER_ERROR;
}

/// Some Cd calc for axial flow at Re >1e4 or 1e5 or something.
/// Didn't have info for low Re. Blows up at low Re.
template <class T> T cd_axial_cylinder(T re, T L_D)
{
	return 0.78 +
		0.29 * std::pow(re, -1.0 / 5.0) * std::pow(L_D, 4.0 / 5.0);
}

// This is called "average" in the text
// p.624 gives a table of representative drag coefficients for many shapes,
// including finite cylinders. The finite values--for Re <~ 2e5 by the way--
// decrease as the length to diameter ratio shrinks.
// Our expected ratio ~3ft/4in ~= 9 if applied stupidly to the graph would
// reduce the average drag--which fits the L/D_infinity -> 1.2 value--by a
// factor of somethigng like 0.9/1.2 ~= 0.75
template <class T> T cd_smooth_cylinder_cross_flow(T re)
{
	std::array<T, 38> re_v{ 0.1, 0.2, 0.4, 0.6, 0.8, 1.0, 2.0, 4.0, 6.0,
		8.0, 10.0, 20.0, 40.0, 60.0, 80.0, 100.0, 200.0, 400.0, 600.0,
		800.0, 1000.0, 2000.0, 4000.0, 6000.0, 8000.0, 10000.0, 20000.0,
		40000.0, 60000.0, 80000.0, 100000.0, 200000.0, 300000.0,
		400000.0, 500000.0, 600000.0, 800000.0, 1000000.0 };
	std::array<T, 38> cd_v{ 55.5, 32.459016393442624, 17.258064516129032,
		12.741935483870968, 9.703703703703704, 8.592592592592592, 5.6,
		3.9, 3.3666666666666667, 3.033333333333333, 2.8, 2.4,
		2.2333333333333334, 2.066666666666667, 1.9384615384615385,
		1.8615384615384616, 1.5538461538461539, 1.2153846153846155,
		1.0461538461538462, 0.9461538461538461, 0.9076923076923077,
		0.8384615384615385, 0.9230769230769231, 1.1692307692307693,
		1.323076923076923, 1.3692307692307693, 1.2615384615384615,
		1.0461538461538462, 1.0461538461538462, 1.1076923076923078,
		1.1692307692307693, 1.2923076923076924, 1.0, 0.7083333333333334,
		0.3125, 0.31875000000000003, 0.34375, 0.359375 };

	re = std::clamp(re, re_v.front(), re_v.back());

	for (size_t i = 0; i < re_v.size() - 1; i++) {
		if (re_v[i] <= re && re <= re_v[i + 1]) {
			return linear(cd_v[i], cd_v[i + 1],
				quality(std::log(re), std::log(re_v[i]),
					std::log(re_v[i + 1])));
		}
	}

	PROGRAMMER_ERROR;
	return T(404);
}

template <class T> T cd_smooth_sphere_cross_flow(T re)
{
	std::array<T, 20> re_v{ 0.1, 0.4, 1.0, 4.0, 10.0, 40.0, 100.0, 400.0,
		1000.0, 4000.0, 10000.0, 40000.0, 100000.0, 200000.0,
		283076.92307692306, 316923.07692307694, 400000.0, 600000.0,
		800000.0, 1000000.0 };
	std::array<T, 20> cd_v{ 219.17808219178082, 58.5, 27.096774193548388,
		8.444444444444445, 4.45, 1.803030303030303, 1.1363636363636362,
		0.6583333333333333, 0.5135135135135135, 0.4, 0.4,
		0.4972972972972973, 0.4648648648648649, 0.4,
		0.34769230769230774, 0.15500000000000003, 0.08448979591836735,
		0.08857142857142858, 0.11666666666666667, 0.13833333333333334 };

	re = std::clamp(re, re_v.front(), re_v.back());

	for (size_t i = 0; i < re_v.size() - 1; i++) {
		if (re_v[i] <= re && re <= re_v[i + 1]) {
			return linear(cd_v[i], cd_v[i + 1],
				quality(std::log(re), std::log(re_v[i]),
					std::log(re_v[i + 1])));
		}
	}

	PROGRAMMER_ERROR;
}

#endif