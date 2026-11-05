#include <cmath>
#include <cassert>

#include "linalg.hpp"

template <class T>
bool close(v3<T> a, v3<T> b) {
    T eps = 1e-6;
    return (a - b).norm() < eps;
}

int main(void) {
    m3<int> m1 = {
        2, 3, 5, 
        7, 11, 13,
        17, 19, 23
    };
    m3<int> m2 = {
        29, 31, 37, 
        41, 43, 47,
        53, 59, 61
    };
    m3<int> expected = {
        446, 486, 520,
        1343, 1457, 1569,
        2491, 2701, 2925
    };
    assert(m1 * m2 == expected);

    v3<int> v = {
        29, 
        41, 
        53
    };
    v3<int> vexpected = {
        446, 
        1343, 
        2491
    };
    
    assert(m1 * v == vexpected);

    v3<int> v2 = {
        31,
        43,
        59
    };

    v3<int> cross_expected = {
        140,
        -68,
        -24
    };

    assert(v.cross() * v2 == cross_expected);

    q<int> quat = {
        134,
        142,
        146,
        158
    };

    v3<int> omega = {
        83,
        89,97
    };

    q<int> expected_deriv = {
        -20053,
        5611,
        5633,
        6759
    };

    assert(quat.deriv(omega) == expected_deriv);

    m3<int> t = {
        0, 0, 1,
        -1, 0, 0,
        0, 1, 0
    };

    assert(t.inverse() == t.transpose());

    q<double> some_q = {1.0, 0.0, 0.0, 0.0};
    assert(some_q.norm() == 1.0);

    v3<double> axis = {1, 2, 3};
    axis = axis.normalized();
    auto random_q = q<double>::rotation(axis, 1.234);

    // std::cout << random_q.rotation_matrix().det() << std::endl;
    assert(abs(random_q.rotation_matrix().det() - 1) < 1e-6);

    assert(m2.det() == 520);

    v3<double> x = {1, 0, 0};
    v3<double> y = {0, 1, 0};
    v3<double> z = {0, 0, 1};

    auto rot = q<double>::rotation(z, M_PI_2).rotation_matrix() * x;
    // std::cout << rot.x << " " << rot.y << " " << rot.z << std::endl;
    assert(close(rot, y));
}