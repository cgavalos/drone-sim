#include <iostream>
#include <cmath>
#include <assert.h>

template <class T>
struct m3;

template <class T>
struct q;

template <class T>
struct v3 {
    T x, y, z;

    v3<T> normalized() const {
        T n = norm();
        
        return {
            x / n,
            y / n,
            z / n
        };
    }

    T norm() const {
        return sqrt(x * x + y * y + z * z);
    }

    m3<T> cross() const {
        return {
            0, -z, y,
            z, 0, -x,
            -y, x, 0
        };
    };

    bool operator==(v3<T> o) const {
        return x == o.x && y == o.y && z == o.z;
    }

    v3<T> operator*(T f) const {
        return {
            x * f,
            y * f,
            z * f
        };
    }

    v3<T> operator-(v3<T> o) const {
        return {
            x - o.x,
            y - o.y,
            z - o.z
        };
    }

    v3<T> operator+(v3<T> o) const {
        return {
            x + o.x,
            y + o.y,
            z + o.z
        };
    }
};

template <class T>
struct q {
    T q0, q1, q2, q3;

    static q<T> identity() {
        return {
            1,
            0,
            0,
            0
        };
    }

    q<T> normalized() const {
        T n = norm();

        return {
            q0 / n,
            q1 / n,
            q2 / n,
            q3 / n
        };
    }

    T norm() const {
        return sqrt(q0*q0 + q1*q1 + q2*q2 + q3*q3);
    }

    bool operator==(q<T> o) const {
        return q0 == o.q0 && q1 == o.q1 && q2 == o.q2 && q3 == o.q3;
    }

    static q<T> rotation(v3<T> axis, T angle) {
        T s = sin(angle / 2);

        return {
            cos(angle / 2),
            s * axis.x,
            s * axis.y,
            s * axis.z
        };
    }

    v3<T> qv() const {
        return {
            q1, q2, q3
        };
    }

    q<T> deriv(v3<T> omega) const {
        T two = 2;
        T p = omega.x;
        T q = omega.y;
        T r = omega.z;

        return {
            (0      - p * q1 - q * q2 - r * q3) / two,
            (p * q0 + 0      + r * q2 - q * q3) / two,
            (q * q0 - r * q1 + 0      + p * q3) / two,
            (r * q0 + q * q1 - p * q2 + 0) / two,
        };
    }

    // If this is your attitude quaternion, this converts a vector 
    // expressed in body coordinates to one in inertial coordinates.
    m3<T> rotation_matrix() const {
        // Darn you Zipfel!
        // return m3<T>{
        //     q0*q0 + q1*q1 - q2*q2 - q3*q3, 2 * (q1*q2 - q0*q3), 2 * (q1*q3 + q0*q2),
        //     2 * (q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2 * (q2*q3 - q0*q1),
        //     2 * (q1*q3 - q0*q2), 2 * (q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3
        // };
        T o = 1;
        T t = T(2) / (q0*q0 + q1*q1 + q2*q2 + q3*q3);
        T qr = q0;
        T qi = q1;
        T qj = q2;
        T qk = q3;

        return m3<T>{
            o - t * (qj*qj + qk*qk), t * (qi*qj - qk*qr), t * (qi*qk + qj*qr),
            t * (qi*qj + qk*qr), o - t * (qi * qi + qk * qk), t * (qj*qk - qi*qr),
            t * (qi*qk - qj*qr), t * (qj*qk + qi*qr), o - t * (qi*qi + qj*qj)
        };
    }

    q<T> operator+(q<T> o) const {
        return {
            q0 + o.q0,
            q1 + o.q1,
            q2 + o.q2,
            q3 + o.q3
        };
    }
};

template <class T>
struct m2 {
    T m00, m01, m10, m11;

    T det() const {
        return m00 * m11 - m01 * m10;
    }
};

template <class T>
struct m3 {
    T m00, m01, m02, m10, m11, m12, m20, m21, m22;

    static m3<T> diag(v3<T> v) {
        return {
            v.x, 0, 0,
            0, v.y, 0,
            0, 0, v.z
        };
    }

    T det() const {
        return m00 * m2<T>{m11, m12, m21, m22}.det() - 
            m01 * m2<T>{m10, m12, m20, m22}.det() + 
            m02 * m2<T>{m10, m11, m20, m21}.det();
    }

    m3<T> operator/(T f) const {
        return {
            m00 / f, m01 / f, m02 / f,
            m10 / f, m11 / f, m12 / f,
            m20 / f, m21 / f, m22 / f
        };
    }

    m3<T> operator*(T f) const {
        return {
            m00 * f, m01 * f, m02 * f, 
            m10 * f, m11 * f, m12 * f, 
            m20 * f, m21 * f, m22 * f
        };
    }

    v3<T> operator*(v3<T> v) const {
        return {
            m00 * v.x + m01 * v.y + m02 * v.z,
            m10 * v.x + m11 * v.y + m12 * v.z,
            m20 * v.x + m21 * v.y + m22 * v.z
        };
    };

    m3<T> operator*(m3<T> o) const {
        return {
            m00 * o.m00 + m01 * o.m10 + m02 * o.m20, /**/ m00 * o.m01 + m01 * o.m11 + m02 * o.m21, /**/ m00 * o.m02 + m01 * o.m12 + m02 * o.m22, 
            m10 * o.m00 + m11 * o.m10 + m12 * o.m20, /**/ m10 * o.m01 + m11 * o.m11 + m12 * o.m21, /**/ m10 * o.m02 + m11 * o.m12 + m12 * o.m22, 
            m20 * o.m00 + m21 * o.m10 + m22 * o.m20, /**/ m20 * o.m01 + m21 * o.m11 + m22 * o.m21, /**/ m20 * o.m02 + m21 * o.m12 + m22 * o.m22
        };
    }

    m3<T> operator+(m3<T> o) const {
        return {
            m00 + o.m00, m01 + o.m01, m02 + o.m02,
            m10 + o.m10, m11 + o.m11, m12 + o.m12,
            m20 + o.m20, m21 + o.m21, m22 + o.m22
        };
    }

    bool operator==(m3<T> o) const {
        return m00 == o.m00 && m01 == o.m01 && m02 == o.m02 && 
               m10 == o.m10 && m11 == o.m11 && m12 == o.m12 && 
               m20 == o.m20 && m21 == o.m21 && m22 == o.m22;
    }

    m3<T> transpose() const {
        return {
            m00, m10, m20,
            m01, m11, m21,
            m02, m12, m22
        };
    }

    m3<T> inverse() const {
        auto a11 = m00;
        auto a12 = m01;
        auto a13 = m02;

        auto a21 = m10;
        auto a22 = m11;
        auto a23 = m12;

        auto a31 = m20;
        auto a32 = m21;
        auto a33 = m22;

        return m3<T>{
            m2<T>{a22, a23, a32, a33}.det(), m2<T>{a13, a12, a33, a32}.det(), m2<T>{a12, a13, a22, a23}.det(), 
            m2<T>{a23, a21, a33, a31}.det(), m2<T>{a11, a13, a31, a33}.det(), m2<T>{a13, a11, a23, a21}.det(), 
            m2<T>{a21, a22, a31, a32}.det(), m2<T>{a12, a11, a32, a31}.det(), m2<T>{a11, a12, a21, a22}.det()
        } / det();
    };
};

template <class T, class Y>
struct rk4_result {
    T t;
    Y y;
};

// https://en.wikipedia.org/wiki/Runge–Kutta_methods
template <class F, class T, class Y>
rk4_result<T, Y> rk4_step(F f, T t0, Y y0, T h) {
    auto half_h = h / 2;
    auto k1 = f(t0, y0);
    auto k2 = f(t0 + half_h, y0 + k1 * half_h);
    auto k3 = f(t0 + half_h, y0 + k2 * half_h);
    auto k4 = f(t0 + h, y0 + k3 * h);

    return {
        t0 + h,
        y0 + (k1 + k2 * 2 + k3 * 2 + k4) * (h/6)
    };
}

template <class T, class F>
F exp_deriv(T t, F f) {
    (void)t;
    return f;
}



void demonstrate_exp(void) {
    auto steps = 100;
    auto t_stop = 2.0;
    auto h = t_stop / steps;

    rk4_result<double, double> state = {
        0.0,
        1.0
    };

    for (auto i = 0; i < steps; i++) {
        auto new_state = rk4_step(
            exp_deriv<double, double>,
            state.t,
            state.y,
            h
        );

        state = new_state;
    }
    
    std::cout << "exp(2) is approximately " << state.y << std::endl;
}

template <class T>
struct lorenz_deriv {
    T xd, yd, zd;

    lorenz_deriv<T> operator*(double v) {
        return {
            xd * v,
            yd * v,
            zd * v
        };
    }

    lorenz_deriv<T> operator+(lorenz_deriv<T> v) {
        return {
            xd + v.xd,
            yd + v.yd,
            zd + v.zd
        };
    }
};

template <class T>
struct lorenz_state {
    T x, y, z;
    T sigma, rho, beta;

    lorenz_state<T> operator+(lorenz_deriv<T> v) {
        return {
            x + v.xd,
            y + v.yd,
            z + v.zd,
            sigma,
            rho,
            beta
        };
    }
};

template <class T>
lorenz_deriv<T> compute_lorenz_deriv(T t, lorenz_state<T> y) {
    (void)t;
    return {
        y.sigma * (y.y - y.x),
        y.x * (y.rho - y.z) - y.y,
        y.x * y.y - y.beta * y.z
    };
}

void demonstrate_lorenz() {
    auto t_end = 100.0;
    auto h = 1e-3;

    lorenz_state<double> initial;
    initial.x = 10.0;
    initial.y = 10.0;
    initial.z = 10.0;

    initial.rho = 28.0;
    initial.sigma = 10.0;
    initial.beta = 8.0/3.0;

    rk4_result<double, lorenz_state<double>> state = {
        0.0,
        initial
    };
    
    std::cout << "t,x,y,z,rho,sigma,beta" << std::endl;

    while (state.t < t_end) {
        std::cout << state.t << "," << 
            state.y.x << "," << state.y.y << "," << state.y.z << "," << 
            state.y.rho << "," << state.y.sigma << "," << state.y.beta << std::endl;

        state = rk4_step(
            compute_lorenz_deriv<double>,
            state.t,
            state.y,
            h
        );
    }
}

template <class T>
struct tennis_deriv;

template <class T>
struct tennis_state {
    q<T> attitude;
    v3<T> omega;
    m3<T> I;

    tennis_state<T> operator+(tennis_deriv<T> deriv) {
        auto new_attitude = attitude + attitude.deriv(deriv.omega);
        return {
            new_attitude.normalized(),
            omega + deriv.alpha,
            I
        };
    };
};

template <class T>
struct tennis_deriv {
    v3<T> omega, alpha;

    tennis_deriv<T> operator*(T f) {
        return {
            omega * f,
            alpha * f
        };
    }

    tennis_deriv<T> operator+(tennis_deriv<T> o) {
        return {
            omega + o.omega,
            alpha + o.alpha
        };
    };
};

template <class T>
struct tennis_deriv<T> compute_tennis_deriv(T t0, tennis_state<T> state) {
    (void)t0;

    return {
        state.omega,
        state.I.inverse() * (state.omega.cross() * state.I * state.omega) * -1
    };
}

void demonstrate_tennis(void) {
    auto t_end = 100.0;
    auto h = 1e-3;

    m3<double> I = {
        10, 0, 0,
        0, 5, 0,
        0, 0, 1
    };

    rk4_result<double, tennis_state<double>> state = {
        0.0,
        {
            q<double>::identity(),
            v3<double>{0.01, 1, 0.01},
            I
        }
    };

    std::cout << "t,rx,ry,rz,ox,oy,oz,omega_norm" << std::endl;

    while (state.t < t_end) {
        auto b2i = state.y.attitude.rotation_matrix();
        v3<double> r = {b2i.m01, b2i.m11, b2i.m21};
        // auto r = from_body * v3<double>{0, 1, 0};
        // std::cout << "norm?: " << r.norm() << std::endl;
        // std::cout << "norm diff?: " << abs(r.norm() - 1) << std::endl;
        // auto q = state.y.attitude;
        // std::cout << q.q0 << "," << q.q1 << "," << q.q2 << "," << q.q3 << std::endl;
        // std::cout << "q norm: " << q.norm() << std::endl;
        assert(abs(state.y.attitude.norm() - 1) < 1e-6);
        assert(abs(r.norm() - 1) < 1e-4);
        auto o = b2i * state.y.omega;
        std::cout << state.t << "," << 
            r.x << "," << r.y << "," << r.z << "," <<
            o.x << "," << o.y << "," << o.z << "," << 
            state.y.omega.norm() << std::endl;
        state = rk4_step(
            compute_tennis_deriv<double>,
            state.t,
            state.y,
            h
        );
    }
}

template <class T>
struct spinning_top_deriv;

template <class T>
struct spinning_top_state {
    q<T> attitude;
    v3<T> omega;
    T m;
    T r;
    T h;

    spinning_top_state<T> operator+(spinning_top_deriv<T> d) {
        return {
            (attitude + attitude.deriv(d.omega)).normalized(),
            omega + d.alpha,
            m,
            r,
            h
        };
    }
};

template <class T>
struct spinning_top_deriv {
    v3<T> omega;
    v3<T> alpha;

    spinning_top_deriv<T> operator*(T f) {
        return {
            omega * f,
            alpha * f
        };
    }

    spinning_top_deriv<T> operator+(spinning_top_deriv<T> f) {
        return {
            omega + f.omega,
            alpha + f.alpha
        };
    }
};

template <class T>
spinning_top_deriv<T> compute_spinning_top_deriv(T t, spinning_top_state<T> state) {
    (void)t;
    auto R = state.attitude.rotation_matrix();
    auto m = state.m;
    auto r = state.r;
    auto h = state.h;
    auto om = state.omega;

    auto sBR = v3<T>{0, 0, h};
    auto Ib = m3<T>::diag(v3<T>{0.5, 0.5, 1} * m * r * r);
    auto I = Ib + sBR.cross().transpose() * sBR.cross() * m;
    auto g = 9.81;
    auto mom = sBR.cross() * (R.transpose() * v3<T>{0, 0, -m * g});

    return {
        om,
        I.inverse() * (mom - om.cross() * I * om)
    };
}

void demonstrate_spinning_top() {
    auto foot = 0.3048;
    auto inch = foot / 12;
    auto deg = M_PI / 180;
    auto rpm = 60 / 2 / M_PI;
    rk4_result<double, spinning_top_state<double>> state = {
        0.0, 
        {
            q<double>::rotation(v3<double>{0, 1, 0}, 5 * deg),
            v3<double>{0, 0, 60 * rpm},
            0.02,
            0.5 * inch,
            0.33 * inch
        }
    };
    
    auto t_end = 60.0;
    auto h = 1e-3;

    std::cout << "t,x,y,z" << std::endl;

    while (state.t < t_end) {
        auto r = state.y.attitude.rotation_matrix() * v3<double>{0, 0, 1};
        std::cout << state.t << "," << r.x << "," << r.y << "," << r.z << std::endl;

        state = rk4_step(compute_spinning_top_deriv<double>, state.t, state.y, h);
    }
}

void test(void);

int main(void) {
    test();
    
    // demonstrate_exp();
    // demonstrate_lorenz();
    // demonstrate_tennis();
    demonstrate_spinning_top();

    return 0;
}

template <class T>
bool close(v3<T> a, v3<T> b) {
    T eps = 1e-6;
    return (a - b).norm() < eps;
}

void test(void) {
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