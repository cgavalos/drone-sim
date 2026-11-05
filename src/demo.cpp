#include <iostream>
#include <cmath>
#include <cassert>

#include "rk4.hpp"
#include "linalg.hpp"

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

int main(void) {
    // demonstrate_exp();
    // demonstrate_lorenz();
    // demonstrate_tennis();
    demonstrate_spinning_top();

    return 0;
}