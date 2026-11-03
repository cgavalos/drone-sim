#include <iostream>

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

int main(void) {
    demonstrate_lorenz();
    return 0;
}