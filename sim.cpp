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
    auto k4 = f(t0 + h, y0 + h * k3);

    return {
        t0 + h,
        y0 + (h/6) * (k1 + 2 * k2 + 2 * k3 + k4)
    };
}

template <class T, class F>
F exp_deriv(T t, F f) {
    (void)t;
    return f;
}

int main(void) {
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
    return 0;
}