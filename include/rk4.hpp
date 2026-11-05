#ifndef RK4_HPP__
#define RK4_HPP__

template <class T, class Y>
struct rk4_result {
    T t;
    Y y;
};

// Requires:
// derivative function: state -> deriv
// operators: deriv + deriv, deriv * time, state + deriv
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

#endif