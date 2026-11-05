#include <iostream>
#include <fstream>

#include "rk4.hpp"
#include "linalg.hpp"

template <class T> std::ostream &operator<<(std::ostream &os, const v3<T> &v)
{
	os << v.x << "," << v.y << "," << v.z;
	return os;
}

template <class T> std::ostream &operator<<(std::ostream &os, const q<T> &q)
{
	os << q.q0 << "," << q.q1 << "," << q.q2 << "," << q.q3;
	return os;
}

template <class T> struct sim_deriv;

template <class T> struct sim_state {
	v3<T> position;
	v3<T> velocity;
	q<T> attitude;
	v3<T> angular_velocity;

	T rudder_angle;
	T daggerboard_angle;
	T sail_angle;

	template <class S> void report_header(S &stream)
	{
		stream << "t,x,y,z,vx,vy,vz,q0,q1,q2,q3,ox,oy,oz,r,d,s\n";
	}

	template <class S> void report(S &stream, T time)
	{
		stream << time << "," << position << "," << velocity << ","
		       << attitude << "," << angular_velocity << ","
		       << v3<T>{ rudder_angle, daggerboard_angle, sail_angle }
		       << "\n";
	}

	sim_state<T> operator+(sim_deriv<T> deriv)
	{
		return { position + deriv.velocity,
			velocity + deriv.acceleration,
			(attitude + attitude.deriv(deriv.angular_velocity))
				.normalized(),
			angular_velocity + deriv.angular_acceleration,
			rudder_angle + deriv.rudder_angular_velocity,
			daggerboard_angle + deriv.daggerboard_angular_velocity,
			sail_angle + deriv.sail_angular_velocity };
	}
};

template <class T> struct sim_deriv {
	v3<T> velocity;
	v3<T> acceleration;
	v3<T> angular_velocity;
	v3<T> angular_acceleration;

	T rudder_angular_velocity;
	T daggerboard_angular_velocity;
	T sail_angular_velocity;

	sim_deriv<T> operator+(sim_deriv<T> o)
	{
		return { velocity + o.velocity, acceleration + o.acceleration,
			angular_velocity + o.angular_velocity,
			angular_acceleration + o.angular_acceleration,
			rudder_angular_velocity + o.rudder_angular_velocity,
			daggerboard_angular_velocity +
				o.daggerboard_angular_velocity,
			sail_angular_velocity + o.sail_angular_velocity };
	}

	sim_deriv<T> operator*(T f)
	{
		return { velocity * f, acceleration * f, angular_velocity * f,
			angular_acceleration * f, rudder_angular_velocity * f,
			daggerboard_angular_velocity * f,
			sail_angular_velocity * f };
	}
};

template <class T> sim_deriv<T> compute_sim_deriv(T time, sim_state<T> state)
{
	(void)time;
	(void)state;
	auto accel = v3<T>{ 0, 0, 0 };
	auto ang_accel = accel;
	auto rudder_vel = 0.0;
	auto dagger_vel = 0.0;
	auto sail_vel = 0.0;

	return { state.velocity, accel, state.angular_velocity, ang_accel,
		rudder_vel, dagger_vel, sail_vel };
}

using ST = double;

int main(void)
{
	auto filename = "sim-output.csv";

	rk4_result<ST, sim_state<ST> > state = { 0,
		{ { 0, 0, 0 }, { 0, 0, 0 }, q<ST>::identity(), { 0, 0, 0 }, 0,
			0, 0 } };

	auto t_end = 10.0;
	auto h = 1e-3;

	std::ofstream out(filename);

	state.y.report_header(out);

	while (state.t < t_end) {
		state.y.report(out, state.t);

		state = rk4_step(compute_sim_deriv<ST>, state.t, state.y, h);
	}
}