#include <iostream>
#include <fstream>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "rk4.hpp"

Eigen::Quaternionf quaternion_derivative(
	Eigen::Quaternionf quat, Eigen::Vector3f omega)
{
	float two = 2;
	float p = omega.x();
	float q = omega.y();
	float r = omega.z();
	float q0 = quat.w();
	float q1 = quat.x();
	float q2 = quat.y();
	float q3 = quat.z();

	return {
		(0 - p * q1 - q * q2 - r * q3) / two,
		(p * q0 + 0 + r * q2 - q * q3) / two,
		(q * q0 - r * q1 + 0 + p * q3) / two,
		(r * q0 + q * q1 - p * q2 + 0) / two,
	};
}

struct sim_deriv {
	Eigen::Vector3f velocity;
	Eigen::Vector3f acceleration;
	Eigen::Vector3f angular_velocity;
	Eigen::Vector3f angular_acceleration;

	float rudder_angular_velocity;
	float daggerboard_angular_velocity;
	float sail_angular_velocity;

	sim_deriv operator+(sim_deriv o);
	sim_deriv operator*(float f);
};

struct sim_state {
	Eigen::Vector3f position;
	Eigen::Vector3f velocity;
	Eigen::Quaternionf attitude;
	Eigen::Vector3f angular_velocity;

	float rudder_angle;
	float daggerboard_angle;
	float sail_angle;

	sim_state operator+(sim_deriv deriv);
};

sim_state sim_state::operator+(sim_deriv deriv)
{
	auto qd = quaternion_derivative(attitude, deriv.angular_velocity);
	Eigen::Quaternionf new_attitude(attitude.w() + qd.w(),
		attitude.x() + qd.x(), attitude.y() + qd.y(),
		attitude.z() + qd.z());
	return { position + deriv.velocity, velocity + deriv.acceleration,
		new_attitude.normalized(),
		angular_velocity + deriv.angular_acceleration,
		rudder_angle + deriv.rudder_angular_velocity,
		daggerboard_angle + deriv.daggerboard_angular_velocity,
		sail_angle + deriv.sail_angular_velocity };
}

sim_deriv sim_deriv::operator+(sim_deriv o)
{
	return { velocity + o.velocity, acceleration + o.acceleration,
		angular_velocity + o.angular_velocity,
		angular_acceleration + o.angular_acceleration,
		rudder_angular_velocity + o.rudder_angular_velocity,
		daggerboard_angular_velocity + o.daggerboard_angular_velocity,
		sail_angular_velocity + o.sail_angular_velocity };
}

sim_deriv sim_deriv::operator*(float f)
{
	return { velocity * f, acceleration * f, angular_velocity * f,
		angular_acceleration * f, rudder_angular_velocity * f,
		daggerboard_angular_velocity * f, sail_angular_velocity * f };
}

sim_deriv compute_sim_deriv(float time, sim_state state)
{
	(void)time;
	(void)state;
	auto accel = Eigen::Vector3f{ 0, 0, 0 };
	auto ang_accel = accel;
	auto rudder_vel = 0.0f;
	auto dagger_vel = 0.0f;
	auto sail_vel = 0.0f;

	return { state.velocity, accel, state.angular_velocity, ang_accel,
		rudder_vel, dagger_vel, sail_vel };
}

using ST = float;

struct app_state {
	SDL_Window *window;
	SDL_Renderer *renderer;
	Uint64 start_ticks;
};

// This will be called once before anything else. argc/argv work
// like they always do. If this returns SDL_APP_CONTINUE, the app runs.
// If it returns SDL_APP_FAILURE, the app calls SDL_AppQuit and terminates
// with an exit code that reports an error to the platform. If it returns
// SDL_APP_SUCCESS, the app calls SDL_AppQuit and terminates with an exit
// code that reports success to the platform. This function should not go
// into an infinite mainloop; it should do any one-time startup it requires
// and then return.
// If you want to, you can assign a pointer to *appstate, and this pointer
// will be made available to you in later functions calls in their appstate
// parameter. This allows you to avoid global variables, but is totally
// optional. If you don't set this, the pointer will be NULL in later
// function calls.
SDL_AppResult SDL_AppInit(void **appstate, int argc, char **argv)
{
	(void)argc;
	(void)argv;

	if (!SDL_SetAppMetadata("Drone Simulator", "0.0.1",
		    "com.cgavalos.drone-simulator")) {
		return SDL_APP_FAILURE;
	}

	app_state state;

	if (!SDL_CreateWindowAndRenderer("Drone Simulator", 640, 480,
		    SDL_WINDOW_RESIZABLE, &state.window, &state.renderer)) {
		return SDL_APP_FAILURE;
	}

	SDL_SetRenderVSync(state.renderer, 1);
	SDL_SetWindowRelativeMouseMode(state.window, false);
	SDL_SetWindowMouseGrab(state.window, false);

	state.start_ticks = SDL_GetTicks();

	app_state *out = new app_state;
	*out = state;
	*appstate = out;

	return SDL_APP_CONTINUE;
}

Eigen::Transform<float, 3, Eigen::Projective> perspective(
	float n, float f, float l, float r, float t, float b)
{
	Eigen::Matrix4f mat;
	mat << 2 * n / (r - l), 0, (r + l) / (r - l), 0, //
	      0, 2 * n / (t - b), (t + b) / (t - b), 0, // 
		  0, 0, -(f + n) / (f - n), -2 * f * n / (f - n), //
		  0, 0, -1, 0;
	Eigen::Transform<float, 3, Eigen::Projective> ret(mat.transpose());
	return ret;
}

void print(Eigen::Vector4f v) {
	v = v / v.w();
	std::cout << v.x() << "," << v.y() << "," << v.z() << "," << v.w() << std::endl;
}

// This is called over and over, possibly at the refresh rate of
// the display or some other metric that the platform dictates.
SDL_AppResult SDL_AppIterate(void *appstate)
{
	app_state *as = static_cast<app_state *>(appstate);

	Eigen::Vector3f p1{ 1, -1, -1 }, p2{ 1, 1, -1 }, p3{ -1, 1, -1 },
		p4{ -1, -1, -1 }, p5{ 1, -1, 1 }, p6{ 1, 1, 1 }, p7{ -1, 1, 1 },
		p8{ -1, -1, 1 };

	std::vector<Eigen::Vector3f> cube_points{ p1, p2, p3, p4, p1, p4, p8, p5, p1,
		p5, p6, p2, p6, p7, p3, p7, p8 };

	Eigen::Vector3f camera_position;
	camera_position << 0, -5, 0;

	int w = 640;
	int h = 480;
	SDL_GetWindowSize(as->window, &w, &h);

	float t = (SDL_GetTicks() - as->start_ticks) / 1000.0;
	float omega = 0.5;
	float angle = omega * t;

	auto camera_attitude = Eigen::AngleAxisf(0, Eigen::Vector3f::UnitZ());

	Eigen::Transform<float, 3, Eigen::Affine> translation(
		Eigen::Translation3f(-camera_position));

	auto aspect_ratio = (float)w / (float)h;

	Eigen::Transform<float, 3, Eigen::Projective> projection = 
		perspective(0.01, 100, -1, 1, 1/aspect_ratio, -1/aspect_ratio);

	Eigen::Transform<float, 3, Eigen::Isometry> attitude(camera_attitude);

	Eigen::Transform<float, 3, Eigen::Affine> to_screen(
		Eigen::Translation3f(Eigen::Vector3f(w/2, h/2, 0)) * 
		Eigen::Scaling(Eigen::Vector3f(w/2, -h/2, 1))
	);

	Eigen::Transform<float, 3, Eigen::Isometry> flip;
	Eigen::Matrix4f flip_mat;
	flip_mat << 1, 0, 0, 0,
				0, 0, 1, 0,
				0, -1, 0, 0,
				0, 0, 0, 1;
	flip = flip_mat;

	Eigen::Transform<float, 3, Eigen::Isometry> cube_rotation(
		Eigen::AngleAxisf(angle, Eigen::Vector3f(1, 2, 3).normalized()));

	auto world_to_screen = to_screen * projection * flip * attitude * 
		translation;

	std::vector<SDL_FPoint> points;

	// Draw cube
	for (auto p : cube_points) {
		auto p2 = Eigen::Vector4f(p.x(), p.y(), p.z(), 1);
		Eigen::Vector4f transformed = (world_to_screen * cube_rotation).matrix() * p2;
		transformed /= transformed.w();
		// print(transformed);
		points.push_back({ transformed.x(), transformed.y() });
	}

	// std::cout << points.size() << std::endl;

	// points.clear();
	// points.push_back({0, 0});
	// points.push_back({293.336,259.998});
	// points.push_back({280.004,210.003});
	// points.push_back({(float)w, (float)h});

	// p(projection * Eigen::Vector4f(1, 0, -1, 1));
	// p(projection * Eigen::Vector4f(1, 0, -5, 1));
	// p(projection * Eigen::Vector4f(1, 0, -25, 1));

	SDL_SetRenderDrawColor(as->renderer, 0, 0, 0, 0);
	SDL_RenderClear(as->renderer);
	SDL_SetRenderDrawColor(as->renderer, 167, 255, 178, 255);
	SDL_RenderLines(as->renderer, points.data(), points.size());
	SDL_RenderPresent(as->renderer);

	return SDL_APP_CONTINUE;
}

// This will be called whenever an SDL event arrives. Your app should not call
// SDL_PollEvent, SDL_PumpEvent, etc, as SDL will manage all this for you.
// Return values are the same as from SDL_AppIterate(), so you can terminate
// in response to SDL_EVENT_QUIT, etc.
SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
	(void)appstate;

	switch (event->type) {
	case SDL_EVENT_QUIT:
		return SDL_APP_SUCCESS;
	}

	return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{
	(void)result;
	delete static_cast<app_state *>(appstate);
}

/*int main(void)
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
}*/