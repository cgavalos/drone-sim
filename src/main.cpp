#include <iostream>
#include <fstream>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "rk4.hpp"
#include "stokes.hpp"
#include "main.hpp"
#include "models.hpp"
#include "render.hpp"

// Simulation numeric type
using SNT = float;

struct app_state {
	SDL_Window *window;
	SDL_Renderer *renderer;
	Uint64 start_ticks;
	Uint64 last_frame_ticks;
	std::vector<Eigen::Vector3f> cylinder, foil;
	std::vector<SDL_FPoint> cylinder_transformed, foil_transformed;
	std::vector<SDL_FPoint> wave_points;

	std::vector<diff_area<SNT> > hull_body_points;
	SNT sim_time;
	sim_state<SNT> sim_state;
	SNT h;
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

	const auto state = new app_state;

	if (!SDL_CreateWindowAndRenderer("Drone Simulator", 640, 480,
		    SDL_WINDOW_RESIZABLE, &state->window, &state->renderer)) {
		return SDL_APP_FAILURE;
	}

	SDL_SetRenderVSync(state->renderer, 1);
	SDL_SetWindowRelativeMouseMode(state->window, false);
	SDL_SetWindowMouseGrab(state->window, false);

	state->start_ticks = SDL_GetTicks();

	state->foil = make_foil(8);
	state->cylinder = make_cylinder(10);

	state->sim_time = 0.0f;
	state->h = 1e-3;

	state->sim_state = default_sim_state<SNT>();

	state->sim_state.hull_body_points = &state->hull_body_points;

	gen_hull_body_points(state->hull_body_points, state->sim_state.layout);

	// exit(EXIT_SUCCESS);

	*appstate = state;

	return SDL_APP_CONTINUE;
}

// This is called over and over, possibly at the refresh rate of
// the display or some other metric that the platform dictates.
SDL_AppResult SDL_AppIterate(void *appstate)
{
	auto as = static_cast<app_state *>(appstate);

	const Uint64 our_ticks = SDL_GetTicks();

	// Eigen::Vector3f camera_position{0, -2, 2};
	Eigen::Vector3f camera_position{ 0, -18, 18 };

	int w = 640;
	int h = 480;
	SDL_GetWindowSize(as->window, &w, &h);

	auto camera_attitude = Eigen::AngleAxisf(0, Eigen::Vector3f::UnitZ());

	Eigen::Transform<float, 3, Eigen::Affine> translation(
		Eigen::Translation3f(-camera_position));

	auto aspect_ratio = static_cast<float>(w) / static_cast<float>(h);

	auto projection = perspective(
		0.01, 100, -1, 1, 1 / aspect_ratio, -1 / aspect_ratio);

	Eigen::Transform<float, 3, Eigen::Isometry> attitude(camera_attitude);

	Eigen::Transform<float, 3, Eigen::Affine> to_screen(
		Eigen::Translation3f(Eigen::Vector3f(w / 2, h / 2, 0)) *
		Eigen::Scaling(Eigen::Vector3f(w / 2, -h / 2, 1)));

	Eigen::Transform<float, 3, Eigen::Isometry> flip;
	Eigen::Matrix4f flip_mat;
	// camera to projection axes
	flip_mat << 1, 0, 0, 0, //
		0, 0, 1, 0, //
		0, -1, 0, 0, //
		0, 0, 0, 1;
	flip = flip_mat;

	// auto camera_transform = look_at({0, 0, 0}, {0, -10, 10}, {0, 0, 1});
	auto camera_transform =
		look_at({ 0, 0, 0 }, camera_position, { 0, 0, 1 });
	// std::cout << "ours" << std::endl;
	// std::cout << camera_transform << std::endl;
	// std::cout << "good" << std::endl;
	// std::cout << translation.matrix() << std::endl;
	auto world_to_screen = to_screen * projection * flip * camera_transform;

	SDL_SetRenderDrawColor(as->renderer, 0, 0, 0, 0);
	SDL_RenderClear(as->renderer);

	color tank_green{ 167, 255, 178, 255 };

	auto layout = standard_layout<SNT>();

	float t = (our_ticks - as->start_ticks) / 1000.0;

	while (as->sim_time < t) {
		auto res = rk4_step(compute_sim_deriv<SNT>, as->sim_time,
			as->sim_state, as->h);
		as->sim_time = res.t;
		as->sim_state = res.y;
		as->sim_state.attitude.normalize();
		// std::cout << "Stepped! " << as->sim_time << "\n";
	}

	// std::cout << "Done for this frame!" << std::endl;

	Eigen::Vector3f rear_hull_position = as->sim_state.rear_of_craft();

	Eigen::Matrix4f hull_to_world =
		(Eigen::Translation3f(rear_hull_position) *
			as->sim_state.attitude)
			.matrix();

	draw_craft(as->renderer, as->foil, as->foil_transformed, as->cylinder,
		as->cylinder_transformed, world_to_screen, layout,
		hull_to_world, tank_green, tank_green, tank_green, tank_green);

	SDL_SetRenderDrawColor(as->renderer, 255, 255, 255, 255);

	auto ticks_since_last_frame = our_ticks - as->last_frame_ticks;
	char fps[16] = { 0 };
	sprintf(fps, "%.2f FPS", 1.0f / (ticks_since_last_frame * 1e-3f));

	char pos[64] = { 0 };

	auto p = as->sim_state.position;
	sprintf(pos, "Pos: <%.2f, %.2f, %.2f>", p.x(), p.y(), p.z());

	char up[64] = { 0 };
	auto upv = as->sim_state.attitude * Eigen::Vector3f::UnitZ();
	sprintf(up, "Up vector: <%.2f, %.2f, %.2f>", upv.x(), upv.y(), upv.z());

	SDL_RenderDebugText(as->renderer, 10, 10, fps);
	SDL_RenderDebugText(as->renderer, 10, 25, pos);
	SDL_RenderDebugText(as->renderer, 10, 40, up);

	SDL_SetRenderDrawColor(as->renderer, 0, 0, 255, 255);

	auto n = 100;
	auto dx = 130.0f;
	auto dy = 20.0f;

	as->wave_points.resize(n * n);

	for (int x = 0; x < n; x++) {
		for (int y = 0; y < n; y++) {
			int i = x * n + y;
			float xp = x * dx / n - dx / 2;
			float yp = y * dy / n - dy / 2;
			Eigen::Vector2f wave_position{ xp, 0 };
			auto res = fifth_order_stokes_deep_water(wave_position,
				as->sim_state.k, as->sim_state.eps,
				as->sim_state.g);
			Eigen::Vector4f sp = world_to_screen *
				Eigen::Vector4f{ xp, yp, res.height, 1 };
			as->wave_points[i] = { sp.x() / sp.w(),
				sp.y() / sp.w() };
		}
	}

	SDL_RenderPoints(
		as->renderer, as->wave_points.data(), as->wave_points.size());

	SDL_RenderPresent(as->renderer);

	as->last_frame_ticks = our_ticks;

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