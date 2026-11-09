#include <iostream>
#include <fstream>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>
#include <SDL3/SDL_opengl.h>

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
	SDL_GLContext ctx;

	Uint64 start_ticks;
	Uint64 last_frame_ticks;
	std::vector<Eigen::Vector3f> cylinder, foil;
	std::vector<SDL_FPoint> cylinder_transformed, foil_transformed;
	std::vector<SDL_FPoint> wave_points;

	std::vector<diff_area<SNT> > hull_body_points;
	SNT sim_time;
	sim_state<SNT> state;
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

	const auto app_name = "Drone Simulator";

	if (!SDL_SetAppMetadata(
		    app_name, "0.0.1", "com.cgavalos.drone-simulator")) {
		return SDL_APP_FAILURE;
	}

	if (!SDL_Init(SDL_INIT_VIDEO)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to initialize SDL: %s\n", SDL_GetError());
		return SDL_APP_FAILURE;
	}

	if (!SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 2)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL major version: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	if (!SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 0)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL major version: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	if (!SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL double buffer: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	if (!SDL_GL_SetAttribute(SDL_GL_DEPTH_SIZE, 24)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL depth buffer size: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	const auto state = new app_state;

	constexpr auto default_width = 1024;
	constexpr auto default_height = 768;

	state->window = SDL_CreateWindow(app_name, default_width,
		default_height, SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE);

	if (!state->window) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to create SDL window: %s\n", SDL_GetError());
		return SDL_APP_FAILURE;
	}

	state->ctx = SDL_GL_CreateContext(state->window);

	if (!state->ctx) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to create OpenGL context: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	SDL_GL_SetSwapInterval(-1); // adaptive

	state->start_ticks = SDL_GetTicks();

	state->foil = make_foil(8);
	state->cylinder = make_cylinder(10);

	state->sim_time = 0.0f;
	state->h = 1e-3;

	state->state = default_sim_state<SNT>();

	state->state.hull_body_points = &state->hull_body_points;

	gen_hull_body_points(state->hull_body_points, state->state.layout);

	*appstate = state;

	return SDL_APP_CONTINUE;
}

// This is called over and over, possibly at the refresh rate of
// the display or some other metric that the platform dictates.
SDL_AppResult SDL_AppIterate(void *appstate)
{
	const auto as = static_cast<app_state *>(appstate);

	glClearColor(1.0f, 0.2f, 0.3f, 1.0f);
	glCullFace(GL_BACK);
	glEnable(GL_CULL_FACE);
	glEnable(GL_DEPTH_TEST);

	glClear(GL_COLOR_BUFFER_BIT);

	std::cout << "Frame!" << SDL_GetTicks() << "\n";

	SDL_GL_SwapWindow(as->window);

	return SDL_APP_CONTINUE;
}

// This will be called whenever an SDL event arrives. Your app should not call
// SDL_PollEvent, SDL_PumpEvent, etc, as SDL will manage all this for you.
// Return values are the same as from SDL_AppIterate(), so you can terminate
// in response to SDL_EVENT_QUIT, etc.
SDL_AppResult SDL_AppEvent(void *appstate, SDL_Event *event)
{
	const auto a = static_cast<app_state *>(appstate);

	switch (event->type) {
	case SDL_EVENT_QUIT:
		SDL_GL_DestroyContext(a->ctx);
		SDL_DestroyWindow(a->window);
		SDL_Quit();
		return SDL_APP_SUCCESS;
	default:
		break;
	}

	return SDL_APP_CONTINUE;
}

void SDL_AppQuit(void *appstate, SDL_AppResult result)
{
	(void)result;
	delete static_cast<app_state *>(appstate);
}