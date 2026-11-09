#include <iostream>
#include <fstream>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

#include <SDL3/SDL_opengles2.h>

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

	GLuint program;
	GLuint vbo_;
};

static bool glInit(app_state *as);
static void glRender(app_state *as);
static void glQuit(app_state *as);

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

	if (!glInit(state)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to initialize OpenGL stuff!\n");
		return SDL_APP_FAILURE;
	}

	return SDL_APP_CONTINUE;
}

// This is called over and over, possibly at the refresh rate of
// the display or some other metric that the platform dictates.
SDL_AppResult SDL_AppIterate(void *appstate)
{
	const auto as = static_cast<app_state *>(appstate);

	glRender(as);

	// std::cout << "Frame!" << SDL_GetTicks() << "\n";

	SDL_GL_SwapWindow(as->window);

	return SDL_APP_CONTINUE;
}

GLchar vertex_source[] = "attribute vec2 v2VertexPos2D;"
			 "void main() {"
			 "    gl_Position = vec4(v2VertexPos2D, 0.0, 1.0);"
			 "}";

GLchar fragment_source[] = "precision mediump float;"
			   // "vec4 fragColor;"
			   "void main() {"
			   "    gl_FragColor = vec4(1, 1, 1, 1);"
			   "}";

bool load_shader(GLuint &ui_shader, GLchar shader[], GLenum shader_type)
{
	ui_shader = glCreateShader(shader_type);
	glShaderSource(ui_shader, 1, &shader, NULL);
	glCompileShader(ui_shader);

	GLint ret;
	glGetShaderiv(ui_shader, GL_COMPILE_STATUS, &ret);

	if (ret != GL_FALSE) {
		return true;
	}

	constexpr auto log_size = 1024;
	GLchar log[log_size] = { 0 };
	int32_t len = 0;
	glGetShaderInfoLog(ui_shader, log_size, &len, log);
	SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
		"Failed to compile shader: %i, %s\n", shader_type, log);
	glDeleteShader(ui_shader);

	return false;
}

bool glInit(app_state *as)
{
	(void)as;
	glClearColor(1.0f, 0.2f, 0.3f, 1.0f);
	glCullFace(GL_BACK);
	glEnable(GL_CULL_FACE);
	glEnable(GL_DEPTH_TEST);
	glDisable(GL_STENCIL_TEST);

	GLuint vertex = 0;
	GLuint fragment = 0;

	if (!load_shader(vertex, vertex_source, GL_VERTEX_SHADER)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to compile vertex shader!\n");
		return false;
	}

	if (!load_shader(fragment, fragment_source, GL_FRAGMENT_SHADER)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to compile fragment shader!\n");
		return false;
	}

	GLuint program = glCreateProgram();

	if (!program) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to create OpenGL program!\n");
		return false;
	}

	glAttachShader(program, vertex);
	glAttachShader(program, fragment);
	glLinkProgram(program);

	GLint program_link_success = 0;
	glGetProgramiv(program, GL_LINK_STATUS, &program_link_success);

	if (program_link_success == GL_FALSE) {
		constexpr auto log_size = 1024;
		GLchar log[log_size] = { 0 };
		int32_t len = 0;
		glGetProgramInfoLog(program, log_size, &len, log);
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to link program: %s\n", log);

		return false;
	}

	glDeleteShader(vertex);
	glDeleteShader(fragment);

	as->program = program;

	GLfloat vertexData[] = { -0.5f, -0.5f, 0.5f, -0.5f, 0.0f, 0.5f };

	glGenBuffers(1, &as->vbo_);
	glBindBuffer(GL_ARRAY_BUFFER, as->vbo_);
	glBufferData(GL_ARRAY_BUFFER, sizeof(vertexData), vertexData,
		GL_STATIC_DRAW);

	glVertexAttribPointer(
		0, 2, GL_FLOAT, GL_FALSE, 2 * sizeof(GLfloat), NULL);
	glEnableVertexAttribArray(0);

	glUseProgram(as->program);

	return true;
}

void glRender(app_state *as)
{
	(void)as;
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	glDrawArrays(GL_TRIANGLES, 0, 3);
}

void glQuit(app_state *as)
{
	glDeleteBuffers(1, &as->vbo_);
	glDeleteProgram(as->program);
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
		glQuit(a);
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