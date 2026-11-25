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
#include "constants.hpp"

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
	int tris;
};

static bool glInit(app_state *as);
static bool glRender(app_state *as);
static void glQuit(app_state *as);

template <class T> craft_layout<T> standard_layout()
{
	craft_layout<T> layout;
	layout.chord_sail = 9 * inch;
	layout.span_sail = 4 * foot;
	layout.radial_distance_sail = 3 * inch;

	layout.chord_rudder = 3 * inch;
	layout.span_rudder = 1.25 * foot;
	layout.radial_distance_rudder = 3 * inch;

	layout.chord_daggerboard = 6 * inch;
	layout.span_daggerboard = 2.5 * foot;
	layout.radial_distance_daggerboard = 3 * inch;

	layout.length_hull = 3 * foot;
	layout.inner_diameter_hull = pvc_4in_schedule_40_inner_diameter;
	layout.outer_diameter_hull = pvc_4in_schedule_40_outer_diameter;

	layout.rear_hull_distance_root_rudder = 3 * inch;
	layout.rear_hull_distance_root_sail = 1.5 * foot;
	layout.rear_hull_distance_root_daggerboard = 1.5 * foot;
	return layout;
}

template <class T> sim_state<T> default_sim_state()
{
	sim_state<T> sim_state;

	sim_state.daggerboard_angle = 0;
	sim_state.rudder_angle = 0;
	sim_state.sail_angle = 0;

	sim_state.layout = standard_layout<T>();

	sim_state.position = Eigen::Vector3<T>{ 0, 0, 1 };
	sim_state.velocity = Eigen::Vector3<T>::Zero();

	sim_state.attitude =
		Eigen::AngleAxis<T>(0.0, Eigen::Vector3<T>::UnitX());
	sim_state.angular_velocity = Eigen::Vector3<T>::Zero();

	// T lamb = 130.0f;
	// T H = 18.0f;
	// T k = 2 * M_PI / lamb;
	// T eps = k * H / 2;
	// T g = 9.81;

	// sim_state.k = k;
	// sim_state.eps = eps;
	// sim_state.g = g;

	return sim_state;
}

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

	if (!glRender(as)) {
		return SDL_APP_FAILURE;
	}

	// std::cout << "Frame!" << SDL_GetTicks() << "\n";

	SDL_GL_SwapWindow(as->window);

	return SDL_APP_CONTINUE;
}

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

GLchar vertex_source[] =
	"uniform mat4 mvp;"
	"uniform mat4 m;"
	"attribute vec3 a_vertex;"
	"attribute vec3 a_normal;"
	"attribute vec4 a_color;"
	"varying vec4 v_color;"
	"varying vec3 v_normal;"
	"void main(void) {"
	"    v_color = a_color;"
	"    v_normal = vec3(m * vec4(a_normal, 0.0));"
	// "    vec4 tf = mvp * vec4(a_vertex, 1.0);"
	"    gl_Position = mvp * vec4(a_vertex, 1.0);"
	//"    gl_Position = tf;"
	// "    gl_Position = vec4(tf.x / tf.w, tf.y / tf.w, -tf.z, 1.0);"
	"}";

GLchar fragment_source[] =
	"precision mediump float;"
	"varying vec4 v_color;"
	"varying vec3 v_normal;"
	"void main(void) {"
	// "    gl_FragColor = v_color;"
	"    gl_FragColor = vec4(vec3(v_color) * (v_normal.z/2.0 + 0.5), v_color.w);"
	"}";

bool glInit(app_state *as)
{
	(void)as;
	glClearColor(1.0f, 0.2f, 0.3f, 1.0f);
	glCullFace(GL_BACK);
	glEnable(GL_CULL_FACE);
	glEnable(GL_DEPTH_TEST);
	glDisable(GL_STENCIL_TEST);

	glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA);
	glEnable(GL_BLEND);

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

	// std::vector<vertex_data> cylinder =
	// 	make_normal_cylinder(20, 1, 1, { 0.0f, 1.0f, 1.0f, 1.0f });

	// std::vector<vertex_data> cylinder =
	// 	make_foil(1, 1, { 0.0f, 1.0f, 1.0f, 1.0f });
	std::vector<vertex_data> cylinder =
		make_normal_cube(1, { 0.0f, 1.0f, 1.0f, 1.0f });
	as->tris = cylinder.size();
	// vertex_data v1 = { { -0.5f, 0.25f, -0.5f }, { 0, -1, 0 },
	// 	{ 1.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v2 = { { 0.5f, 0.25f, -0.5f }, { 0, -1, 0 },
	// 	{ 1.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v3 = { { 0.0f, 0.25f, 0.5f }, { 0, -1, 0 },
	// 	{ 1.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v4 = { { 0, 0.5f, 0 }, { 0, -1, 0 },
	// 	{ 0.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v5 = { { 1, 0.5f, 0 }, { 0, -1, 0 },
	// 	{ 0.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v6 = { { 0.5, 0.5f, 1 }, { 0, -1, 0 },
	// 	{ 0.0f, 1.0f, 1.0f, 1.0f } };
	// vertex_data v7 = { { -1, -0.25f, -1 }, { 0, -1, 0 },
	// 	{ 1.0f, 0.0f, 1.0f, 1.0f } };
	// vertex_data v8 = { { 0, -0.25f, -1 }, { 0, -1, 0 },
	// 	{ 1.0f, 0.0f, 1.0f, 1.0f } };
	// vertex_data v9 = { { -0.5, -0.25f, 0 }, { 0, -1, 0 },
	// 	{ 1.0f, 0.0f, 1.0f, 1.0f } };

	// vertex_data vertexData[] = { v1, v2, v3, v4, v5, v6, v7, v8, v9 };

	glGenBuffers(1, &as->vbo_);
	glBindBuffer(GL_ARRAY_BUFFER, as->vbo_);
	glBufferData(GL_ARRAY_BUFFER, cylinder.size() * sizeof(vertex_data),
		cylinder.data(), GL_STATIC_DRAW);

	glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(vertex_data),
		reinterpret_cast<void *>(offsetof(vertex_data, a_position)));
	glEnableVertexAttribArray(0);
	glVertexAttribPointer(1, 3, GL_FLOAT, GL_TRUE, sizeof(vertex_data),
		reinterpret_cast<void *>(offsetof(vertex_data, a_normal)));
	glEnableVertexAttribArray(1);
	glVertexAttribPointer(2, 4, GL_FLOAT, GL_FALSE, sizeof(vertex_data),
		reinterpret_cast<void *>(offsetof(vertex_data, a_color)));
	glEnableVertexAttribArray(2);

	glUseProgram(as->program);

	return true;
}

Eigen::Matrix4f trans(Eigen::Vector3f d)
{
	Eigen::Matrix4f trans;
	trans << 1, 0, 0, d.x(), //
		0, 1, 0, d.y(), //
		0, 0, 1, d.z(), //
		0, 0, 0, 1;
	return trans;
}

Eigen::Matrix4f rot(float ang, Eigen::Vector3f axis)
{
	Eigen::Matrix3f mat = Eigen::AngleAxisf(ang, axis).matrix();
	Eigen::Matrix4f ret;
	ret << mat(0, 0), mat(0, 1), mat(0, 2), 0, //
		mat(1, 0), mat(1, 1), mat(1, 2), 0, //
		mat(2, 0), mat(2, 1), mat(2, 2), 0, //
		0, 0, 0, 1;
	return ret;
}

bool glRender(app_state *as)
{
	(void)as;
	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	auto w = 640;
	auto h = 480;

	if (!SDL_GetWindowSize(as->window, &w, &h)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to get window size!: %s\n", SDL_GetError());
		return false;
	}

	// const auto deriv = compute_sim_deriv(1.234f, as->state);
	// (void)deriv;

	auto t = SDL_GetTicks() / 1000.0f;
	auto v = 0.0f;
	auto o = 1.0f;
	Eigen::Vector3f camera_position{ 0, -v * t - 2, 0 };
	// std::cout << camera_position << "\n";

	auto aspect_ratio = static_cast<float>(w) / h;

	Eigen::Matrix4f camera_to_projection;
	camera_to_projection << 1, 0, 0, 0, //
		0, 0, 1, 0, //
		0, 1, 0, 0, //
		0, 0, 0, 1;
	Eigen::Matrix4f projection_to_clip =
		simple_perspective(0.01, 100.0, 90.0, aspect_ratio);
	// Screen?/Clip? <- Camera
	Eigen::Matrix4f projection = projection_to_clip * camera_to_projection;
	// Camera <- World
	Eigen::Matrix4f view =
		look_at({ 0, 1, 0 }, camera_position, Eigen::Vector3f::UnitZ());
	// World <- Local
	Eigen::Matrix4f model =
		rot(t * o, Eigen::Vector3f{ 1, 2, 3 }.normalized());
	Eigen::Matrix4f mvp = projection * view * model;

	auto loc = glGetUniformLocation(as->program, "mvp");
	glUniformMatrix4fv(loc, 1, GL_FALSE, mvp.data());
	auto locm = glGetUniformLocation(as->program, "m");
	glUniformMatrix4fv(locm, 1, GL_FALSE, model.data());

	glDrawArrays(GL_TRIANGLES, 0, as->tris);

	return true;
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