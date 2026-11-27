#include <iostream>
#include <fstream>
#include <optional>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

#include <SDL3/SDL_opengles2.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "rk4.hpp"
#include "stokes.hpp"
#include "main.hpp"

static_assert(std::is_same_v<float, GLfloat>);
#include "models.hpp"
#include "constants.hpp"

// Simulation numeric type
using SNT = float;

struct app_state {
	SDL_Window *window;
	SDL_GLContext ctx;

	Uint64 start_ticks;
	Uint64 last_frame_ticks;

	SNT sim_time;
	sim_state<SNT> state;
	SNT h;

	GLuint program;
	GLuint vbo_;

	naca0012<SNT> foil;

	int hull_offset;
	int hull_indices;

	int sail_offset;
	int sail_indices;

	int rudder_offset;
	int rudder_indices;

	int daggerboard_offset;
	int daggerboard_indices;

	int ballast_offset;
	int ballast_indices;

	int water_offset;
	int water_indices;

	int canard_offset;
	int canard_indices;

	float wave_ramp_up_time;
	float desired_wave_height;
};

static bool glInit(app_state *as);
static bool glRender(app_state *as);
static void glQuit(app_state *as);

template <class T>
std::optional<craft_layout<T> > standard_layout(T sail_infill_fraction,
	T rudder_daggerboard_infill_fraction,
	T approximate_draft_to_diameter_ratio)
{
	const T pi = M_PI;

	craft_layout<T> layout;
	layout.length_hull = 3 * foot;
	layout.inner_diameter_hull = pvc_4in_schedule_40_inner_diameter;
	layout.outer_diameter_hull = pvc_4in_schedule_40_outer_diameter;
	layout.density_hull_wall = pvc_density;

	layout.density_hull_innards = 0;

	const T aspect_ratio = 5;
	layout.span_sail = 2 * foot;
	layout.chord_sail = layout.span_sail / aspect_ratio;
	layout.radial_distance_sail = 3 * inch;

	layout.span_rudder = 1 * foot;
	layout.chord_rudder = layout.span_rudder / aspect_ratio;
	layout.radial_distance_rudder = 3 * inch;

	layout.span_daggerboard = 1.5 * foot;
	layout.chord_daggerboard = layout.span_daggerboard / aspect_ratio;
	layout.radial_distance_daggerboard = 3 * inch;

	layout.span_canard = 0.75 * foot;
	layout.chord_canard = layout.span_rudder / aspect_ratio;
	layout.radial_distance_canard = 3 * inch;

	layout.rear_hull_distance_root_rudder = 3 * inch;
	layout.rear_hull_distance_root_sail = 1.5 * foot;
	layout.rear_hull_distance_root_daggerboard = 1.5 * foot;
	layout.rear_hull_distance_root_canard = layout.length_hull - 3 * inch;

	layout.density_sail = pla_density_average * sail_infill_fraction;
	layout.density_daggerboard = layout.density_rudder =
		layout.density_canard = pla_density_average *
		rudder_daggerboard_infill_fraction;

	const std::vector<Eigen::Vector2d> foil_profile = foil_section();
	const symmetric_foil_mat_props<T> sail_props =
		compute_foil_mat_props(foil_profile, layout.chord_sail,
			layout.span_sail, layout.density_sail);
	const symmetric_foil_mat_props<T> rudder_props =
		compute_foil_mat_props(foil_profile, layout.chord_rudder,
			layout.span_rudder, layout.density_rudder);
	const symmetric_foil_mat_props<T> daggerboard_props =
		compute_foil_mat_props(foil_profile, layout.chord_daggerboard,
			layout.span_daggerboard, layout.density_daggerboard);
	const symmetric_foil_mat_props<T> canard_props =
		compute_foil_mat_props(foil_profile, layout.chord_canard,
			layout.span_canard, layout.density_canard);

	// calculate buoyant force
	const T draft_height = approximate_draft_to_diameter_ratio *
		layout.outer_diameter_hull;
	// 0 depth = D/2 draft
	// pos depth = more draft
	// neg depth = less draft
	const T depth = draft_height - layout.outer_diameter_hull / 2;
	const T volume_draft = non_unit_cylinder_plane_clip(depth,
		layout.outer_diameter_hull, layout.length_hull, T(M_PI_2),
		cylinder_plane_clip_eps<T>())
				       .volume;
	const T buoyant_force = density_seawater_18c *
		gravitational_acceleration *
		(volume_draft + rudder_props.mass / layout.density_rudder +
			daggerboard_props.mass / layout.density_daggerboard +
			canard_props.mass / layout.density_canard);

	// calculate weight
	const T hull_mass =
		volume_hollow_cylinder(layout.inner_diameter_hull / 2,
			layout.outer_diameter_hull / 2, layout.length_hull) *
		layout.density_hull_wall;
	const T innard_mass = volume_hollow_cylinder(T(0),
				      layout.inner_diameter_hull / 2,
				      layout.length_hull) *
		layout.density_hull_innards;
	const T total_mass = hull_mass + innard_mass + sail_props.mass +
		rudder_props.mass + daggerboard_props.mass + canard_props.mass;
	const T weight = gravitational_acceleration * total_mass;

	// weight should be less than buoyant force
	if (weight >= buoyant_force) {
		std::cerr << "Weighs " << weight << "N but only has "
			  << buoyant_force << "N buoyancy to work with!\n";
		return std::nullopt;
	}

	// add remaining weight with ballast
	layout.density_ballast = lead_density;

	const T ballast_weight = buoyant_force - weight;
	// W = rho g V
	// V = W / rho / g
	const T ballast_volume = ballast_weight /
		(layout.density_ballast - density_seawater_18c) /
		gravitational_acceleration;
	// V = 4/3 pi r^3
	// r = cbrt(V/(4/3 pi))
	const T ballast_radius = std::cbrt(ballast_volume / (4.0 / 3.0) / pi);

	layout.diameter_ballast = ballast_radius * 2;

	return layout;
}

template <class T>
sim_state<T> default_sim_state(T start_time, naca0012<T> &foil)
{
	using v3 = Eigen::Vector3<T>;
	const T pi = M_PI;
	sim_state<T> state;

	const auto prospective_layout = standard_layout<T>(0.25f, 0.55f, 0.5f);

	if (!prospective_layout.has_value()) {
		std::cerr
			<< "Craft weighs too much! Adjust layout to allow for requested draft!\n";
		exit(EXIT_FAILURE);
	}

	state.layout = prospective_layout.value();

	state.wave_period = 4.5f;
	state.wavelength = average_sea_wavelength;
	// TODO: At 18m this thing catches about three seconds of air!
	// The pitch bobbing is far too bouncy. It needs dampening!
	state.wave_height = 0; // Max 18m
	state.wave_direction = 0;

	state.g = gravitational_acceleration;

	state.dynamic_viscosity_air = dynamic_viscosity_air_18c;
	state.density_air = density_air_18c;

	state.dynamic_viscosity_seawater = dynamic_viscosity_seawater_18c;
	state.density_seawater = density_seawater_18c;

	state.wind_direction = 0;
	state.wind_speed = 0;

	state.water_current_direction = 0; // state.wave_direction;
	state.water_current_speed = 0; // wstate.mean_fluid_speed;

	state.attitude = Eigen::Quaternion<T>::Identity();
	state.angular_velocity = v3::Zero();

	// Positive rudder deflection should turn the craft right
	state.rudder_angle = 10 * deg;
	state.daggerboard_angle = 0;
	state.sail_angle = 0;

	const water_state<T> wstate = compute_water_state(start_time,
		state.position, 0.0f, 0.0f, state.wave_direction,
		state.wave_height, state.wavelength, state.wave_period,
		state.g);

	state.position = Eigen::Vector3f{ state.position.x(),
		state.position.y(), wstate.height + state.s_COM_R_C().z() };

	const T ballast_weight = 4.0 / 3.0 * pi *
		std::pow(state.layout.diameter_ballast, 3) / 8 *
		state.layout.density_ballast;
	std::cout
		<< "Ballast diameter: " << state.layout.diameter_ballast / inch
		<< "in\n";
	std::cout << "Ballast weight: " << ballast_weight / lb << "lb\n";

	state.hull_body_points = nullptr;

	state.foil = &foil;

	// Start dunked:
	// state.position = v3::UnitZ() * -state.layout.outer_diameter_hull/2;
	state.velocity = v3::UnitY() * 0.0f;

	return state;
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

	if (!SDL_GL_SetAttribute(SDL_GL_MULTISAMPLEBUFFERS, 1)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL multi sample buffers: %s\n",
			SDL_GetError());
		return SDL_APP_FAILURE;
	}

	if (!SDL_GL_SetAttribute(SDL_GL_MULTISAMPLESAMPLES, 16)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to set OpenGL multi sample samples: %s\n",
			SDL_GetError());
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

	state->sim_time = 0.0f;
	state->h = 1e-3;

	state->state = default_sim_state<SNT>(state->sim_time, state->foil);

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

static_assert(std::is_same_v<char, GLchar>);
#include "vertex.hpp"

GLchar fragment_source[] =
	"precision mediump float;"
	"varying vec4 v_color;"
	"varying vec3 v_normal;"
	"void main(void) {"
	"    gl_FragColor = vec4(vec3(v_color) * (v_normal.z/2.0 + 0.5), v_color.w);"
	"}";

void add_all(
	std::vector<vertex_data> &dest, std::vector<vertex_data> const &source)
{
	for (const auto &x : source) {
		dest.push_back(x);
	}
}

bool glInit(app_state *as)
{
	(void)as;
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

	const auto &L = as->state.layout;

	using v4 = Eigen::Vector4f;
	v4 alabaster_grey = v4{ 0xDC, 0xDC, 0xDD, 0xFF } / 0xFF;
	v4 pale_slate = v4{ 0xC5, 0xC3, 0xC6, 0xFF } / 0xFF;
	v4 iron_grey = v4{ 0x46, 0x49, 0x4C, 0xFF } / 0xFF;
	v4 blue_slate = v4{ 0x4C, 0x5C, 0x68, 0xFF } / 0xFF;
	v4 pacific_cyan = v4{ 0x19, 0x85, 0xA1, 128 } / 0xFF;
	v4 sunset = v4{ 255, 204, 51, 255 } / 255;
	v4 sky_blue = v4{ 0xb7, 0xda, 0xee, 0xff } / 0xff;

	glClearColor(sky_blue.x(), sky_blue.y(), sky_blue.z(), sky_blue.w());

	std::vector<vertex_data> hull = make_normal_cylinder(
		20, L.outer_diameter_hull, L.length_hull, alabaster_grey);
	std::vector<vertex_data> sail =
		make_foil(L.chord_sail, L.span_sail, pale_slate);
	std::vector<vertex_data> rudder =
		make_foil(L.chord_rudder, L.span_rudder, blue_slate);
	std::vector<vertex_data> daggerboard =
		make_foil(L.chord_daggerboard, L.span_daggerboard, blue_slate);
	std::vector<vertex_data> canard =
		make_foil(L.chord_canard, L.span_canard, blue_slate);
	std::vector<vertex_data> ballast =
		make_normal_cube(L.diameter_ballast, iron_grey);
	std::vector<vertex_data> water = make_plane(10, pacific_cyan);

	std::vector<vertex_data> total;

	as->hull_offset = total.size();
	as->hull_indices = hull.size();
	add_all(total, hull);

	as->sail_offset = total.size();
	as->sail_indices = sail.size();
	add_all(total, sail);

	as->rudder_offset = total.size();
	as->rudder_indices = rudder.size();
	add_all(total, rudder);

	as->daggerboard_offset = total.size();
	as->daggerboard_indices = daggerboard.size();
	add_all(total, daggerboard);

	as->ballast_offset = total.size();
	as->ballast_indices = ballast.size();
	add_all(total, ballast);

	as->water_offset = total.size();
	as->water_indices = water.size();
	add_all(total, water);

	as->canard_offset = total.size();
	as->canard_indices = canard.size();
	add_all(total, canard);

	glGenBuffers(1, &as->vbo_);
	glBindBuffer(GL_ARRAY_BUFFER, as->vbo_);
	glBufferData(GL_ARRAY_BUFFER, total.size() * sizeof(vertex_data),
		total.data(), GL_STATIC_DRAW);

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

Eigen::Matrix4f scale(Eigen::Vector3f s)
{
	Eigen::Matrix4f trans;
	trans << s.x(), 0, 0, 0, //
		0, s.y(), 0, 0, //
		0, 0, s.z(), 0, //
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

Eigen::Matrix4f enlarge(Eigen::Matrix3f rot)
{
	Eigen::Matrix4f ret = Eigen::Matrix4f::Identity();
	ret.block(0, 0, 3, 3) = rot;
	return ret;
}

void log_v3(const char *name, Eigen::Vector3f v)
{
	SDL_LogInfo(SDL_LOG_CATEGORY_APPLICATION, "%s: %f, %f, %f\n", name,
		v.x(), v.y(), v.z());
}

Eigen::Vector4f to4(Eigen::Vector3f v)
{
	return { v.x(), v.y(), v.z(), 1 };
}

Eigen::Vector3f to3(Eigen::Vector4f v)
{
	return { v.x(), v.y(), v.z() };
}

Eigen::Matrix4f perspective(float n, float f, float w, float h)
{
	Eigen::Matrix4f mat;
	mat << 2 * n / w, 0, 0, 0, //
		0, 2 * n / h, 0, 0, //
		0, 0, (f + n) / (f - n), -2 * f * n / (f - n), //
		0, 0, 1, 0;
	return mat;
}

Eigen::Matrix4f simple_perspective(
	float near, float far, float vfov, float aspect_ratio)
{
	float tanv = std::tan(vfov * (M_PI / 180) / 2);
	float h = 2 * near * tanv;
	float w = 2 * near * aspect_ratio * tanv;

	return perspective(near, far, w, h);
}

Eigen::Matrix4f look_at(
	Eigen::Vector3f at, Eigen::Vector3f from, Eigen::Vector3f up)
{
	auto f = (at - from).normalized();
	auto r = f.cross(up).normalized();
	auto u = r.cross(f).normalized();

	Eigen::Matrix4f camera_to_world;
	camera_to_world << r.x(), f.x(), u.x(), 0, //
		r.y(), f.y(), u.y(), 0, //
		r.z(), f.z(), u.z(), 0, //
		0, 0, 0, 1;

	Eigen::Matrix4f trans;
	trans << 1, 0, 0, -from.x(), //
		0, 1, 0, -from.y(), //
		0, 0, 1, -from.z(), //
		0, 0, 0, 1;

	return camera_to_world.transpose() * trans;

	// Eigen::Matrix4f ret;
	// ret << r.x(), r.y(), r.z(), -from.x(),
	// 	   f.x(), f.y(), f.z(), -from.y(),
	// 	   u.x(), u.y(), u.z(), -from.z(),
	// 	   0, 0, 0, 1;
	// return ret;
}

bool glRender(app_state *as)
{
	using v3 = Eigen::Vector3f;
	using m4 = Eigen::Matrix4f;
	const float pi = M_PI;

	sim_state<SNT> &state = as->state;

	glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

	auto w = 640;
	auto h = 480;

	if (!SDL_GetWindowSize(as->window, &w, &h)) {
		SDL_LogCritical(SDL_LOG_CATEGORY_APPLICATION,
			"Failed to get window size!: %s\n", SDL_GetError());
		return false;
	}

	const float current_time = SDL_GetTicks() / 1000.0f;

	while (as->sim_time < current_time * 1.0f) {
		const rk4_result<float, sim_state<float> > res = rk4_step(
			compute_sim_deriv<float>, as->sim_time, state, as->h);
		as->sim_time = res.t;
		as->state = res.y;
	}

	const auto vtw = as->state.velocity_through_water_craft(as->sim_time);
	// std::cout << vtw << "\n";
	// std::cout << vtw.norm() << "\n";
	// std::cout << as->state.velocity << "\n";
	const v3 pyr = as->state.pyr() / deg;
	std::cout << "Yaw: " << pyr.y() << "\n";
	std::cout << "Roll: " << pyr.z() << "\n";
	std::cout << "Rudder angle: " << as->state.rudder_angle / deg << "\n";
	std::cout << "Daggerboard angle: " << as->state.daggerboard_angle / deg
		  << "\n";
	std::cout << "Desired daggerboard angle: "
		  << desired_daggerboard_angle.value_or(404) / deg << "\n";
	std::cout << "Off-keel velocity: " << vtw.x() << "\n";
	std::cout << "Foward velocity: " << vtw.y() << "\n";
	// Approx: -2.165 degree roll (left) when yawing with 1deg rudder deflection

	// const float dist = 2;
	const v3 camera_position =
		// v3{10, 0, 10};
		state.position + v3{ 1, -1, 1 }.normalized() * 3.0f;

	const auto aspect_ratio = static_cast<float>(w) / h;

	Eigen::Matrix4f camera_to_projection;
	camera_to_projection << 1, 0, 0, 0, //
		0, 0, 1, 0, //
		0, 1, 0, 0, //
		0, 0, 0, 1;
	const m4 projection_to_clip =
		simple_perspective(0.01, 1000.0, 90.0, aspect_ratio);
	// Screen?/Clip? <- Camera
	const m4 projection = projection_to_clip * camera_to_projection;
	// Camera <- World
	const m4 view = look_at(
		state.position, camera_position, Eigen::Vector3f::UnitZ());

	auto draw = [=](m4 m, GLint o, GLsizei ni) {
		m4 mvp = projection * view * m;
		auto loc = glGetUniformLocation(as->program, "mvp");
		glUniformMatrix4fv(loc, 1, GL_FALSE, mvp.data());
		auto locm = glGetUniformLocation(as->program, "m");
		glUniformMatrix4fv(locm, 1, GL_FALSE, m.data());
		auto locw = glGetUniformLocation(as->program, "is_water");
		glUniform1i(locw, 0);
		glDrawArrays(GL_TRIANGLES, o, ni);
	};

	auto draw_water = [=](m4 m, GLint o, GLsizei ni) {
		const float k = 2 * pi / state.wavelength;
		const float eps = k * state.wave_height / 2;
		const float omega = 2 * pi / state.wave_period;

		auto locw = glGetUniformLocation(as->program, "is_water");
		glUniform1i(locw, 1);

		auto lock = glGetUniformLocation(as->program, "k");
		glUniform1f(lock, k);

		auto loceps = glGetUniformLocation(as->program, "eps");
		glUniform1f(loceps, eps);

		auto locomega = glGetUniformLocation(as->program, "omega");
		glUniform1f(locomega, omega);

		auto loct = glGetUniformLocation(as->program, "t");
		glUniform1f(loct, as->sim_time);

		auto locwd =
			glGetUniformLocation(as->program, "wave_direction");
		glUniform1f(locwd, state.wave_direction);

		const m4 mvp = projection * view * m;
		const m4 vp = projection * view;
		auto loc = glGetUniformLocation(as->program, "mvp");
		glUniformMatrix4fv(loc, 1, GL_FALSE, mvp.data());
		auto locvp = glGetUniformLocation(as->program, "vp");
		glUniformMatrix4fv(locvp, 1, GL_FALSE, vp.data());
		auto locm = glGetUniformLocation(as->program, "m");
		glUniformMatrix4fv(locm, 1, GL_FALSE, m.data());

		glDrawArrays(GL_TRIANGLES, o, ni);
	};

	const v3 s_com_r_c = state.s_COM_R_C();
	const v3 s_r_com = -s_com_r_c;
	const v3 s_o_r{ 0, state.layout.length_hull / 2, 0 };
	const m4 hull_to_world = trans(state.position) *
		enlarge(state.attitude.matrix()) * trans(s_r_com + s_o_r);

	// log_v3("COM position", as->state.position);
	// log_v3("COM rel. rear in craft", as->state.s_COM_R_C());
	// log_v3("Hull center position", to3(hull_to_world * to4(v3::Zero())));
	// log_v3("Time", v3{ as->sim_time, t, 0 });

	draw(hull_to_world, as->hull_offset, as->hull_indices);

	const m4 sail_to_craft =
		trans({ 0,
			state.layout.rear_hull_distance_root_sail -
				state.layout.length_hull / 2,
			state.layout.radial_distance_sail +
				state.layout.span_sail / 2 }) *
		rot(state.sail_angle, v3::UnitZ()) *
		trans({ 0, state.layout.chord_sail / 4, 0 });

	draw(hull_to_world * sail_to_craft, as->sail_offset, as->sail_indices);

	const m4 rudder_to_craft =
		trans({ 0,
			state.layout.rear_hull_distance_root_rudder -
				state.layout.length_hull / 2,
			-state.layout.radial_distance_rudder -
				state.layout.span_rudder / 2 }) *
		rot(state.rudder_angle, v3::UnitZ()) *
		trans({ 0, state.layout.chord_rudder / 4, 0 });

	draw(hull_to_world * rudder_to_craft, as->rudder_offset,
		as->rudder_indices);

	const m4 canard_to_craft =
		trans({ 0,
			state.layout.rear_hull_distance_root_canard -
				state.layout.length_hull / 2,
			-state.layout.radial_distance_canard -
				state.layout.span_canard / 2 }) *
		// rot(0, v3::UnitZ()) *
		trans({ 0, state.layout.chord_canard / 4, 0 });

	draw(hull_to_world * canard_to_craft, as->canard_offset,
		as->canard_indices);

	const m4 daggerboard_to_craft =
		trans({ 0,
			state.layout.rear_hull_distance_root_daggerboard -
				state.layout.length_hull / 2,
			-state.layout.radial_distance_daggerboard -
				state.layout.span_daggerboard / 2 }) *
		rot(state.daggerboard_angle, v3::UnitZ()) *
		trans({ 0, state.layout.chord_daggerboard / 4, 0 });

	draw(hull_to_world * daggerboard_to_craft, as->daggerboard_offset,
		as->daggerboard_indices);

	const m4 ballast_to_craft = trans({ 0,
		state.layout.rear_hull_distance_root_daggerboard -
			state.layout.length_hull / 2,
		-state.layout.radial_distance_daggerboard -
			state.layout.span_daggerboard -
			state.layout.diameter_ballast / 2 });

	draw(hull_to_world * ballast_to_craft, as->ballast_offset,
		as->ballast_indices);

	const m4 plane_to_world =
		trans({ state.position.x(), state.position.y(), 0 }) *
		scale({ 20, 20, 20 });

	draw_water(plane_to_world, as->water_offset, as->water_indices);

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