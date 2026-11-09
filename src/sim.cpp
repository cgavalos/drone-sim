#include <iostream>
#include <fstream>

#define SDL_MAIN_USE_CALLBACKS
#include <SDL3/SDL.h>
#include <SDL3/SDL_main.h>

#include <Eigen/Core>
#include <Eigen/Geometry>

#include "rk4.hpp"

std::vector<Eigen::Vector3f> make_foil(int divisor);
std::vector<Eigen::Vector3f> make_cylinder(int n_panels);

template <class T>
struct wave_result {
	T height;
	Eigen::Vector2<T> velocity;
};

// Wave position is: x = normal x position, y = height above mean
// wave function: [wave positions] -> [(wave height, wave velocity)]
// wave positions are (x, y)
template <class T>
wave_result<T> fifth_order_stokes_deep_water(
	Eigen::Vector2<T> wave_position,
	T k,
	T eps,
	T g
) {
	auto x = wave_position.x();
	auto y = wave_position.y();

	T c1 = std::cos(1 * k * x);
	T c2 = std::cos(2 * k * x);
	T c3 = std::cos(3 * k * x);
	T c4 = std::cos(4 * k * x);
	T c5 = std::cos(5 * k * x);

	T e2 = eps * eps;
	T e3 = e2 * eps;
	T e4 = e3 * eps;
	T e5 = e4 * eps;

	T k_eta = eps * c1 + 
		e2 * c2 / 2 + 
		e3 * (c3 - c1) * 3 / 8 + 
		e4 * (c2 + c4) / 3 + 
		e5 * (-422 * c1 + 297 * c3 + 125 * c5) / 384;

	T eky = std::exp(k * y);
	T e2ky = eky * eky;
	T e3ky = e2ky * eky;
	
	T s1 = std::sin(1 * k * x);
	T s2 = std::sin(2 * k * x);
	T s3 = std::sin(3 * k * x);

	T grad_factor = std::sqrt(k * k * k / g);
	T grad_x = -k * (1 + e2 / 2 + e4 / 8) + eps * eky * k * c1 - e3 * eky * k * c1 / 2 + 
		e4 * e2ky * k * c2 + e5 * (-37 * eky * k * c1 / 24 + e3ky * 3 * k * c3 / 12);
	T grad_y = eps * k * eky * s1 - e3 * k * eky * s1 / 2 + 
		e4 * k * e2ky * s2 + e5 * (-37 * k * eky * s1 / 24 + 3 * k * e3ky * s3 / 12);

	return {
		k_eta / k,
		{grad_x / grad_factor, grad_y / grad_factor}
	};
}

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

struct craft_layout {
	float length_hull;
	float diameter_hull;

	float chord_rudder;
	float chord_daggerboard;
	float chord_sail;

	float span_rudder;
	float span_daggerboard;
	float span_sail;

	float rear_hull_distance_root_rudder;
	float rear_hull_distance_root_daggerboard;
	float rear_hull_distance_root_sail;

	float radial_distance_rudder;
	float radial_distance_daggerboard;
	float radial_distance_sail;
};

craft_layout standard_layout()
{
	auto foot = 0.3048;
	auto inch = foot / 12;

	craft_layout layout;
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
	layout.diameter_hull = 4 * inch;

	layout.rear_hull_distance_root_rudder = 3 * inch;
	layout.rear_hull_distance_root_sail = 1.5 * foot;
	layout.rear_hull_distance_root_daggerboard = 1.5 * foot;
	return layout;
}

struct diff_area {
	Eigen::Vector3f body_position;
	Eigen::Vector3f body_normal;
	float area;
};

struct sim_state {
	Eigen::Vector3f position;
	Eigen::Vector3f velocity;
	Eigen::Quaternionf attitude;
	Eigen::Vector3f angular_velocity;

	float rudder_angle;
	float daggerboard_angle;
	float sail_angle;

	craft_layout layout;

	std::vector<diff_area> *hull_body_points;

	float k;
	float eps;
	float g;

	Eigen::Vector3f rear_of_craft() const;

	sim_state operator+(sim_deriv deriv) const;
};

Eigen::Vector3f sim_state::rear_of_craft() const {
	return position + attitude * Eigen::Vector3f{0, -layout.length_hull/2, 0};
}

sim_state sim_state::operator+(sim_deriv deriv) const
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
		sail_angle + deriv.sail_angular_velocity, standard_layout(), 
		hull_body_points, k, eps, g};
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

int max(int a, int b) {
	return a > b ? a : b;
}

sim_deriv compute_sim_deriv(float time, sim_state state)
{
	(void)time;
	(void)state;
	
	Eigen::Vector3f total_force = Eigen::Vector3f::Zero();
	auto s_rear_com = Eigen::Vector3f{0, -state.layout.length_hull/2, 0};
	auto rho = 1000.0f;

	for (auto diff_area : *state.hull_body_points) {
		auto s_p_com = diff_area.body_position + s_rear_com;
		auto world_position = state.position + state.attitude * s_p_com;
		
		Eigen::Vector2f wave_position{world_position.x(), 0};
		auto wave_res = fifth_order_stokes_deep_water(
			wave_position,
			state.k,
			state.eps,
			state.g
		);

		auto depth = wave_res.height - world_position.z();
		
		if (depth < 0) {
			depth = 0;
		}

		auto pressure = rho * state.g * depth;

		auto world_normal = state.attitude * diff_area.body_normal;

		total_force -= world_normal * (pressure * diff_area.area);
		
		// std::cout << total_force << std::endl;
	}

	// std::cout << "done?" << std::endl;

	// exit(EXIT_FAILURE);

	auto v = state.velocity.norm();
	auto q = rho * v * v / 2;
	auto Cd = 1.2f;
	auto S = state.layout.length_hull * state.layout.diameter_hull;
	auto drag = -state.velocity.normalized() * Cd * q * S;

	total_force += drag;

	auto m = 5; // kg
	total_force += Eigen::Vector3f::UnitZ() * -state.g * m;

	// std::cout << total_force << std::endl;

	if (std::isnan(total_force.x()) || std::isnan(total_force.y()) || std::isnan(total_force.z())) {
		exit(EXIT_FAILURE);	
	}

	auto accel = total_force / m;
	auto ang_accel = Eigen::Vector3f::Zero();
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
	Uint64 last_frame_ticks;
	std::vector<Eigen::Vector3f> cylinder, foil;
	std::vector<SDL_FPoint> cylinder_transformed, foil_transformed;
	std::vector<SDL_FPoint> wave_points;

	std::vector<diff_area> hull_body_points;
	float sim_time;
	sim_state sim_state;
	float h;
};

sim_state default_sim_state() {
	sim_state sim_state;

	sim_state.daggerboard_angle = 0;
	sim_state.rudder_angle = 0;
	sim_state.sail_angle = 0;

	sim_state.layout = standard_layout();

	sim_state.position = Eigen::Vector3f{0, 0, 1};
	sim_state.velocity = Eigen::Vector3f::Zero();

	sim_state.attitude = Eigen::AngleAxisf(0.0, Eigen::Vector3f::UnitX());
	sim_state.angular_velocity = Eigen::Vector3f::Zero();


	float lamb = 130.0f;
	float H = 18.0f;
	float k = 2 * M_PI / lamb;
	float eps = k * H / 2;
	float g = 9.81;

	sim_state.k = k;
	sim_state.eps = eps;
	sim_state.g = g;

	return sim_state;
}

void gen_hull_body_points(
	std::vector<diff_area> &hull_body_points,
	craft_layout layout
) {
	auto L = layout.length_hull;
	auto D = layout.diameter_hull;

	float side_area = M_PI * D * L;
	float circle_area = M_PI * D * D / 4;

	auto decimate = 2;

	auto div_circle = 6 / decimate;
	float circle_element_length = 1.0f / div_circle;

	std::vector<diff_area> circle_side_areas;

	for (int x = 0; x < div_circle; x++) {
		for (int y = 0; y < div_circle; y++) {
			float xp = circle_element_length / 2 + x * circle_element_length;
			xp = xp * 2 - 1;
			float yp = circle_element_length / 2 + y * circle_element_length;
			yp = yp * 2 - 1;

			if (xp * xp + yp * yp > 1) {
				continue;
			}

			diff_area thisn;
			thisn.body_normal = Eigen::Vector3f{0, -1, 0};
			thisn.body_position = Eigen::Vector3f{xp * D/2, 0, yp * D/2};
			circle_side_areas.push_back(thisn);
		}
	}

	auto each_area = circle_area / circle_side_areas.size();

	for (auto& a : circle_side_areas) {
		a.area = each_area;
	}

	for (auto a : circle_side_areas) {
		hull_body_points.push_back(a);
		auto front_a = a;
		front_a.body_normal.y() = 1;
		front_a.body_position.y() = L;
		hull_body_points.push_back(front_a);
	}

	auto div_side_ang = 10 / decimate;
	auto div_side_length = 20 / decimate;

	std::vector<diff_area> side_ones;

	for (int t = 0; t < div_side_ang; t++) {
		for (int l = 0; l < div_side_length; l++) {
			float theta = 2 * M_PI * t / div_side_ang;
			float x = std::sin(theta) * D / 2;
			float z = std::cos(theta) * D / 2;
			float dl = L / div_side_length;
			float y = dl / 2 + dl * l;

			Eigen::Vector3f n{x, 0, z};
			n = n.normalized();

			diff_area thisn;
			thisn.body_position = {x, y, z};
			thisn.body_normal = n;
			side_ones.push_back(thisn);
		}
	}

	auto side_each_area = side_area / side_ones.size();

	for (auto& a : side_ones) {
		a.area = side_each_area;
	}

	for (auto a : side_ones) {
		hull_body_points.push_back(a);
	}

	// for (auto a : hull_body_points) {
	// 	std::cout << a.body_position.x() << "," << a.body_position.y() << 
	// 		"," << a.body_position.z() << std::endl;
	// }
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

	if (!SDL_SetAppMetadata("Drone Simulator", "0.0.1",
		    "com.cgavalos.drone-simulator")) {
		return SDL_APP_FAILURE;
	}

	app_state *state = new app_state;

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

	state->sim_state = default_sim_state();

	state->sim_state.hull_body_points = &state->hull_body_points;

	gen_hull_body_points(
		state->hull_body_points,
		state->sim_state.layout
	);

	// exit(EXIT_SUCCESS);

	*appstate = state;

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

void print(Eigen::Vector4f v)
{
	v = v / v.w();
	std::cout << v.x() << "," << v.y() << "," << v.z() << "," << v.w()
		  << std::endl;
}

// Fits within a cube of unit side length, symmetric axis along z.
std::vector<Eigen::Vector3f> make_cylinder(int n_panels)
{
	std::vector<Eigen::Vector3f> ret;

	float inc = 2 * M_PI / n_panels;

	for (int i = 0; i < n_panels; i++) {
		float start = i * inc;
		float end = i * inc + inc;

		Eigen::Vector3f a(cosf(start), sinf(start), 1);
		Eigen::Vector3f b(cosf(end), sinf(end), 1);
		Eigen::Vector3f c(b.x(), b.y(), -b.z());
		Eigen::Vector3f d(a.x(), a.y(), -a.z());

		ret.push_back(a * 0.5f);
		ret.push_back(b * 0.5f);
		ret.push_back(c * 0.5f);
		ret.push_back(d * 0.5f);
		ret.push_back(a * 0.5f);
		ret.push_back(b * 0.5f);
	}

	return ret;
}

double naca_0012[] = {
	0.0000000,
	0.0000000,
	0.0005839,
	0.0042603,
	0.0023342,
	0.0084289,
	0.0052468,
	0.0125011,
	0.0093149,
	0.0164706,
	0.0145291,
	0.0203300,
	0.0208771,
	0.0240706,
	0.0283441,
	0.0276827,
	0.0369127,
	0.0311559,
	0.0465628,
	0.0344792,
	0.0572720,
	0.0376414,
	0.0690152,
	0.0406310,
	0.0817649,
	0.0434371,
	0.0954915,
	0.0460489,
	0.1101628,
	0.0484567,
	0.1257446,
	0.0506513,
	0.1422005,
	0.0526251,
	0.1594921,
	0.0543715,
	0.1775789,
	0.0558856,
	0.1964187,
	0.0571640,
	0.2159676,
	0.0582048,
	0.2361799,
	0.0590081,
	0.2570083,
	0.0595755,
	0.2784042,
	0.0599102,
	0.3003177,
	0.0600172,
	0.3226976,
	0.0599028,
	0.3454915,
	0.0595747,
	0.3686463,
	0.0590419,
	0.3921079,
	0.0583145,
	0.4158215,
	0.0574033,
	0.4397317,
	0.0563200,
	0.4637826,
	0.0550769,
	0.4879181,
	0.0536866,
	0.5120819,
	0.0521620,
	0.5362174,
	0.0505161,
	0.5602683,
	0.0487619,
	0.5841786,
	0.0469124,
	0.6078921,
	0.0449802,
	0.6313537,
	0.0429778,
	0.6545085,
	0.0409174,
	0.6773025,
	0.0388109,
	0.6996823,
	0.0366700,
	0.7215958,
	0.0345058,
	0.7429917,
	0.0323294,
	0.7638202,
	0.0301515,
	0.7840324,
	0.0279828,
	0.8035813,
	0.0258337,
	0.8224211,
	0.0237142,
	0.8405079,
	0.0216347,
	0.8577995,
	0.0196051,
	0.8742554,
	0.0176353,
	0.8898372,
	0.0157351,
	0.9045085,
	0.0139143,
	0.9182351,
	0.0121823,
	0.9309849,
	0.0105485,
	0.9427280,
	0.0090217,
	0.9534372,
	0.0076108,
	0.9630873,
	0.0063238,
	0.9716559,
	0.0051685,
	0.9791229,
	0.0041519,
	0.9854709,
	0.0032804,
	0.9906850,
	0.0025595,
	0.9947532,
	0.0019938,
	0.9976658,
	0.0015870,
	0.9994161,
	0.0013419,
	1.0000000,
	0.0012600,
};

int min(int a, int b)
{
	return a < b ? a : b;
}

// Fits in a unit cube, chord along x, trailing edge at x=+1, z out of page
std::vector<Eigen::Vector3f> make_foil(int divisor)
{
	std::vector<Eigen::Vector3f> ret;

	int n_points = sizeof(naca_0012) / sizeof(naca_0012[0]) / 2;

	for (int i = 0; i < n_points; i += divisor) {
		int start = i;
		int end = min(i + divisor, n_points - 1);

		Eigen::Vector3f a(
			naca_0012[start * 2], naca_0012[start * 2 + 1], 0.5);
		Eigen::Vector3f b(
			naca_0012[end * 2], naca_0012[end * 2 + 1], 0.5);
		Eigen::Vector3f c(b.x(), b.y(), -b.z());
		Eigen::Vector3f d(a.x(), a.y(), -a.z());

		ret.push_back(a);
		ret.push_back(b);
		ret.push_back(c);
		ret.push_back(d);
		ret.push_back(a);
		ret.push_back(b);
	}

	for (int i = n_points - 1; i > 0; i -= divisor) {
		int start = i;
		int end = min(i + divisor, n_points - 1);

		Eigen::Vector3f a(
			naca_0012[start * 2], -naca_0012[start * 2 + 1], 0.5);
		Eigen::Vector3f b(
			naca_0012[end * 2], -naca_0012[end * 2 + 1], 0.5);
		Eigen::Vector3f c(b.x(), b.y(), -b.z());
		Eigen::Vector3f d(a.x(), a.y(), -a.z());

		ret.push_back(a);
		ret.push_back(b);
		ret.push_back(c);
		ret.push_back(d);
		ret.push_back(a);
		ret.push_back(b);
	}

	return ret;
}

// Makes unit cube
std::vector<Eigen::Vector3f> make_cube()
{
	Eigen::Vector3f p1{ 1, -1, -1 }, p2{ 1, 1, -1 }, p3{ -1, 1, -1 },
		p4{ -1, -1, -1 }, p5{ 1, -1, 1 }, p6{ 1, 1, 1 }, p7{ -1, 1, 1 },
		p8{ -1, -1, 1 };

	std::vector<Eigen::Vector3f> cube_points{ p1, p2, p3, p4, p1, p4, p8,
		p5, p1, p5, p6, p2, p6, p7, p3, p7, p8 };

	for (auto &p : cube_points) {
		p *= 0.5f;
	}
	return cube_points;
}

Eigen::Matrix4f look_at(
	Eigen::Vector3f at, Eigen::Vector3f from, Eigen::Vector3f up)
{
	auto f = (at - from).normalized();
	auto r = f.cross(up);
	auto u = r.cross(f);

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

struct color {
	Uint8 r, g, b, a;
};

void draw_lines(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &original_line_points,
	std::vector<SDL_FPoint> &transformed_line_points,
	Eigen::Matrix4f transform, color c)
{
	transformed_line_points.clear();
	transformed_line_points.reserve(original_line_points.size());

	for (auto p : original_line_points) {
		auto p2 = Eigen::Vector4f(p.x(), p.y(), p.z(), 1);
		Eigen::Vector4f transformed = transform * p2;
		transformed /= transformed.w();
		transformed_line_points.push_back(
			{ transformed.x(), transformed.y() });
	}

	SDL_SetRenderDrawColor(renderer, c.r, c.g, c.b, c.a);
	SDL_RenderLines(renderer, transformed_line_points.data(),
		transformed_line_points.size());
}

void draw_craft(SDL_Renderer *renderer,
	std::vector<Eigen::Vector3f> const &foil_points,
	std::vector<SDL_FPoint> &transformed_foil_points,
	std::vector<Eigen::Vector3f> const &cylinder_points,
	std::vector<SDL_FPoint> &transformed_cylinder_points,
	Eigen::Matrix4f world_to_screen, craft_layout layout,
	Eigen::Matrix4f hull_to_world, color rudder_color,
	color daggerboard_color, color sail_color, color hull_color)
{
	// draw hull
	auto hull_transform =
		Eigen::AngleAxisf(-M_PI_2, Eigen::Vector3f::UnitX()) *
		Eigen::Scaling(Eigen::Vector3f{ layout.diameter_hull,
			layout.diameter_hull, layout.length_hull }) *
		Eigen::Translation3f(Eigen::Vector3f(0, 0, 0.5f));

	draw_lines(renderer, cylinder_points, transformed_cylinder_points,
		world_to_screen * hull_to_world *
			hull_transform.matrix(),
		hull_color);

	Eigen::Matrix3f foil_flat_to_vertical;
	foil_flat_to_vertical << 0, 1, 0, //
		-1, 0, 0, //
		0, 0, 1;

	auto common_foil_transform =
		foil_flat_to_vertical * Eigen::Translation3f(-0.25f, 0, 0);

	auto rudder_transform = Eigen::Translation3f(Eigen::Vector3f{ 0,
					layout.rear_hull_distance_root_rudder,
					-layout.radial_distance_rudder -
						layout.span_rudder / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_rudder,
			layout.chord_rudder, layout.span_rudder)) *
		common_foil_transform;

	auto daggerboard_transform =
		Eigen::Translation3f(Eigen::Vector3f{ 0,
			layout.rear_hull_distance_root_daggerboard,
			-layout.radial_distance_daggerboard -
				layout.span_daggerboard / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_daggerboard,
			layout.chord_daggerboard, layout.span_daggerboard)) *
		common_foil_transform;

	auto sail_transform =
		Eigen::Translation3f(Eigen::Vector3f{ 0,
			layout.rear_hull_distance_root_sail,
			layout.radial_distance_sail + layout.span_sail / 2 }) *
		Eigen::Scaling(Eigen::Vector3f(layout.chord_sail,
			layout.chord_sail, layout.span_sail)) *
		common_foil_transform;

	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world *
			rudder_transform.matrix(),
		rudder_color);
	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world *
			daggerboard_transform.matrix(),
		daggerboard_color);
	draw_lines(renderer, foil_points, transformed_foil_points,
		world_to_screen * hull_to_world *
			sail_transform.matrix(),
		sail_color);
}

// This is called over and over, possibly at the refresh rate of
// the display or some other metric that the platform dictates.
SDL_AppResult SDL_AppIterate(void *appstate)
{
	app_state *as = static_cast<app_state *>(appstate);

	const Uint64 our_ticks = SDL_GetTicks();

	// Eigen::Vector3f camera_position{0, -2, 2};
	Eigen::Vector3f camera_position{0, -18, 18};

	int w = 640;
	int h = 480;
	SDL_GetWindowSize(as->window, &w, &h);

	auto camera_attitude = Eigen::AngleAxisf(0, Eigen::Vector3f::UnitZ());

	Eigen::Transform<float, 3, Eigen::Affine> translation(
		Eigen::Translation3f(-camera_position));

	auto aspect_ratio = static_cast<float>(w) / static_cast<float>(h);

	Eigen::Transform<float, 3, Eigen::Projective> projection = perspective(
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
	auto camera_transform = look_at({0, 0, 0}, camera_position, {0, 0, 1});
	// std::cout << "ours" << std::endl;
	// std::cout << camera_transform << std::endl;
	// std::cout << "good" << std::endl;
	// std::cout << translation.matrix() << std::endl;
	auto world_to_screen =
		to_screen * projection * flip * camera_transform;

	SDL_SetRenderDrawColor(as->renderer, 0, 0, 0, 0);
	SDL_RenderClear(as->renderer);

	color tank_green{ 167, 255, 178, 255 };

	auto layout = standard_layout();

	float t = (our_ticks - as->start_ticks) / 1000.0;

	while (as->sim_time < t) {
		auto res = rk4_step(compute_sim_deriv, as->sim_time, as->sim_state, as->h);
		as->sim_time = res.t;
		as->sim_state = res.y;
		as->sim_state.attitude.normalize();
		// std::cout << "Stepped! " << as->sim_time << "\n";
	}

	// std::cout << "Done for this frame!" << std::endl;

	Eigen::Vector3f rear_hull_position = as->sim_state.rear_of_craft();

	Eigen::Matrix4f hull_to_world = (Eigen::Translation3f(rear_hull_position) * 
		as->sim_state.attitude).matrix();

	draw_craft(as->renderer, as->foil, as->foil_transformed, as->cylinder,
		as->cylinder_transformed, world_to_screen, layout,
		hull_to_world, tank_green, tank_green, tank_green, tank_green);

	// // Draw foil
	// float omega = 0.5;
	// float angle = omega * t;
	// Eigen::Transform<float, 3, Eigen::Isometry> cube_rotation(
	// 	Eigen::Translation3f(Eigen::Vector3f(-1, 0, 0)) *
	// 	Eigen::AngleAxisf(
	// 		angle, Eigen::Vector3f(1, 2, 3).normalized()) *
	// 	Eigen::Translation3f(Eigen::Vector3f(-0.5, 0, 0)));

	// auto foil_transform = (world_to_screen * cube_rotation).matrix();
	// draw_lines(as->renderer, as->foil, as->foil_transformed, foil_transform,
	// 	tank_green);

	// // Draw cylinder
	// float cylinder_omega = -0.25;
	// float cylinder_angle = cylinder_omega * t;
	// Eigen::Transform<float, 3, Eigen::Isometry> cylinder_rotation(
	// 	Eigen::Translation3f(Eigen::Vector3f(1, 0, 0)) *
	// 	Eigen::AngleAxisf(
	// 		cylinder_angle, Eigen::Vector3f(6, 5, 4).normalized()));
	// auto cylinder_transform =
	// 	(world_to_screen * cylinder_rotation).matrix();
	// draw_lines(as->renderer, as->cylinder, as->cylinder_transformed,
	// 	cylinder_transform, tank_green);

	SDL_SetRenderDrawColor(as->renderer, 255, 255, 255, 255);

	auto ticks_since_last_frame = our_ticks - as->last_frame_ticks;
	char fps[16] = { 0 };
	sprintf(fps, "%.2f FPS", 1.0f / (ticks_since_last_frame * 1e-3f));

	char pos[64] = {0};

	auto p = as->sim_state.position;
	sprintf(pos, "Pos: <%.2f, %.2f, %.2f>", p.x(), p.y(), p.z());

	char up[64] = {0};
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
			Eigen::Vector2f wave_position{xp, 0};
			auto res = fifth_order_stokes_deep_water(wave_position, 
				as->sim_state.k, as->sim_state.eps, as->sim_state.g);
			Eigen::Vector4f sp = world_to_screen * 
				Eigen::Vector4f{xp, yp, res.height, 1};
			as->wave_points[i] = {sp.x() / sp.w(), sp.y() / sp.w()};
		}
	}

	SDL_RenderPoints(as->renderer, as->wave_points.data(), as->wave_points.size());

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