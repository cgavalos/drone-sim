#include "models.hpp"

#include <numbers>

std::vector<Eigen::Vector3f> make_cylinder(int n_panels)
{
	std::vector<Eigen::Vector3f> ret;

	float inc = 2 * std::numbers::pi / n_panels;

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

static std::array<double, 132> naca_0012 = {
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

std::vector<Eigen::Vector2d> foil_section()
{
	std::vector<Eigen::Vector2d> ret;
	const auto n = sizeof(naca_0012) / sizeof(naca_0012[0]) / 2;

	for (size_t i = 0; i < n; i++) {
		ret.emplace_back(naca_0012[i * 2 + 0], naca_0012[i * 2 + 1]);
	}

	return ret;
}

std::vector<Eigen::Vector3f> make_foil(int divisor)
{
	std::vector<Eigen::Vector3f> ret;

	int n_points = naca_0012.size() / 2;

	for (int i = 0; i < n_points; i += divisor) {
		int start = i;
		int end = std::min(i + divisor, n_points - 1);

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
		int end = std::min(i + divisor, n_points - 1);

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

std::vector<vertex_data> make_normal_cylinder(
	int n_panels, float D, float L, Eigen::Vector4f color)
{
	std::vector<vertex_data> ret;

	auto pb = [&ret, color](auto v, auto n) {
		ret.push_back({
			{ v.x(), v.y(), v.z() },
			{ n.x(), n.y(), n.z() },
			{ color.x(), color.y(), color.z(), color.w() },
		});
	};

	float inc = 2 * std::numbers::pi / n_panels;
	float R = D / 2;

	for (int i = 0; i < n_panels; i++) {
		float start = i * inc;
		float end = i * inc + inc;

		const Eigen::Vector3f a(
			sinf(start) * R, L / 2, cosf(start) * R);
		const Eigen::Vector3f na(sinf(start), 0, cosf(start));
		const Eigen::Vector3f b(sinf(end) * R, L / 2, cosf(end) * R);
		const Eigen::Vector3f nb(sinf(end), 0, cosf(end));
		const Eigen::Vector3f c(a.x(), -a.y(), a.z());
		const Eigen::Vector3f nc = na;
		const Eigen::Vector3f d(b.x(), -b.y(), b.z());
		const Eigen::Vector3f nd = nb;
		const Eigen::Vector3f t{ 0, L / 2, 0 };
		const Eigen::Vector3f nt{ 0, 1, 0 };
		const Eigen::Vector3f bot = -t;
		const Eigen::Vector3f nbot{ 0, -1, 0 };

		pb(a, na);
		pb(c, nc);
		pb(d, nd);

		pb(a, na);
		pb(d, nd);
		pb(b, nb);

		pb(a, nt);
		pb(b, nt);
		pb(t, nt);

		pb(c, nbot);
		pb(bot, nbot);
		pb(d, nbot);
	}

	return ret;
}

std::vector<vertex_data> make_foil(
	float chord, float span, Eigen::Vector4f color)
{
	std::vector<vertex_data> ret;

	auto pb = [&ret, color](auto v, auto n) {
		ret.push_back({
			{ v.x(), v.y(), v.z() },
			{ n.x(), n.y(), n.z() },
			{ color.x(), color.y(), color.z(), color.w() },
		});
	};

	int n_points = naca_0012.size() / 2;

	for (int i = 0; i < n_points - 1; i++) {
		int start = i;
		int end = i + 1;

		float x1 = naca_0012[start * 2];
		float y1 = naca_0012[start * 2 + 1];

		float x2 = naca_0012[end * 2];
		float y2 = naca_0012[end * 2 + 1];

		if (i == n_points - 2) {
			y2 = 0;
		}

		Eigen::Vector3f a{ y1 * chord, -x1 * chord, span / 2 };
		Eigen::Vector3f b{ y2 * chord, -x2 * chord, span / 2 };
		Eigen::Vector3f c(b.x(), b.y(), -b.z());
		Eigen::Vector3f d(a.x(), a.y(), -a.z());

		float dy = y2 - y1;
		float dx = x2 - x1;
		Eigen::Vector3f n = Eigen::Vector3f{ dx, dy, 0 }.normalized();

		Eigen::Vector3f t{ 0, 0, span / 2 };
		Eigen::Vector3f nt{ 0, 0, 1 };
		Eigen::Vector3f bot{ 0, 0, -span / 2 };
		Eigen::Vector3f nb{ 0, 0, -1 };

		Eigen::Vector3f ma{ -a.x(), a.y(), a.z() };
		Eigen::Vector3f mb{ -b.x(), b.y(), b.z() };
		Eigen::Vector3f mc(mb.x(), mb.y(), -mb.z());
		Eigen::Vector3f md(ma.x(), ma.y(), -ma.z());

		Eigen::Vector3f mn{ -n.x(), n.y(), n.z() };

		pb(a, n);
		pb(b, n);
		pb(d, n);

		pb(b, n);
		pb(c, n);
		pb(d, n);

		pb(ma, mn);
		pb(md, mn);
		pb(mc, mn);

		pb(ma, mn);
		pb(mc, mn);
		pb(mb, mn);

		pb(t, nt);
		pb(b, nt);
		pb(a, nt);

		pb(t, nt);
		pb(ma, nt);
		pb(mb, nt);

		pb(bot, nb);
		pb(d, nb);
		pb(c, nb);

		pb(bot, nb);
		pb(mc, nb);
		pb(md, nb);
	}

	return ret;
}

std::vector<vertex_data> make_normal_cube(
	float side_length, Eigen::Vector4f color)
{
	std::vector<vertex_data> ret;
	float s = side_length / 2;
	Eigen::Vector3f x = Eigen::Vector3f::UnitX();
	Eigen::Vector3f y = Eigen::Vector3f::UnitY();
	Eigen::Vector3f z = Eigen::Vector3f::UnitZ();

	auto pb = [&ret, color](auto v, auto n) {
		ret.push_back({
			{ v.x(), v.y(), v.z() },
			{ n.x(), n.y(), n.z() },
			{ color.x(), color.y(), color.z(), color.w() },
		});
	};

	Eigen::Vector3f v1{ -s, -s, -s };
	Eigen::Vector3f v2{ s, -s, -s };
	Eigen::Vector3f v3{ s, s, -s };
	Eigen::Vector3f v4{ -s, s, -s };
	Eigen::Vector3f v5{ -s, -s, s };
	Eigen::Vector3f v6{ s, -s, s };
	Eigen::Vector3f v7{ s, s, s };
	Eigen::Vector3f v8{ -s, s, s };

	pb(v1, -y);
	pb(v2, -y);
	pb(v6, -y);

	pb(v1, -y);
	pb(v6, -y);
	pb(v5, -y);

	pb(v1, -z);
	pb(v3, -z);
	pb(v2, -z);

	pb(v1, -z);
	pb(v4, -z);
	pb(v3, -z);

	pb(v1, -x);
	pb(v8, -x);
	pb(v4, -x);

	pb(v1, -x);
	pb(v5, -x);
	pb(v8, -x);

	//

	pb(v4, y);
	pb(v8, y);
	pb(v7, y);

	pb(v4, y);
	pb(v7, y);
	pb(v3, y);

	pb(v5, z);
	pb(v6, z);
	pb(v7, z);

	pb(v5, z);
	pb(v7, z);
	pb(v8, z);

	pb(v2, x);
	pb(v3, x);
	pb(v7, x);

	pb(v2, x);
	pb(v7, x);
	pb(v6, x);

	return ret;
}

std::vector<vertex_data> make_plane(int num_squares, Eigen::Vector4f color)
{
	std::vector<vertex_data> ret;

	auto pb = [&ret, color](Eigen::Vector3f v, Eigen::Vector3f n) {
		ret.push_back({
			{ v.x(), v.y(), v.z() },
			{ n.x(), n.y(), n.z() },
			{ color.x(), color.y(), color.z(), color.w() },
		});
	};

	const Eigen::Vector3f n = Eigen::Vector3f::UnitZ();

	for (int x = 0; x < num_squares; x++) {
		for (int y = 0; y < num_squares; y++) {
			float x1 = static_cast<float>(x) / num_squares - 0.5f;
			float x2 =
				static_cast<float>(x + 1) / num_squares - 0.5f;

			float y1 = static_cast<float>(y) / num_squares - 0.5f;
			float y2 =
				static_cast<float>(y + 1) / num_squares - 0.5f;

			pb({ x1, y1, 0 }, n);
			pb({ x2, y1, 0 }, n);
			pb({ x2, y2, 0 }, n);

			pb({ x1, y1, 0 }, n);
			pb({ x2, y2, 0 }, n);
			pb({ x1, y2, 0 }, n);
		}
	}

	return ret;
}