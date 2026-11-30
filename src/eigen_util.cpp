#include "eigen_util.hpp"

#include <Eigen/Geometry>

#include <numbers>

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
	float tanv = std::tan(vfov * (std::numbers::pi / 180) / 2);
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