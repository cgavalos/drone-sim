#ifndef EIGEN_UTIL_HPP_
#define EIGEN_UTIL_HPP_

#include <Eigen/Core>

Eigen::Matrix4f trans(Eigen::Vector3f d);

Eigen::Matrix4f scale(Eigen::Vector3f s);

Eigen::Matrix4f rot(float ang, Eigen::Vector3f axis);

Eigen::Matrix4f enlarge(Eigen::Matrix3f rot);

Eigen::Vector4f to4(Eigen::Vector3f v);

Eigen::Vector3f to3(Eigen::Vector4f v);

Eigen::Matrix4f perspective(float n, float f, float w, float h);

Eigen::Matrix4f simple_perspective(
	float near, float far, float vfov, float aspect_ratio);

Eigen::Matrix4f look_at(
	Eigen::Vector3f at, Eigen::Vector3f from, Eigen::Vector3f up);

#endif