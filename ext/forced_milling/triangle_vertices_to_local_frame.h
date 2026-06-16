#pragma once

#include <Eigen/Geometry>

// Robert W. Summer and Jovan Popovic, 2004: Deformation Transfer for Triangle Meshes
void triangleVerticesToLocalFrame(const Eigen::Vector3d &v0,
                                  const Eigen::Vector3d &v1,
                                  const Eigen::Vector3d &v2,
                                  Eigen::Vector3d &v3,
                                  Eigen::Matrix3d &frame);
