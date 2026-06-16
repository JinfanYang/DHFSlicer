#pragma once

#include <Eigen/Core>

double pointPlaneDist(const Eigen::Vector3d &p,
                      const Eigen::Vector3d &n,
                      const Eigen::Vector3d &o);

Eigen::Vector3d  projectPointOntoPlane(const Eigen::Vector3d &p,
                                       const Eigen::Vector3d &n,
                                       const Eigen::Vector3d &o);
