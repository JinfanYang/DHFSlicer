#pragma once

#include <Eigen/Core>

// Code from cinolib
double distPointToSegment(const Eigen::Vector3d &p,
                          const Eigen::Vector3d segV0,
                          const Eigen::Vector3d segV1,
                          Eigen::Vector3d *projP=nullptr);

Eigen::Vector3d projectPointOntoSegment(const Eigen::Vector3d &p,
                                        const Eigen::Vector3d segV0,
                                        const Eigen::Vector3d segV1);
