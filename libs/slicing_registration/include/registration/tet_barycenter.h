#pragma once

#include <Eigen/Core>

Eigen::Vector3d tetBarycenter(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const int tetID);