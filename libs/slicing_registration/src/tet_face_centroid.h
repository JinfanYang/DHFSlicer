#pragma once

#include <Eigen/Core>

struct TetFace;

Eigen::Vector3d tetFaceCentroid(const Eigen::MatrixXd &V,
                                const Eigen::MatrixXi &T,
                                const TetFace &face);
