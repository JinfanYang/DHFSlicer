#pragma once

#include "tet_face.h"

#include <Eigen/Core>
#include <array>

Eigen::Vector3d tetFaceNormal(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const int tid,
                              const int fid);

Eigen::Vector3d tetFaceNormal(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const TetFace         &tetFace);