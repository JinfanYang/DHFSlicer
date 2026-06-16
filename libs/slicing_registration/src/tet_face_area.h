#pragma once

#include "tet_face.h"

#include <Eigen/Core>
#include <array>

double tetFaceArea(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &T,
                   const TetFace         &tetFace);