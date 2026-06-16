#pragma once

#include "common_types.h"

#include <Eigen/Core>
#include <array>

double tetFaceArea(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &T,
                   const TetFace         &tetFace);