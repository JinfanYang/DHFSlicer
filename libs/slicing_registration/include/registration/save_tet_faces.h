#pragma once

#include "common_types.h"

#include <Eigen/Core>
#include <vector>

bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &T,
             const std::vector<TetFace> &faces);
