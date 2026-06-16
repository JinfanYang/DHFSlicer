#pragma once

#include "../tet_face.h"

#include <Eigen/Core>
#include <vector>

namespace io
{
bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &T,
             const std::vector<TetFace> &faces);
};
