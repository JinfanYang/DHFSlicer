#pragma once

#include "common_types.h"

#include <Eigen/Core>
#include <array>

void tetFaceVIDs(const Eigen::MatrixXi &T,
                 const int tid,
                 const int f,
                 std::array<int, 3> &faceVIDs);

void tetFaceVIDs(const Eigen::MatrixXi &T,
                 const TetFace         &tetFace,
                 std::array<int, 3>    &faceVIDs);
