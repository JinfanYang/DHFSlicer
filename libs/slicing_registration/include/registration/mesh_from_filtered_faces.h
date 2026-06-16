#pragma once

#include "tet_face.h"

#include <Eigen/Core>
#include <vector>

void extractSurfaceFromFilteredFaces(const Eigen::MatrixXd &V,
                                     const Eigen::MatrixXi &T,
                                     const std::vector<TetFace> &filteredFaces,
                                     Eigen::MatrixXd &FV,
                                     Eigen::MatrixXi &FT);

void extractSurfaceFromFilteredFaces(const Eigen::MatrixXd &V,
                                     const Eigen::MatrixXi &T,
                                     const std::vector<TetFace> &filteredFaces,
                                     const std::vector<bool>    &flipFaces,
                                     Eigen::MatrixXd &FV,
                                     Eigen::MatrixXi &FT);