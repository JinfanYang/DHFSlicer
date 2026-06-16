#pragma once

#include <unordered_set>
#include <Eigen/Geometry>

// Verts to be smoothed. All the other will be considered
// hard constraints
void smoothMeshVerts(const int    numIters,
                     const double smoothFac,
                     const Eigen::MatrixXd &V,
                     const Eigen::MatrixXi &F,
                     const std::vector<std::vector<int>>  &adjV2V,
                     const std::unordered_set<int>        &verts,
                     Eigen::MatrixXd &newV);
