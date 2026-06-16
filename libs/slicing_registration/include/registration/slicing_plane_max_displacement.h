#pragma once

#include "common_types.h"

#include <Eigen/Core>
#include <vector>
#include <unordered_map>

struct ComponentsInfo;

std::unordered_map<int, double> 
maxDisplacementForSlicingVerts(const Eigen::MatrixXd &V,
                               const Eigen::MatrixXi &T,
                               const std::vector<TetFace> &slicingFaces,
                               const std::vector<int> &adjComps,
                               const std::unordered_map<int, Eigen::Vector3d> &vertsDispDir,
                               const ComponentsInfo &compInfo,
                               const int compID);
