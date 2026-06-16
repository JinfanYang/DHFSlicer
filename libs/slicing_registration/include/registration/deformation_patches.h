#pragma once

#include "common_types.h"
#include "components_info.h"
//
//#include <Eigen/Core>
#include <vector>

using Patch = std::vector<TetFace>;

struct CompDeformationPatches
{
    std::vector<Patch> patches;
    std::vector<int>   patchAdjComp;
};

std::vector<CompDeformationPatches> 
computeDeformationPatches(const Eigen::MatrixXi &T,
                          const Eigen::MatrixXd &V, // TODO: remove
                          const std::vector<std::vector<int>>  &adjV2T,
                          const ComponentsInfo   &compsInfo,
                          const std::vector<int> &compsIterID,
                          const bool exportDebugFiles);
