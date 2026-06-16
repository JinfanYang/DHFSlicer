#pragma once

#include "common_types.h"
#include "deformation_patches.h"
#include "components_info.h"

#include <Eigen/Core>
#include <vector>
#include <unordered_map>

struct ComponentsInfo;

void projectSlicingVerticesOntoPlanes(Eigen::MatrixXd       &V,
                                      const Eigen::MatrixXi &T,
                                      const ComponentsInfo &compsInfo,
                                      const std::vector<CompDeformationPatches> &allCompPatches,
                                      const std::vector<Eigen::Vector3d> &slicesDir,
                                      const std::vector<int> &slicesIterID);
