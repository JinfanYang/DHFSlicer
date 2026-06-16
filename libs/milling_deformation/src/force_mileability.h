#pragma once

#include "common_types.h"

#include <Eigen/Geometry>
#include <unordered_set>
#include <vector>
#include <functional>

#define ENABLE_DEBUG_DATA

using AccessibilityFunc = std::function<std::vector<AccessibilityType>(const Eigen::MatrixXd &V,
                                                                       const Eigen::MatrixXi &F,
                                                                       const Eigen::Vector3d &dir,
                                                                       const bool useHighAccuracy,
                                                                       const int iteration)>;

// TODO: create new function to reuse adjacency information
// debugFolder: specifies where debugging files must be stored. 
//              To prevent debugging information from being generated,
//              just pass a null pointer
Eigen::MatrixXd forceMileability(const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &F,
                                 const std::vector<std::vector<int>> &adjV2V,
                                 const std::vector<std::vector<int>> &adjV2F,
                                 const Eigen::MatrixXi               &adjF2F,
                                 const std::unordered_set<int>       &hardConstraints,
                                 const AccessibilityFunc             &accessibilityFunc,
                                 const Eigen::Vector3d               &millingDir,
                                 const int   maxNumIterations,
                                 const char *outFolder = nullptr,
                                 const char *modelName = nullptr,
                                 const char *debugFolder = nullptr);
