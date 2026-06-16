#pragma once

#include "common_types.h"

#include <vector>
#include <unordered_set>
#include <Eigen/Geometry>

// smoothFactor: interpolant between current target and smooth normal
//              t_n = (1 - smoothFactor) * t_n + smoothFactor * smoothNormal
void smoothTargetNormals(const int    numIters,
                         const int    numRings,
                         const double smoothFactor,
                         const Eigen::MatrixXd &V, // REMOVE IT
                         const Eigen::MatrixXi &F, // REMOVE IT
                         const std::vector<std::vector<int>>  &adjV2F,
                         const Eigen::MatrixXi                &adjF2F,
                         const std::vector<bool>              &isTriOnActiveSet,
                         const std::vector<bool>              &isTriOnExtendedActiveSet,
                         const std::vector<bool>              &isTriFixed,
                         const std::vector<AccessibilityType> &triAccessibility,
                         const std::unordered_set<int>        &blockedTris,
                         std::vector<Eigen::Vector3d>         &targetNormals,
                         const char                           *baseFN,
                         std::unordered_set<int>              *smoothedTris=nullptr);
