#pragma once

#include "common_types.h"

#include <Eigen/Geometry>
#include <vector>

typedef std::vector<int> ActiveSetPatch;
// TODO: delete V
std::vector<ActiveSetPatch> getActiveSetPatches(const Eigen::MatrixXi   &F,
                                                const Eigen::MatrixXi   &adjF2F,
                                                const std::vector<bool> &isTriOnActiveSet,
                                                const std::vector<AccessibilityType> *isTriAccessible=nullptr);

int computeActiveSetPatchSize(const Eigen::MatrixXi   &F,
                              const Eigen::MatrixXi   &adjF2F,
                              const std::vector<bool> &isTriOnActiveSet,
                              const std::vector<AccessibilityType> *isTriAccessible, // if null, this info is ignored
                              const ActiveSetPatch    &patch);

std::vector<int> computeActiveSetPatchesSize(const Eigen::MatrixXi   &F,
                                             const Eigen::MatrixXi   &adjF2F,
                                             const std::vector<bool> &isTriOnActiveSet,
                                             const std::vector<AccessibilityType> *isTriAccessible, // if null, this info is ignored
                                             const std::vector<ActiveSetPatch> &patches);
