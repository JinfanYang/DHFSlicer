#pragma once

#include <Eigen/Core>
#include <array>
#include <map>
#include <unordered_set>

struct TetFace;
struct ComponentsInfo;

std::unordered_set<int>
extractVerticesOnPatchBoundary(const Eigen::MatrixXd &V, const Eigen::MatrixXi &T, // TODO: remove V
                               const std::vector<std::vector<int>> &adjV2T,
                               const std::vector<int> &labels,
                               const ComponentsInfo   &compInfo,
                               const std::vector<TetFace> &patchFaces,
                               const std::map<TetFace, std::pair<int, int>> &facesToAdjComps,
                               const int compID,
                               const int adjCompID);
