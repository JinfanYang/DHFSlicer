#pragma once

#include <Eigen/Core>
#include <vector>

void adjacencyList(int numVerts,
                   const Eigen::MatrixXi &T,
                   std::vector<std::vector<int>> &adjV2V);

