#pragma once

#include <Eigen/Core>
#include <vector>

void vertexTetAdjacency(const int numVerts,
                        const Eigen::MatrixXi &T,
                        std::vector<std::vector<int>> &VT);
