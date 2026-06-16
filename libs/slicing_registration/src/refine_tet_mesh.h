#pragma once

#include <Eigen/Core>
#include <vector>
#include <string>

void refineTetMesh(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &T,
                   const Eigen::MatrixXi &TT,
                   const Eigen::MatrixXi &TTi,
                   const std::vector<int> &labels,
                   const double idealEdgeLen,
                   const std::string &outFN);
