#pragma once 

#include <Eigen/Core>
#include <vector>

double computeAverageEdgeLength(const Eigen::MatrixXd   &V,
                                const Eigen::MatrixXi   &F,
                                const std::vector<bool> &filterFaces);