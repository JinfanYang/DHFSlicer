#pragma once

#include <Eigen/Core>

void applyMidpointSubdivision(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &F,
                              const double maxEdgeLen,
                              Eigen::MatrixXd &NV,
                              Eigen::MatrixXi &NF);