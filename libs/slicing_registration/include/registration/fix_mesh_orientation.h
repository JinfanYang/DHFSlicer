#pragma once

#include <Eigen/Core>

void fixMeshOrientation(const Eigen::MatrixXd &V,
                        Eigen::MatrixXi &F);