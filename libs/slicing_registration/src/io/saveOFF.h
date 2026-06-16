#pragma once

#include <Eigen/core>
#include <vector>

namespace io
{
bool saveOFF(const char *fn,
             const std::vector<double> &vertices,
             const std::vector<int>    &triangles);

bool saveOFF(const char *fn,
             const std::vector<double> &vertices,
             const std::vector<int>    &triangles,
             const std::vector<int>    &filteredFaces);

bool saveOFF(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &F);

bool saveOFF(const char *fn,
             const Eigen::MatrixXd  &V,
             const Eigen::MatrixXi  &F,
             const std::vector<int> &filteredFaces);
};
