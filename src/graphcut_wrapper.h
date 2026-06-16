#pragma once

#include <graph_cut/GCoptimization.h>
#include <Eigen/Core>
#include <vector>

std::vector<int> graph_cut_wrap(const Eigen::MatrixXd &V,
                                const Eigen::MatrixXi &F,
                                const Eigen::MatrixXi &FF,
                                const int n_labels,
                                const std::vector<std::vector<unsigned int>> &feasible_region,
                                const std::vector<std::vector<double>>       &data_term,
                                GCoptimization::SmoothCostFnExtra   smooth_term,
                                void *smooth_data);
