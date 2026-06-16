#ifndef GCO_WRAPPER
#define GCO_WRAPPER

#include <graph_cut/GCoptimization.h>
#include <igl/edge_topology.h>


std::vector<int> graph_cut_wrapper(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int n_labels,
	Eigen::MatrixXi & data_cost,
	GCoptimization::SmoothCostFnExtra smooth_term
);

#endif // !GCO_WRAPPER

