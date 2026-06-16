#include "graphcut_wrapper.h"
#include <iostream>

// Wrapper inspired in the graph_cut_wrapper from cinolib
// https://github.com/mlivesu/cinolib/blob/49b3042ace72c23bce9a0deb2782957616510f6c/include/cinolib/graph_cut_wrap.cpp
std::vector<int> graph_cut_wrap(const Eigen::MatrixXd &V,
                                const Eigen::MatrixXi &F,
                                const Eigen::MatrixXi &FF,
                                const int n_labels,
                                const std::vector<std::vector<unsigned int>> &feasible_region,
                                const std::vector<std::vector<double>>       &data_term,
                                GCoptimization::SmoothCostFnExtra   smooth_term,
                                void *smooth_data)
{
  std::vector<int> labels(F.rows(), -1);

  try
  {
    GCoptimizationGeneralGraph *gc = new GCoptimizationGeneralGraph(F.rows(), n_labels);

    // set graph connectivity
    for (int tri = 0; tri < F.rows(); ++tri)
    {
        for(int i = 0; i < 3; ++i)
        {
            const int nbr = FF(tri, i);
            if(tri > nbr)
                gc->setNeighbors(tri, nbr);
        }
    }

    // set data terms
    assert(feasible_region.size() == (size_t)n_labels);
    for (int label = 0; label < n_labels; ++label)
    {
      int count = 0;
      GCoptimization::SparseDataCost *data = new GCoptimization::SparseDataCost[feasible_region.at(label).size()];

      for (int i = 0; i < feasible_region.at(label).size(); ++i)
      {
        GCoptimization::SparseDataCost record;
        record.site = feasible_region.at(label).at(i);
        record.cost = data_term.at(label).at(i);
        assert(record.cost >= 0);
        data[count++] = record;
      }

      gc->setDataCost(label, data, count);
      delete[] data;
    }

    gc->setSmoothCost(smooth_term, smooth_data);
    double energy = gc->swap(-1);

    std::cout << "graph cut energy: " << energy << std::endl;

    for (int tri = 0; tri < F.rows(); ++tri)
      labels.at(tri) = gc->whatLabel(tri);
  }
  catch (GCException e)
  {
      std::runtime_error("!!!GRAPH-CUT EXCEPTION!!!\nCheck logfile\n");
  }

  return labels;
}