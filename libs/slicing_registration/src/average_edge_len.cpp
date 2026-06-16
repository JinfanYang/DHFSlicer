#include "average_edge_len.h"

double computeAverageEdgeLength(const Eigen::MatrixXd   &V,
                                const Eigen::MatrixXi   &F,
                                const std::vector<bool> &filterFaces)
{
    // Compute the average edge length among all non-fixed triangles
    int den = 0;
    double avgEdgeLen = 0.0;
#pragma omp parallel for reduction(+: avgEdgeLen) reduction(+: den)
    for (int i = 0; i < F.rows(); ++i)
    {
        if (!filterFaces.at(i))
            continue;
    
        const Eigen::Vector3d &v0 = V.row(F(i, 0));
        const Eigen::Vector3d &v1 = V.row(F(i, 1));
        const Eigen::Vector3d &v2 = V.row(F(i, 2));
    
        avgEdgeLen += (v1 - v0).norm();
        avgEdgeLen += (v2 - v0).norm();
        avgEdgeLen += (v2 - v1).norm();
        den += 3;
    }
    
    if(den == 0)
        return 0.0;
    else
        return avgEdgeLen / den;
}
