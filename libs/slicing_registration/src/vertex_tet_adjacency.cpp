#include "vertex_tet_adjacency.h"

void vertexTetAdjacency(const int numVerts,
                        const Eigen::MatrixXi &T,
                        std::vector<std::vector<int>> &VT)
{
    VT.clear();
    VT.resize(numVerts);

    for(int fi = 0; fi < T.rows(); ++fi)
    {
        for(int i = 0; i < 4; ++i)
        {
            const int vid = T(fi, i);
            VT[vid].push_back(fi);
        }
    }
}
