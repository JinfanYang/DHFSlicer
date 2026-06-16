#include "adjacency_list.h"
#include "tet_face_vids.h"

// Code based on LibIGL adjacencyList
void adjacencyList(int numVerts,
                   const Eigen::MatrixXi &T,
                   std::vector<std::vector<int>> &adjV2V)
{
    adjV2V.clear();
    adjV2V.resize(numVerts);

    std::array<int, 3> faceVIDS;
    for(int t = 0; t < T.rows(); ++t)
    {
        for(int f = 0; f < 4; ++f)
        {
            tetFaceVIDs(T, t, f, faceVIDS);

            for(int i = 0; i < 3; ++i)
            {
                int edgeV0 = faceVIDS[i];
                int edgeV1 = faceVIDS[(i + 1) % 3];

                adjV2V.at(edgeV0).push_back(edgeV1);
                adjV2V.at(edgeV1).push_back(edgeV0);
            }
        }
    }

    // Remove duplicates
    for (int i = 0; i < numVerts; ++i)
    {
        std::sort(adjV2V[i].begin(), adjV2V[i].end());
        adjV2V[i].erase(std::unique(adjV2V[i].begin(), adjV2V[i].end()), adjV2V[i].end());
    }
}
