#include "midpoint_subdivision.h"
#include <igl/edge_lengths.h>
#include <vector>
#include <map>

#define SORTED_PAIR(i, j) {std::min(i, j), std::max(i, j)}

double getMaxEdgeLength(const Eigen::MatrixXd &V,
                        const Eigen::MatrixXi &F)
{
    double maxLen = 0.0;

    for(int i = 0; i < F.rows(); ++i)
    {
        for(int e = 0; e < 3; ++e)
        {
            const int v0 = F(i, e);
            const int v1 = F(i, (e + 1) % 3);

            double len = (V.row(v0) - V.row(v1)).norm();
            if(len > maxLen)
                maxLen = len;
        }
    }

    return maxLen;
}

void applyMidpointSubdivisionIteration(const Eigen::MatrixXd &V,
                                       const Eigen::MatrixXi &F,
                                       Eigen::MatrixXd &NV,
                                       Eigen::MatrixXi &NF)
{
    std::map<std::pair<int, int>, int> midVertexID;
    std::vector<Eigen::Vector3d> midVertexPos;

    NF.resize(F.rows() * 4, 3);
    for(int f = 0; f < F.rows(); ++f)
    {
        const int vid0 = F(f, 0);
        const int vid1 = F(f, 1);
        const int vid2 = F(f, 2);

        std::pair<int, int> edges[3] = {
            SORTED_PAIR(vid0, vid1),
            SORTED_PAIR(vid1, vid2),
            SORTED_PAIR(vid2, vid0),
        };

        int edgesMidVert[3];
        for(int e = 0; e < 3; ++e)
        {
            int midVID = -1;

            auto query = midVertexID.find(edges[e]);
            if(query == midVertexID.end())
            {
                midVID = (int) midVertexPos.size() + V.rows();
                midVertexID.insert({edges[e], midVID});
                midVertexPos.push_back((V.row(edges[e].first) + V.row(edges[e].second)) * 0.5);
            }
            else
                midVID = query->second;

            edgesMidVert[e] = midVID;
        }

        NF.row(f * 4 + 0) << vid0, edgesMidVert[0], edgesMidVert[2];
        NF.row(f * 4 + 1) << edgesMidVert[0], vid1, edgesMidVert[1];
        NF.row(f * 4 + 2) << edgesMidVert[1], vid2, edgesMidVert[2];
        NF.row(f * 4 + 3) << edgesMidVert[0], edgesMidVert[1], edgesMidVert[2];
    }

    NV.resize(V.rows() + midVertexPos.size(), 3);
    NV.block(0, 0, V.rows(), 3) = V;
    for(int i = 0; i < midVertexPos.size(); ++i)
        NV.row(V.rows() + i) = midVertexPos.at(i);

    double currMaxLen = getMaxEdgeLength(NV, F);
    printf("    currMaxLen  : %f\n", currMaxLen);
}

void applyMidpointSubdivision(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &F,
                              const double maxEdgeLen,
                              Eigen::MatrixXd &NV,
                              Eigen::MatrixXi &NF)
{
    // TODO: avoid these copies
    NV = V;
    NF = F;

    int iter = 0;
    do
    {
        double currMaxLen = getMaxEdgeLength(NV, NF);
        printf("Midpoint Subdivision... Iteration %d\n", iter++);
        printf("    targetMaxLen: %f\n", maxEdgeLen);
        printf("    currMaxLen  : %f\n", currMaxLen);
        if(currMaxLen <= maxEdgeLen)
            break;
         
        Eigen::MatrixXd refV;
        Eigen::MatrixXi refF;
        applyMidpointSubdivisionIteration(NV, NF, refV, refF);

        // TODO: avoid these copies
        NV = refV;
        NF = refF;
    } while(true);
}
