#include "laplacian_smooth.h"
#include <unordered_map>

static void applySmoothIteration(const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &F,
                                 const std::vector<std::vector<int>> &adjV2V,
                                 const double smoothFac,
                                 std::unordered_map<int, Eigen::Vector3d> &newPos)
{
    const std::unordered_map<int, Eigen::Vector3d> iniPos = newPos;
    for(const auto &pair : iniPos)
    {
        const int vid = pair.first;
        const Eigen::Vector3d &coord = pair.second;

        Eigen::Vector3d avgPos(0.0, 0.0, 0.0);

        const auto &adjVerts = adjV2V.at(vid);
        for(const int adjVID : adjVerts)
        {
            auto query = newPos.find(adjVID);
            if(query != newPos.end())
                avgPos += query->second;
            else
                avgPos += V.row(adjVID);
        }

        avgPos /= adjVerts.size();
        const Eigen::Vector3d dispVec = avgPos - coord;
        newPos.at(vid) = coord + dispVec * smoothFac;
    }
}

void smoothMeshVerts(const int numIters,
                     const double smoothFac,
                     const Eigen::MatrixXd &V,
                     const Eigen::MatrixXi &F,
                     const std::vector<std::vector<int>> &adjV2V,
                     const std::unordered_set<int>        &verts,
                     Eigen::MatrixXd &newV)
{
    std::unordered_map<int, Eigen::Vector3d> currPos;
    for(int vid : verts)
        currPos.insert({vid, V.row(vid)});

    for(int i = 0; i < numIters; ++i)
        applySmoothIteration(V, F, adjV2V, smoothFac, currPos);

    newV = V;
    for(const auto &pair : currPos)
        newV.row(pair.first) = pair.second;
}
