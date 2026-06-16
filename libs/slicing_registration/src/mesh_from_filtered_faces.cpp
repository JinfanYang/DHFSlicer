#include "mesh_from_filtered_faces.h"
#include "tet_face_vids.h"
#include "tet_barycenter.h"
#include <unordered_map>

const int TET_FACES_TEMPLATE[4][3] = 
{
    {0, 1, 2},
    {0, 1, 3},
    {1, 2, 3},
    {2, 0, 3},
};

bool faceHasIncorrectOrientation(const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &T,
                                 const TetFace &tetFace)
{
    std::array<int, 3> faceVIDs;
    tetFaceVIDs(T, tetFace, faceVIDs);

    const Eigen::Vector3d &v0 = V.row(faceVIDs[0]);
    const Eigen::Vector3d &v1 = V.row(faceVIDs[1]);
    const Eigen::Vector3d &v2 = V.row(faceVIDs[2]);

    // Compute face normal
    Eigen::Vector3d normal = (v1 - v0).cross(v2 - v0);

    // Ensure the normal is points outwards the tet's barycenter
    const Eigen::Vector3d tetBC = tetBarycenter(V, T, tetFace.tetID);
    const Eigen::Vector3d faceCentroid = (v0 + v1 + v2) / 3.0;

    Eigen::Vector3d outwardsDIR = faceCentroid - tetBC; 

    if(normal.dot(outwardsDIR) < 0.0)
        return true;
    else
        return false;
}

void extractSurfaceFromFilteredFaces(const Eigen::MatrixXd &V,
                                     const Eigen::MatrixXi &T,
                                     const std::vector<TetFace> &filteredFaces,
                                     const std::vector<bool>    &flipFaces,
                                     Eigen::MatrixXd &FV,
                                     Eigen::MatrixXi &FT)
{
    std::unordered_map<int, int> oldToNewVIDs;

    FT.resize(filteredFaces.size(), 3);
    for(int t = 0; t < filteredFaces.size(); ++t)
    {
        const TetFace &tetFace = filteredFaces.at(t);

        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, tetFace, faceVIDs);

        if(flipFaces.at(t))
            std::reverse(faceVIDs.begin(), faceVIDs.end());

        for(int i = 0; i < 3; ++i)
        {
            const int oldVID = faceVIDs[i];
            int newVID = -1;

            auto query = oldToNewVIDs.find(oldVID);
            if(query != oldToNewVIDs.end())
            {
                newVID = query->second;
            }
            else
            {
                newVID = (int) oldToNewVIDs.size();
                oldToNewVIDs[oldVID] = newVID;
            }

            FT(t, i) = newVID;
        }
    }

    FV.resize(oldToNewVIDs.size(), 3);
    for(const auto &pair : oldToNewVIDs)
    {
        const int oldVID = pair.first;
        const int newVID = pair.second;
    
        FV.row(newVID) = V.row(oldVID);
    }
}

void extractSurfaceFromFilteredFaces(const Eigen::MatrixXd &V,
                                     const Eigen::MatrixXi &T,
                                     const std::vector<TetFace> &filteredFaces,
                                     Eigen::MatrixXd &FV,
                                     Eigen::MatrixXi &FT)
{
    std::vector<bool> flipFaces(filteredFaces.size(), false);
    extractSurfaceFromFilteredFaces(V, T, filteredFaces, flipFaces, FV, FT);
}