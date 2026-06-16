#include "patch_boundary_vertices.h"
#include "common_types.h"
#include "tet_face_vids.h"
#include "components_info.h"

// TODO: temp
#include "mesh_from_filtered_faces.h"
#include "io/saveOBJ.h"
#include "utils/filesystem_utils.h"

std::unordered_set<int>
extractVerticesOnPatchBoundary(const Eigen::MatrixXd &V,
                               const Eigen::MatrixXi &T,
                               const std::vector<std::vector<int>> &adjV2T,
                               const std::vector<int> &labels,
                               const ComponentsInfo   &compInfo,
                               const std::vector<TetFace> &patchFaces,
                               const std::map<TetFace, std::pair<int, int>> &facesToAdjComps,
                               const int compID,
                               const int adjCompID)
{
    std::pair<int, int> patchComps = SORTED_PAIR(compID, adjCompID);

    std::unordered_set<int> boundaryVerts;

    std::vector<TetFace> boundaryPatchFaces;

    for(const auto &face : patchFaces)
    {
        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);

        // collect all vertices that lie on the slicing plane border
        for(int vid : faceVIDs)
            if(compInfo.sideVIDs.count(vid) > 0)
                boundaryVerts.insert(vid);

        // collect all vertices that lie on the boundary between this patch and another. 
        for(int vid : faceVIDs)
        {
            const auto &adjTets = adjV2T.at(vid);
            for(int tet : adjTets)
            {
                for(int f = 0; f < 4; ++f)
                {
                    TetFace currFace(tet, f);

                    auto query = facesToAdjComps.find(currFace);
                    if(query == facesToAdjComps.end())
                        continue;

                    const int comp0 = query->second.first;
                    const int comp1 = query->second.second;

                    // Ignoring boundary vertices
                    if(comp1 < 0)
                        continue;

                    std::pair<int, int> faceComps = SORTED_PAIR(comp0, comp1);
                    if(patchComps != faceComps)
                    {
                        boundaryPatchFaces.push_back(currFace);
                        boundaryVerts.insert(vid);
                        break;
                    }
                }
            }
        }
    }

    /*{
        Eigen::MatrixXd sV;
        Eigen::MatrixXi sF;
        extractSurfaceFromFilteredFaces(V, T, boundaryPatchFaces, sV, sF);

        std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "other_patch_faces.obj");
        io::saveOBJ(fn.c_str(), sV, sF);
    }*/

    return boundaryVerts;
}
