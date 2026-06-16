#include "deformation_patches.h"
#include "components_info.h"
#include "tet_face_vids.h"
#include "mesh_from_filtered_faces.h"

// TODO: remove it
#include "utils/filesystem_utils.h"
#include "io/saveOBJ.h"

#include <map>
#include <set>
#include <queue>

static bool isAdjacent(const std::array<int, 3> &vertsF0,
                       const std::array<int, 3> &vertsF1)
{
    for(int i = 0; i < 3; ++i)
    {
        const int edgeF0[2] = SORTED_PAIR(vertsF0[i], vertsF0[(i + 1) % 3]);

        for(int j = 0; j < 3; ++j)
        {
            const int edgeF1[2] = SORTED_PAIR(vertsF1[j], vertsF1[(j + 1) % 3]);
            if(edgeF0[0] == edgeF1[0] && edgeF0[1] == edgeF1[1])
                return true;
        }
    }

    return false;
}

static void faceToFaceAdjacency(const Eigen::MatrixXi &T,
                                const std::vector<std::vector<int>> &adjV2T,
                                const TetFace &face,
                                std::vector<TetFace> &adjFaces)
{
    std::array<int, 3> faceVIDs;
    tetFaceVIDs(T, face, faceVIDs);

    for(int vid : faceVIDs)
    {
        const auto &adjTets = adjV2T.at(vid);
        for(int tet : adjTets)
        {
            if(tet == face.tetID)
                continue;

            for(int f = 0 ; f < 4; ++f)
            {
                const TetFace adjFace(tet, f);

                std::array<int, 3> adjFaceVIDs;
                tetFaceVIDs(T, adjFace, adjFaceVIDs);

                if(isAdjacent(faceVIDs, adjFaceVIDs))
                    adjFaces.push_back(adjFace);
            }
        }
    }
}

void computeCompDeformationPatches(int compID,
                                   const Eigen::MatrixXd &V, // TODO: remove
                                   const Eigen::MatrixXi &T,
                                   const std::vector<std::vector<int>>  &adjV2T,
                                   const ComponentsInfo   &compsInfo,
                                   const std::vector<int> &compsIterID,
                                   const bool             exportDebugFiles,
                                   CompDeformationPatches &compPatches)
{
    const int iterID = compsIterID.at(compID);
    const std::vector<TetFace> &faces        = compsInfo.compInterfaceFaces.at(compID);
    const std::vector<int>     &facesAdjComp = compsInfo.compInterfaceFacesAdjComp.at(compID);

    // TODO: improve this with a decent hash function and unordered_map
    std::map<TetFace, int> faces2AdjComps;
    for (int i = 0; i < faces.size(); ++i)
        faces2AdjComps[faces.at(i)] = facesAdjComp.at(i);

    // TODO: improve this with a decent hash function and unordered_map
    std::set<TetFace> toProcess;
    for (int i = 0; i < faces.size(); ++i)
    {
      const int adjCompID = faces2AdjComps[faces.at(i)];
      if (adjCompID >= 0 && compsIterID.at(adjCompID) >= iterID)
        toProcess.insert(faces.at(i));
    }

    auto BFS = [&T, &adjV2T, &toProcess, &faces2AdjComps](const TetFace &face,
                                                          const int patchAdjComp,
                                                          Patch &patch)
    {
        std::set<TetFace>   visited;
        std::queue<TetFace> queue;
      
        visited.insert(face);
        queue.push(face);
        while (!queue.empty())
        {
            const TetFace currFace = queue.front();
            queue.pop();
      
            const int currAdjComp = faces2AdjComps[currFace];
            if (patchAdjComp != currAdjComp)
                continue;
      
            patch.push_back(currFace);
      
            std::vector<TetFace> adjFaces;
            faceToFaceAdjacency(T, adjV2T, currFace, adjFaces);
      
            std::vector<TetFace> adjSurfFaces;
            for (const auto &f : adjFaces)
            {
                const auto query = faces2AdjComps.find(f);
                if (query != faces2AdjComps.end() && query->second >= 0)
                    adjSurfFaces.push_back(f);
            }
      
            for (const auto &adjFace : adjSurfFaces)
            {
                if (visited.count(adjFace) == 0 && faces2AdjComps[adjFace] >= 0)
                {
                    queue.push(adjFace);
                    visited.insert(adjFace);
                }
            }
        }
    };

    while(!toProcess.empty())
    {
        const TetFace &face = *toProcess.begin();
        toProcess.erase(toProcess.begin());

        const int patchAdjComp = faces2AdjComps[face];

        compPatches.patches.emplace_back();
        compPatches.patchAdjComp.push_back(patchAdjComp);
        BFS(face, patchAdjComp, compPatches.patches.back());

        printf("Processing interface %d - %d - %d #faces\n", compID, patchAdjComp, (int) compPatches.patches.back().size());

        /*if(exportDebugFiles)
        {
            Eigen::MatrixXd FV;
            Eigen::MatrixXi FT;
            extractSurfaceFromFilteredFaces(V, T, 
                                            compPatches.patches.back(),
                                            FV, FT);

            std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "deform_patch_" + STR(compID) + "_" + STR(patchAdjComp) + ".obj");
            fn = fs_utils::getUniqueFilename(fn);
            io::saveOBJ(fn.c_str(), FV, FT);
        }*/
    
        for (const TetFace &f : compPatches.patches.back())
            toProcess.erase(f);
    }
}

std::vector<CompDeformationPatches>
computeDeformationPatches(const Eigen::MatrixXi &T,
                          const Eigen::MatrixXd &V, // TODO: remove
                          const std::vector<std::vector<int>>  &adjV2T,
                          const ComponentsInfo   &compsInfo,
                          const std::vector<int> &compsIterID,
                          const bool exportDebugFiles)
{
    std::vector<CompDeformationPatches> allCompPatches(compsInfo.numComponents);

    for(int c = 0; c < compsInfo.numComponents; ++c)
        computeCompDeformationPatches(c, V, T, adjV2T,
                                      compsInfo,
                                      compsIterID,
                                      exportDebugFiles,
                                      allCompPatches.at(c));

    return allCompPatches;
}
