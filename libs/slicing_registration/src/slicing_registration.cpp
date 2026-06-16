#include "slicing_registration.h"
#include "common_types.h"
#include "components_info.h"
#include "tet_face_vids.h"
#include "tet_barycenter.h"
#include "vertex_tet_adjacency.h"
#include "adjacency_list.h"
//#include "face_face_adjacency.h" // TODO: uncomment it
#include "deformation_patches.h"
#include "bounding_box.h"
#include "patch_boundary_vertices.h"
#include "segment_utils.h"
#include "slicing_plane_max_displacement.h"
#include "patch_info.h"

#include <igl/adjacency_list.h>

// TODO: remove it
#include <fstream>
#include "io/saveOBJ.h"
#include "utils/filesystem_utils.h"
#include "io/save_tet_faces.h"
#include "mesh_from_filtered_faces.h"
#include <iostream>
#include "tet_face_centroid.h"
#include "tet_face_area.h"

#include <Eigen/Geometry>
#include <set>
#include <map>
#include <unordered_map>
#include <unordered_set>
#include <queue>
#include <vector>
#include <numeric>

using namespace reg;

using Patch = std::vector<TetFace>;

struct ProcessingData
{
    ProcessingData(const Eigen::MatrixXd  &verts,
                   Eigen::MatrixXd        &wavedVerts,
                   const Eigen::MatrixXi  &tets,
                   const std::vector<int> &compsIter,
                   const std::vector<int> &tetLabels,
                   const std::vector<Eigen::Vector3d> &compSlicingDirs,
                   const ComponentsInfo &info)
    : origV(verts), wavedV(wavedVerts), T(tets),
      compIterID(compsIter), labels(tetLabels),
      slicingDir(compSlicingDirs), compInfo(info){};

    const Eigen::MatrixXd &origV;
    const Eigen::MatrixXi &T;
    const std::vector<int> &compIterID;
    const std::vector<int> &labels;
    const std::vector<Eigen::Vector3d> &slicingDir;

    // It stores the vertices after reprojecting them to the interfaces planes
    Eigen::MatrixXd V;
    Eigen::MatrixXd &wavedV;

    std::vector<std::vector<int>> adjV2T;
    std::vector<std::vector<int>> adjV2V;

    const ComponentsInfo &compInfo;
    std::vector<std::vector<Patch>> compPatches;
    std::vector<std::vector<std::vector<int>>> compPatchesAdjComp;
    std::vector<std::vector<std::unordered_map<int, Eigen::Vector3d>>> compPatchesAdjCompNormal;
    std::vector<std::vector<std::unordered_map<int, Eigen::Vector3d>>> compPatchesVertDisplacementDir;

    // For each slicing face, it stores its two adjcent components
    std::map<TetFace, std::pair<int, int>> slicingFace2Comps;
};

void exportSlices(const Eigen::MatrixXd &fixedV,
                  const Eigen::MatrixXi &T,
                  const ComponentsInfo &compInfo,
                  const std::string &suffix)
{
    for(int c = 0; c < compInfo.numComponents; ++c)
    {
        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(fixedV, T, 
                                        compInfo.compInterfaceFaces.at(c), FV, FT);

        std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "slice_" + STR(c) + "_" + suffix + ".obj");
        io::saveOBJ(fn.c_str(), FV, FT);
    }
}

void exportWavedSlices(const Eigen::MatrixXd &V,
                       const Eigen::MatrixXi &T,
                       const ComponentsInfo  &compsInfo,
                       const std::string &outFolder,
                       const std::string &suffix)
{
    for(int c = 0; c < compsInfo.numComponents; ++c)
    {
        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(V, T, compsInfo.compInterfaceFaces.at(c), FV, FT);

        std::string fn = fs_utils::joinPath(outFolder, "slice_" + STR(c) + "_waved_" + suffix + ".obj");
        io::saveOBJ(fn.c_str(), FV, FT);
    }
}

void exportDeformationPatches(const Eigen::MatrixXd &fixedV,
                              const Eigen::MatrixXi &T,
                              const ComponentsInfo &compInfo,
                              const std::vector<std::vector<std::vector<TetFace>>> &compPatches,
                              const std::vector<std::vector<std::vector<int>>> &compPatchesAdjComp,
                              const std::string &suffix)
{
    for(int c = 0; c < compInfo.numComponents; ++c)
    {
        for(int p = 0; p < compPatches.at(c).size(); ++p)
        {
            const auto &faces = compPatches.at(c).at(p);

            std::unordered_set<int> adjComps(compPatchesAdjComp.at(c).at(p).begin(), 
                                             compPatchesAdjComp.at(c).at(p).end());

            Eigen::MatrixXd FV;
            Eigen::MatrixXi FT;
            extractSurfaceFromFilteredFaces(fixedV, T, faces, FV, FT);

            std::string fn  = "slice_" + STR(c) + "_";
                        fn += "patch_" + STR(p) + "_";
                        fn += "adj_to_" + STR(*adjComps.begin()) + suffix + "_.obj";

            fn = fs_utils::joinPath(RegistrationData::TempFolder(), fn);
            io::saveOBJ(fn.c_str(), FV, FT);
        }
    }
}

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

void faceToFaceAdjacency(const Eigen::MatrixXi &T,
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

double computePatchesAverageEdgeLength(const Eigen::MatrixXd &V, 
                                       const Eigen::MatrixXi &T,
                                       const std::vector<std::vector<Patch>> &compPatches)
{
    double avgLengh = 0.0;
    int    numEdges = 0;
    for(int c = 0; c < compPatches.size(); ++c)
    {
        for(int p = 0; p < compPatches.at(c).size(); ++p)
        {
            const auto &patch = compPatches.at(c).at(p);
            for(const auto &tetFace : patch)
            {
                std::array<int, 3> faceVIDs;
                tetFaceVIDs(T, tetFace, faceVIDs);

                avgLengh += (V.row(faceVIDs[0]) - V.row(faceVIDs[1])).norm();
                avgLengh += (V.row(faceVIDs[1]) - V.row(faceVIDs[2])).norm();
                avgLengh += (V.row(faceVIDs[2]) - V.row(faceVIDs[0])).norm();
                numEdges += 3;
            }
        }
    }

    return avgLengh / numEdges;
}

void computeDeformationPatches(ProcessingData &data,
                               const int compID)
{
    const std::vector<TetFace> &compFaces         = data.compInfo.compInterfaceFaces.at(compID);
    const std::vector<int>     &compFacesAdjComps = data.compInfo.compInterfaceFacesAdjComp.at(compID);

    std::vector<Patch> &patches = data.compPatches.at(compID);
    std::vector<std::vector<int>> &patchesAdjComps = data.compPatchesAdjComp.at(compID);

    const int currSliceIterID = data.compIterID.at(compID);

    // TODO: improve this with a decent hash function and unordered_map
    std::map<TetFace, int> compFaces2AdjComps;
    for(int i = 0; i < compFaces.size(); ++i)
        compFaces2AdjComps[compFaces.at(i)] = compFacesAdjComps.at(i);

    // TODO: improve this with a decent hash function and unordered_map
    std::set<TetFace> toProcess;
    for(int i = 0; i < compFaces.size(); ++i)
    {
        const int compID = compFaces2AdjComps[compFaces.at(i)];
        if(compID >= 0 && data.compIterID.at(compID) >= currSliceIterID)
            toProcess.insert(compFaces.at(i));
    }

    auto BFS = [&data, &toProcess, &compFaces2AdjComps](const TetFace        &face,
                                                        std::vector<TetFace> &patch,
                                                        std::vector<int>     &patchAdjComp)
    {
        const int sourceAdjComp = compFaces2AdjComps[face];

        std::set<TetFace>   visited;
        std::queue<TetFace> queue;

        visited.insert(face);
        queue.push(face);
        while(!queue.empty())
        {
            const TetFace currFace = queue.front();
            queue.pop();

            const int currAdjComp = compFaces2AdjComps[currFace];
            if(sourceAdjComp != currAdjComp)
                continue;

            patch.push_back(currFace);
            patchAdjComp.push_back(compFaces2AdjComps[currFace]);

            std::vector<TetFace> adjFaces;
            faceToFaceAdjacency(data.T, data.adjV2T, currFace, adjFaces);

            std::vector<TetFace> adjSurfFaces;
            for(const auto &f : adjFaces)
            {
                const auto query = compFaces2AdjComps.find(f);
                if(query != compFaces2AdjComps.end() && query->second >= 0)
                    adjSurfFaces.push_back(f);
            }

            for(const auto &adjFace : adjSurfFaces)
            {
                if(visited.count(adjFace) == 0 && compFaces2AdjComps[adjFace] >= 0)
                {
                    queue.push(adjFace);
                    visited.insert(adjFace);
                }
            }
        }
    };

    patches.clear();
    patchesAdjComps.clear();
    while(!toProcess.empty())
    {
        const TetFace &face = *toProcess.begin();
        toProcess.erase(toProcess.begin());

        patches.emplace_back();
        patchesAdjComps.emplace_back();
        BFS(face, patches.back(), patchesAdjComps.back());

        for(const TetFace &f : patches.back())
            toProcess.erase(f);
    }
}

// The output normal is not normalized
Eigen::Vector3d getFaceOutwardNormal(const Eigen::MatrixXd &V,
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
    //normal.normalize();

    // Ensure the normal is points outwards the tet's barycenter
    const Eigen::Vector3d tetBC = tetBarycenter(V, T, tetFace.tetID);
    const Eigen::Vector3d faceCentroid = (v0 + v1 + v2) / 3.0;

    Eigen::Vector3d outwardsDIR = faceCentroid - tetBC; 
    //outwardsDIR.normalize();

    if(normal.dot(outwardsDIR) < 0.0)
        normal *= -1.0;

    return normal;
}

// TODO: this can be removed. We can reuse the data used when projecting vertices onto slicing planes
void computePatchesCommonNormals(ProcessingData &data)
{
    const int numComps = data.compInfo.numComponents;

    data.compPatchesAdjCompNormal.resize(numComps);
    
    // Each patch is adjacent to a group of components. For each pair of patch and adjacent
    // component, there is a different slicing plane. This function computes the centroid and
    // the normal of these slicing planes
    for(int c = 0; c < numComps; ++c)
    {
        const int numPatches = (int) data.compPatches.at(c).size();

        data.compPatchesAdjCompNormal.at(c).resize(numPatches);
            
        for(int p = 0; p < numPatches; ++p)
        {
            const auto &patch       = data.compPatches.at(c).at(p);
            const auto &faceAdjComp = data.compPatchesAdjComp.at(c).at(p);

            std::unordered_map<int, Eigen::Vector3d> &adjCompNormal = data.compPatchesAdjCompNormal.at(c).at(p);
            std::unordered_map<int, double> sumFacesAreaPerAdjComp;

            adjCompNormal.clear();

            for(int f = 0; f < patch.size(); ++f)
            {
                const TetFace &face   = patch.at(f);
                const int     adjComp = faceAdjComp.at(f);

                double area = tetFaceArea(data.V, data.T, face);
                Eigen::Vector3d n = getFaceOutwardNormal(data.V, data.T, face);
                n.normalize();

                if(adjCompNormal.find(adjComp) == adjCompNormal.end())
                {
                    adjCompNormal         .insert({adjComp, n * area});
                    sumFacesAreaPerAdjComp.insert({adjComp, area});
                }
                else
                {
                    adjCompNormal         [adjComp] += n * area;
                    sumFacesAreaPerAdjComp[adjComp] += area;
                }
            }

            for(auto &pair : sumFacesAreaPerAdjComp)
            {
                const int    adjComp = pair.first;
                const double sumArea = pair.second;

                adjCompNormal[adjComp].normalize();
            }
        }
    }
}

// For each component it stores the list deformation patches (faces)
// and its adjacent components
void computeAllDeformationPatches(ProcessingData &data)
{
    const int numComps = data.compInfo.numComponents;
    data.compPatches.resize(numComps);
    data.compPatchesAdjComp.resize(numComps);

    for(int c = 0; c < numComps; ++c)
    {
        computeDeformationPatches(data, c);

        const int iterID = data.compIterID.at(c);
        const int numPatches = (int) data.compPatches.at(c).size();

        printf("Component %d (iter %d) - %d #patches\n", c, iterID, numPatches);
        for(int i = 0; i < data.compPatches.at(c).size(); ++i)
        {
            std::unordered_set<int> adjComps(data.compPatchesAdjComp.at(c).at(i).begin(), 
                                             data.compPatchesAdjComp.at(c).at(i).end());

            int adjCompsI = 0;
            for(int adjComp : adjComps)
            {
                const int adjIterID = data.compIterID.at(adjComp);
                printf("    %d/%d: interface with slice %d (Iter %d)\n", adjCompsI, (int) adjComps.size(), adjComp, adjIterID);
                adjCompsI++;
            }
        }
    }

    for(int c = 0; c < numComps; ++c)
    {
        const int numPatches = (int) data.compPatches.at(c).size();

        for(int p = 0; p < numPatches; ++p)
        {
            const auto &faces    = data.compPatches.at(c).at(p);
            const auto &adjComps = data.compPatchesAdjComp.at(c).at(p);

            for(int f = 0; f < faces.size(); ++f)
            {
                const TetFace &face = faces.at(f);
                const int &adjComp  = adjComps.at(f);

                data.slicingFace2Comps.insert({face, {c, adjComp}});
            }
        }
    }

    // TODO: can be removed from once fTetWild gives us better slicing planes.
    computePatchesCommonNormals(data);
}

void computeVerticesDisplacementDirections(ProcessingData &data)
{
    const int numComps = data.compInfo.numComponents;

    data.compPatchesVertDisplacementDir.resize(numComps);

    for(int c = 0; c < numComps; ++c)
    {
        const int numPatches = (int) data.compPatches.at(c).size();
        data.compPatchesVertDisplacementDir.at(c).resize(numPatches);
            
        for(int p = 0; p < numPatches; ++p)
        {
            const auto &patch       = data.compPatches.at(c).at(p);
            const auto &faceAdjComp = data.compPatchesAdjComp.at(c).at(p);

            auto &vertDispD = data.compPatchesVertDisplacementDir.at(c).at(p);
            const auto &adjCompNormal = data.compPatchesAdjCompNormal.at(c).at(p);
            for(int f = 0; f < patch.size(); ++f)
            {
                const TetFace &face = patch.at(f);
                const int adjComp = faceAdjComp.at(f);

                const Eigen::Vector3d &faceDispN = adjCompNormal.find(adjComp)->second;

                std::array<int, 3> faceVIDs;
                tetFaceVIDs(data.T, face, faceVIDs);

                for(int vid : faceVIDs)
                {
                    if(vertDispD.find(vid) == vertDispD.end())
                        vertDispD.insert({vid, faceDispN});
                    else
                        vertDispD[vid] += faceDispN;
                }
            }

            // Normalizing displacement directions
            for(auto &pair : vertDispD)
                pair.second.normalize();
        }
    }

    if(RegistrationData::ExportDebugData())
    {
        for(int c = 0; c < numComps; ++c)
        {
            const int numPatches = (int) data.compPatches.at(c).size();
            data.compPatchesVertDisplacementDir.at(c).resize(numPatches);
                
            for(int p = 0; p < numPatches; ++p)
            {
                const auto &patch       = data.compPatches.at(c).at(p);
                const auto &faceAdjComp = data.compPatchesAdjComp.at(c).at(p);

                auto &vertDispD = data.compPatchesVertDisplacementDir.at(c).at(p);

                std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "verts_disp_comp_" + STR(c) +"_patche_" + STR(p) + ".obj");
                std::ofstream outFile(fn);
                int x = 0;
                for(auto &pair : vertDispD)
                {
                    const Eigen::Vector3d &v = data.V.row(pair.first);
                    const Eigen::Vector3d &d = pair.second;

                    Eigen::Vector3d p = v + d * 5.0;

                    outFile << "v " << v.x() << " " << v.y() << " " << v.z() << std::endl;
                    outFile << "v " << p.x() << " " << p.y() << " " << p.z() << std::endl;
                    outFile << "l " << x * 2 + 1 << " " << x * 2 + 2 << std::endl;
                    x++;
                }
            }
        }
    }
}

void groupSlicingFacesByAdjacentComponent(const int numComps,
                                          const std::vector<TetFace> &interfaceFaces,
                                          const std::vector<int> &interfaceFacesAdjComp,
                                          std::vector<std::vector<TetFace>> &groupedFaces,
                                          std::vector<int> &groupAdjComp)
{
    groupedFaces.resize(numComps);
    groupAdjComp.resize(numComps);

    for (int i = 0; i < interfaceFaces.size(); ++i)
    {
        const TetFace &face   = interfaceFaces.at(i);
        const int     adjComp = interfaceFacesAdjComp.at(i);

        if(adjComp >= 0)
        {
            groupedFaces.at(adjComp).push_back(face);
            groupAdjComp.at(adjComp) = adjComp;
        }
    }

    // Deleting vector's entries with no faces
    for(int i = (int) groupedFaces.size() - 1; i >= 0; --i)
    {
        if(groupedFaces.at(i).empty())

        {
            groupedFaces.erase(groupedFaces.begin() + i);
            groupAdjComp.erase(groupAdjComp.begin() + i);
        }
    }

    groupedFaces.shrink_to_fit();
    groupAdjComp.shrink_to_fit();
}

void getSlicingFacesVerticesSubset(const Eigen::MatrixXd &V,
                                   const Eigen::MatrixXi &T,
                                   const std::vector<TetFace> &slicingFaces,
                                   Eigen::MatrixXd &SV,
                                   std::unordered_map<int, int> &gVID2sVID,
                                   std::unordered_map<int, int> &sVID2gVID)
{
    std::array<int, 3> faceVIDs;
    for(const auto &tetFace : slicingFaces)
    {
        tetFaceVIDs(T, tetFace, faceVIDs);

        for(int v = 0; v < 3; ++v)
        {
            int gVID = faceVIDs[v];
            int sVID = -1;

            auto query = gVID2sVID.find(gVID);
            if(query != gVID2sVID.end())
            {
                sVID = query->second;
            }
            else
            {
                sVID = (int) gVID2sVID.size();
                gVID2sVID[gVID] = sVID;
                sVID2gVID[sVID] = gVID;
            }
        }
    }

    SV.resize(gVID2sVID.size(), 3);
    for(int sVID = 0; sVID < SV.rows(); ++sVID)
    {
        const int gVID = sVID2gVID[sVID];
        SV.row(sVID) = V.row(gVID);
    }
} 

void alignSlicingFacesToXYPlane(const Eigen::MatrixXd &V,
                                const Eigen::MatrixXi &T,
                                const std::vector<TetFace> &slicingFaces,
                                const Eigen::Vector3d &slicingPlaneN,
                                Eigen::MatrixXd &SV,
                                std::unordered_map<int, int> &gVID2sVID,
                                std::unordered_map<int, int> &sVID2gVID,
                                const int compID,    // TODO: remove
                                const std::vector<Eigen::Vector3d> &millingDirs,
                                std::vector<Eigen::Vector3d> &rotatedMillingDirs)
{
    // TODO: align the longest dimension with the X-axis
    const Eigen::Vector3d targetNormal(0.0, 0.0, 1.0);

    const double rotAngle = acos(slicingPlaneN.dot(targetNormal));
    Eigen::Vector3d rotAxis = targetNormal.cross(slicingPlaneN);
    rotAxis.normalize();

    const Eigen::Matrix3d rotation = Eigen::AngleAxisd(-rotAngle, rotAxis).toRotationMatrix();

    getSlicingFacesVerticesSubset(V, T, slicingFaces, SV, gVID2sVID, sVID2gVID);

    // Rotate vertices so that they lie in the X-Y plane
    Eigen::AlignedBox3d bbox;
    for(int i = 0; i < SV.rows(); ++i)
    {
        Eigen::Vector3d vert = SV.row(i);
        vert = rotation * vert;

        SV.row(i) = vert;
        bbox.extend(vert);
    }

    // Also, translates vertices so that the bounding box starts at (0, 0)
    for(int i = 0; i < SV.rows(); ++i)
        SV.row(i) -= bbox.min();

    /*if(RegistrationData::ExportDebugData())
    {
        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(V, T, 
                                        slicingFaces, FV, FT);

        std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "comp_" + STR(compID) + "_non_aligned_interface.obj");
        fn = fs_utils::getUniqueFilename(fn);

        io::saveOBJ(fn.c_str(), FV, FT);

        Eigen::MatrixXi TempF(slicingFaces.size(), 3);
        for(int i = 0; i < TempF.rows(); ++i)
        {
            std::array<int, 3> faceVIDs;
            tetFaceVIDs(T, slicingFaces.at(i), faceVIDs);

            for(int x = 0; x < 3; ++x)
                TempF(i, x) = gVID2sVID[faceVIDs[x]];
        }

        fn = fs_utils::joinPath(RegistrationData::TempFolder(), "comp_" + STR(compID) + "_aligned_interface.obj");
        fn = fs_utils::getUniqueFilename(fn);
        io::saveOBJ(fn.c_str(), SV, TempF);
    }*/

    rotatedMillingDirs.resize(millingDirs.size());
    for(int i = 0; i < rotatedMillingDirs.size(); ++i)
        rotatedMillingDirs.at(i) = rotation * millingDirs.at(i);

    /*printf("  After alignment\n");
    for(int i = 0; i < millingDirs.size(); ++i)
    {
        const Eigen::Vector3d &d = rotatedMillingDirs.at(i);
        printf("    d%d: (%f, %f, %f)  angle(d, Z): %f\n", i, d.x(), d.y(), d.z(), degrees(acos(d.dot(targetNormal))));
    }
    printf("\n");*/
}

bool alignSlicesFacesToEnforceMilleability(const int currSliceID,
                                           const std::unordered_set<int> &adjSlicesID,
                                           const std::vector<Eigen::Vector3d> &millingDirs,
                                           const Eigen::Vector3d &slicingPlaneN,
                                           const double safetyConeAngle,
                                           Eigen::MatrixXd &V,
                                           bool &compHadInvaliDir,
                                           bool &adjCompsHadInvalidDir,
                                           std::vector<Eigen::Vector3d> &validDirs)
{
    compHadInvaliDir = false;
    adjCompsHadInvalidDir = false;

    const double safetyConeCosAngle = cos(safetyConeAngle);
    const Eigen::Vector3d safetyConeAxis = Eigen::Vector3d::UnitZ();

    /*printf("Aligning slice %d to enforce milleability\n", currSliceID);
    printf("    safetyConeAngle   : %f\n", safetyConeAngle);
    printf("    safetyConeCosAngle: %f\n\n", safetyConeCosAngle);*/

    auto isDirInsideSatefyCone = [safetyConeCosAngle, &safetyConeAxis](const Eigen::Vector3d &d) -> bool
    {
        return fabs(d.dot(safetyConeAxis)) >= safetyConeCosAngle;
    };

    std::vector<int> slicesToTest;
    slicesToTest.push_back(currSliceID);
    slicesToTest.insert(slicesToTest.end(), adjSlicesID.begin(), adjSlicesID.end());

    // List of components whose directions are outside the safety cone
    std::vector<int> invalidSlices;
    for(int sliceID : slicesToTest)
        if(!isDirInsideSatefyCone(millingDirs.at(sliceID)))
        {
            invalidSlices.push_back(sliceID);
            //printf("    AdjSlice %d - D(%f, %f, %f) - Valid? False\n", sliceID, millingDirs.at(sliceID).x(), millingDirs.at(sliceID).y(), millingDirs.at(sliceID).z());
        }
        else
        {
            validDirs.push_back(millingDirs.at(sliceID));
            //printf("    AdjSlice %d - D(%f, %f, %f) - Valid? True\n", sliceID, millingDirs.at(sliceID).x(), millingDirs.at(sliceID).y(), millingDirs.at(sliceID).z());
        }

    if(invalidSlices.empty())
    {
        //printf("    All slices are inside the code!\n");
        return true;
    }
    else
    {
        for(int i = 0; i < invalidSlices.size(); ++i)
        {
            const int sliceID = invalidSlices.at(i);
            if(sliceID == currSliceID)
                compHadInvaliDir = true;
            else
                adjCompsHadInvalidDir = true;
        }
        
        // If there is at one slice whose direction does not lie in the safety cone,
        // we try to align the wave function to make it satify the milleability condition.
        //
        // Let us consider m' as the projection of its milling direction onto the slicing plane.
        // Its alignement is given so that the sine wave direction becomes ortoghonal to m'.
        //
        // If there are more than one invalid slice, their respective projected directions must 
        // all be the same. Otherwise, there is no alignment that would make them all milleable.
        // If this happens, the interface should not be register whatsoever.
        //printf("    Projecting invalid dirs onto plane N(%f, %f, %f)\n", slicingPlaneN.x(),  slicingPlaneN.y(), slicingPlaneN.z());
        std::vector<Eigen::Vector3d> projections(invalidSlices.size());
        for(int i = 0; i < invalidSlices.size(); ++i)
        {
            const int sliceID = invalidSlices.at(i);
            const Eigen::Vector3d &d = millingDirs.at(sliceID);

            projections.at(i) = d - (slicingPlaneN.dot(d) * slicingPlaneN);
            projections.at(i).normalize();
            //printf("    Slice %d   D(%f, %f, %f)   D'(%f, %f, %f)\n", sliceID, d.x(), d.y(), d.z(), projections.at(i).x(), projections.at(i).y(), projections.at(i).z());
            //printf("        D.dot(Z): %f    D'.dot(Z): %f\n", d.dot(safetyConeAxis), projections.at(i).dot(safetyConeAxis));
        }

        bool areAllEqual = true;
        for(int i = 1; i < invalidSlices.size(); ++i)
            if(projections.at(0).dot(projections.at(i)) < 0.9998) // 0.9998 = cos(1.14 deg)
            {
                areAllEqual = false;
                break;
            }

       // printf("    Are all projection the same? %d\n", (int) areAllEqual);
        if(!areAllEqual)
            return false;

        // Align the wave function orthogonally to the projected milling direction
        const double rotAngle = (M_PI / 2.0) - acos(fabs(projections.at(0).dot(Eigen::Vector3d::UnitX())));
        Eigen::Vector3d rotAxis = projections.at(0).cross(Eigen::Vector3d::UnitY());
        rotAxis.normalize();

        const Eigen::Matrix3d rotation = Eigen::AngleAxisd(rotAngle, rotAxis).toRotationMatrix();

        for(int i = 0; i < V.rows(); ++i)
        {
            Eigen::Vector3d vert = V.row(i);
            vert = rotation * vert;

            V.row(i) = vert;
        }

        return true;
    }
}

Eigen::Vector3d getSlicingPlaneNormal(const Eigen::MatrixXd &V,
                                      const Eigen::MatrixXi &T,
                                      const std::vector<TetFace> &slicingFaces,
                                      const Eigen::Vector3d &sliceDir)
{
    double den = 0.0;
    Eigen::Vector3d normal(0.0, 0.0, 0.0);
    for(const auto &tetFace : slicingFaces)
    {
        Eigen::Vector3d n = getFaceOutwardNormal(V, T, tetFace);

        normal += n.normalized() * 0.5 * n.norm();
        den += 0.5 * n.norm();
    }
    normal.normalize();

    if(normal.dot(sliceDir) < 0.0)
        return -sliceDir;
    else
        return sliceDir;
}

Eigen::Vector3d getMostCommonSlicingPlaneNormal(const ProcessingData &data,
                                                const PatchInfo &patch)
{
    std::unordered_map<int, std::pair<double, Eigen::Vector3d>> adjCompAreaAndNormal;

    for(int adjComp : patch.adjComps)
        adjCompAreaAndNormal.insert({adjComp, {0.0, Eigen::Vector3d::Zero()}});

    const auto &faces = data.compPatches.at(patch.compID).at(patch.patchID);
    const auto &facesAdjComp = data.compPatchesAdjComp.at(patch.compID).at(patch.patchID);
    for(int i = 0; i < faces.size(); ++i)
    {
        const TetFace &face = faces.at(i);
        const int faceAdjComp = facesAdjComp.at(i);

        const double &area = tetFaceArea(data.V, data.T, face);
        const Eigen::Vector3d &n = getFaceOutwardNormal(data.V, data.T, face);

        auto query = adjCompAreaAndNormal.find(faceAdjComp);
        if(query == adjCompAreaAndNormal.end())
            throw std::runtime_error("Could not compute the most common slicing normal of a patch.");

        query->second.first  += area;
        query->second.second += n;
    }

    // Get the normal with the largest common area
    double largestArea = -DBL_MAX;
    int mostCommonAdjComp = -1;
    Eigen::Vector3d mostCommonN;
    for(const auto &pair : adjCompAreaAndNormal)
    {
        const double area = pair.second.first;
        if(area > largestArea)
        {
            mostCommonAdjComp = pair.first;
            largestArea = area;
            mostCommonN = pair.second.second;
        }
    }

    if(mostCommonAdjComp < 0)
        throw std::runtime_error("Could not compute the most common slicing normal of a patch. Invalid most commonst adj component.");

    mostCommonN.normalize();
    return mostCommonN;
}

std::vector<std::pair<int, int>>
getRingOuterEdges(const Eigen::MatrixXi &T,
                  const std::vector<TetFace> &slicingFaces,
                  const std::unordered_set<int> &lastRing)
{
    std::set<std::pair<int, int>> edges;

    for(const TetFace &face : slicingFaces)
    {
        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);
        
        bool isFaceVertOnLastRing[3] = {
            lastRing.count(faceVIDs[0]) > 0,
            lastRing.count(faceVIDs[1]) > 0,
            lastRing.count(faceVIDs[2]) > 0,
        };

        for(int i = 0; i < 3; ++i)
        {
            const int j = (i + 1) % 3;

            if(isFaceVertOnLastRing[i] && isFaceVertOnLastRing[j])
                edges.insert(SORTED_PAIR(faceVIDs[i], faceVIDs[j]));
        }
    }

    std::vector<std::pair<int, int>> vec(edges.begin(), edges.end());
    return vec;
}

std::pair<Eigen::Vector3d, double> pointEdgeListDistance(const Eigen::Vector3d &p,
                                                         const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &borderEdges)
{
    Eigen::Vector3d closestP;
    double closestDist = DBL_MAX;
    for(const auto &edge : borderEdges)
    {
        Eigen::Vector3d projP;
        double dist = distPointToSegment(p, edge.first, edge.second, &projP);

        if(dist < closestDist)
        {
            closestP = projP;
            closestDist = dist;
        }
    }

    return {closestP, closestDist};
}

bool isGradualRegionEnough(const Eigen::MatrixXd &V,
                           const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &borderEdges,
                           const std::unordered_set<int> &ring,
                           const std::unordered_map<int, int> &gVID2sVID,
                           const std::vector<double> &heights,
                           const std::vector<Eigen::Vector3d> &validDirs)
{                            
    return true;

    std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "closePoints.obj");
    fn = fs_utils::getUniqueFilename(fn);

    std::ofstream outFile(fn);
    int i = 0;

    double minConeAngle = DBL_MAX;
    for(int vid : ring)
    {
        const int sVID = gVID2sVID.find(vid)->second;

        const Eigen::Vector3d &vert = V.row(sVID);
        auto distRes = pointEdgeListDistance(vert, borderEdges);

        // change in height
        double dH = heights.at(sVID);
        double tanAngle = atan2(dH, distRes.second);
        double coneAngle = 0.5 * M_PI - tanAngle;

        if(coneAngle < minConeAngle)
            minConeAngle = coneAngle;

        // TODO: temp
        outFile << "v " << vert.x() << " " << vert.y() << " " << vert.z() << std::endl;
        outFile << "v " << distRes.first.x() << " " << distRes.first.y() << " " << distRes.first.z() << std::endl;
        outFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
        i++;
    }

    fn = fs_utils::joinPath(RegistrationData::TempFolder(), "closePointsBorder.obj");
    std::ofstream edgeFile(fn);
    for(int i = 0; i < borderEdges.size(); ++i)
    {
        const auto &edge = borderEdges.at(i);
        edgeFile << "v " << edge.first.x() << " " << edge.first.y() << " " << edge.first.z() << std::endl;
        edgeFile << "v " << edge.second.x() << " " << edge.second.y() << " " << edge.second.z() << std::endl;
        edgeFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
    }

    const Eigen::Vector3d coneAxis = Eigen::Vector3d::UnitZ();
    const double minConeCosAngle = cos(minConeAngle);

    bool isValid = true;
    for(const Eigen::Vector3d &d : validDirs)
        if(fabs(acos(d.dot(coneAxis))) < minConeCosAngle)
        {
            isValid = false;
            break;
        }

    return isValid;
}

void smoothHeighInTheGradualRegion(const Eigen::MatrixXd &V,
                                   const std::vector<std::vector<int>> &adjV2V,
                                   const std::unordered_map<int, int> &gVID2sVID,
                                   const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &borderEdges,
                                   const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &lastRingEdges,
                                   const std::unordered_set<int> &vertsOnAnyRing,
                                   const std::unordered_set<int> &innerRingVerts,
                                   const std::unordered_set<int> &borderVerts,
                                   const std::vector<double> &currHeights,
                                   std::vector<double> &smoothHeights)
{
    smoothHeights = currHeights;

    std::unordered_map<int, double> vertsInterpolationFac;
    for(unsigned int vid : vertsOnAnyRing)
    {
        const int sVID = gVID2sVID.find(vid)->second;
        const Eigen::Vector3d &vert = V.row(sVID);

        auto distToBorder         = pointEdgeListDistance(vert, borderEdges);
        auto distToLastRingBorder = pointEdgeListDistance(vert, lastRingEdges);

        std::pair<Eigen::Vector3d, Eigen::Vector3d> segBorderToRing = {distToBorder.first, distToLastRingBorder.first};

        // Project point onto the segment from the border to the ring border
        Eigen::Vector3d p = projectPointOntoSegment(vert, distToBorder.first, distToLastRingBorder.first);

        // Now, |distBorder.first - p| + |p - distToLastRingBorder| = |distBorder.first - distToLastRingBorder|
        double f = (p - distToBorder.first).norm() / (distToLastRingBorder.first - distToBorder.first).norm();
        f = std::min(std::max(0.0, f), 1.0);

        if(borderVerts.count(vid) > 0)
            f = 0.0;
        else if(innerRingVerts.count(vid) > 0)
            f = 1.0;

        vertsInterpolationFac.insert({vid, f});
    }

    auto smoothInterpolationFac = [&vertsInterpolationFac, &adjV2V,
                                   &vertsOnAnyRing, &borderVerts, &innerRingVerts]()
    {
        std::unordered_map<int, double> factors = vertsInterpolationFac; 

        for(auto &pair : factors)
        {
            const int vid = pair.first;

            //if(borderVerts.count(vid) > 0 || innerRingVerts.count(vid) > 0)
            //    continue;

            double f = pair.second;

            int numRingNeighbors = 1;
            double sumNeighborF = f;

            const auto &adjVerts = adjV2V.at(vid);
            for(int adjVID : adjVerts)
            {
                if(vertsOnAnyRing.count(adjVID) == 0)
                    continue;

                double adjF = vertsInterpolationFac.find(adjVID)->second;
                //if(borderVerts.count(adjVID) > 0)
                //    adjF = 0.0;
                //else if(innerRingVerts.count(adjVID) > 0)
                //    adjF = 1.0;

                sumNeighborF += adjF;
                numRingNeighbors++;
            }

            double avgNeighborF = sumNeighborF / numRingNeighbors;
            factors[vid] = avgNeighborF;
        }

       vertsInterpolationFac = factors;
    };

    int numIters = 3;
    for(int i = 0; i < numIters; ++i)
        smoothInterpolationFac();

    // interpolating heights based on the smooth interpolation factors
    for(auto &pair : vertsInterpolationFac)
    {
        const int vid  = pair.first;
        const double f = pair.second; 

        const int sVID = gVID2sVID.find(vid)->second;
        smoothHeights.at(sVID) = f * currHeights.at(sVID);
    }
}

std::vector<std::pair<int, int>>
computeRingInnerEdges(const Eigen::MatrixXi &T,
                      const std::vector<std::vector<int>> &adjV2T,
                      const std::vector<TetFace> &slicingFaces,
                      const std::unordered_set<int> &ring,
                      std::unordered_set<int> &innerRingVerts)
{
    std::set<std::pair<int, int>> edges;

    for(const auto &face : slicingFaces)
    {
        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);

        int numRingVertices = 0;
        int ringVertices[3] = {-1, -1, -1};
        for(int vid : faceVIDs)
        {
            if(ring.count(vid) > 0)
            {
                ringVertices[numRingVertices] = vid;
                numRingVertices++;
            }
        }

        if(numRingVertices != 2)
            continue;

        innerRingVerts.insert(ringVertices[0]);
        innerRingVerts.insert(ringVertices[1]);

        edges.insert(SORTED_PAIR(ringVertices[0], ringVertices[1]));
    }

    std::vector<std::pair<int, int>> vec(edges.begin(), edges.end());
    return vec;
}

// TODO: clean these parameters
void applyGradualTransitionRegion(const Eigen::MatrixXd &globalV,
                                  const Eigen::MatrixXd &alignedIntV,
                                  const Eigen::MatrixXi &T,
                                  const std::vector<std::vector<int>> &adjV2T,
                                  const std::unordered_map<int, int> &gVID2sVID,
                                  const std::vector<int> &labels,
                                  const std::vector<TetFace> &slicingFaces,
                                  const ComponentsInfo &compInfo,
                                  const PatchInfo &patch,
                                  const double safetyConeAngle,
                                  const std::vector<double> &currHeights,
                                  const std::vector<Eigen::Vector3d> &validDirs,
                                  const ProcessingData &data,
                                  const double smoothRegionLength,
                                  std::vector<double> &smoothHeights)
{
    const int compID  = patch.compID;
    const int patchID = patch.patchID;

    const auto &pathFaces = data.compPatches.at(compID).at(patchID);
    std::unordered_set<int> borderVertices = extractVerticesOnPatchBoundary(data.V, T,
                                                                            adjV2T,
                                                                            labels,
                                                                            compInfo,
                                                                            pathFaces,
                                                                            data.slicingFace2Comps,
                                                                            compID,
                                                                            patch.adjComps.front()); // TODO: it has only one now
    if(RegistrationData::ExportDebugData())
    {
        std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "border_vertices_comp_" + STR(compID) + ".obj");
        fn = fs_utils::getUniqueFilename(fn);

        std::vector<int> isBorder;
        for(int gvid : borderVertices)
            isBorder.push_back(gVID2sVID.find(gvid)->second);
        
        io::saveOBJ(fn.c_str(), alignedIntV, isBorder);
    }

    std::set<TetFace> slicingFacesQuery(slicingFaces.begin(), slicingFaces.end());

    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> borderEdges;
    {
        auto edges = getRingOuterEdges(T, slicingFaces, borderVertices); 
        borderEdges.resize(edges.size());

        for(int i = 0; i < edges.size(); ++i)
        {
            const auto &edge = edges.at(i);
            borderEdges.at(i).first  = alignedIntV.row(gVID2sVID.find(edge.first)->second);
            borderEdges.at(i).second = alignedIntV.row(gVID2sVID.find(edge.second)->second);
        }
    }

    auto computeSmoothRegion = [&adjV2T, &slicingFaces, &alignedIntV, &T, &gVID2sVID, &borderEdges, smoothRegionLength]() -> std::unordered_set<int>
    {
        std::unordered_set<int> newRing;
        for(const auto &face : slicingFaces)
        {
            std::array<int, 3> faceVIDs;
            tetFaceVIDs(T, face, faceVIDs);

            for(int vid : faceVIDs)
            {
                const int sVID = gVID2sVID.find(vid)->second;
                const Eigen::Vector3d &v = alignedIntV.row(sVID);
                auto distRes = pointEdgeListDistance(v, borderEdges);

                if(distRes.second < smoothRegionLength)
                    newRing.insert(vid);
            }
        }

        return newRing;
    };

    std::unordered_set<int> ring;
    do
    {
        ring = computeSmoothRegion();

        if(RegistrationData::ExportDebugData())
        {
            std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "closePointsRing_" + STR(smoothRegionLength) + ".obj");
            std::ofstream ringFile(fn);
            for(int vid : ring)
            {
                const Eigen::Vector3d &vert = globalV.row(vid);
                ringFile << "v " << vert.x() << " " << vert.y() << " " << vert.z() << std::endl;
            }
        }

        if(isGradualRegionEnough(alignedIntV, borderEdges, ring, gVID2sVID, currHeights, validDirs))
            break;

    } while(true);

    std::vector<std::pair<int, int>> ringInner;
    std::unordered_set<int> innerRingVerts;
    ringInner = computeRingInnerEdges(T, adjV2T, slicingFaces, ring, innerRingVerts);

    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> lastRingEdges(ringInner.size());
    {
        for(int i = 0; i < ringInner.size(); ++i)
        {
            const auto &edge = ringInner.at(i);
            lastRingEdges.at(i).first  = alignedIntV.row(gVID2sVID.find(edge.first)->second);
            lastRingEdges.at(i).second = alignedIntV.row(gVID2sVID.find(edge.second)->second);
        }
    }

    if(RegistrationData::ExportDebugData())
    {
        std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "ring_inner_boundary_" + STR(compID) + ".obj");
        io::saveOBJ(fn.c_str(), globalV, ringInner);
    }

    smoothHeighInTheGradualRegion(alignedIntV, data.adjV2V, gVID2sVID, borderEdges,
                                  lastRingEdges, ring, innerRingVerts,
                                  borderVertices, currHeights, smoothHeights);
}

// TODO: clean these parameters
void deformInterface(const Eigen::MatrixXd &alignedIntV,
                     const Eigen::MatrixXd &globalV,
                     const std::unordered_map<int, int> &gVID2sVID,
                     const std::unordered_map<int, int> &sVID2gVID,
                     const Eigen::MatrixXi &T,
                     const std::vector<std::vector<int>> &adjV2T,
                     const std::vector<int> &labels,
                     const std::vector<TetFace> &slicingFaces,
                     const ComponentsInfo &compInfo,
                     const std::vector<Eigen::Vector3d> &validDirs,
                     const ProcessingData &data,
                     const PatchInfo &patch,
                     const double    amplitudeModelUnit,
                     const double    smoothRegionLength,
                     const double    safetyConeAngle,
                     const double    xExtent,
                     const bool      compHadInvaliDir,
                     const bool      adjCompsHadInvalidDir,
                     Eigen::MatrixXd &toDeformV)
{
    const int compID  = patch.compID;
    const int patchID = patch.patchID;

    const double amplitude  = cos(safetyConeAngle);
    const double cycleSizeM = amplitudeModelUnit * ((2.0 * M_PI) / amplitude);
    const double numCycles  = xExtent / cycleSizeM;

    if(RegistrationData::ExportDebugData())
    {
        std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "interface_" + STR(compID) + "not_waved.obj");
        fn = fs_utils::getUniqueFilename(fn);

        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(globalV, T, 
                                        slicingFaces, FV, FT);
        io::saveOBJ(fn.c_str(), FV, FT);
    }

   /* printf("xExtent: %f\n", xExtent);
    printf("cycleSize: %f\n", cycleSizeM);
    printf("NumCycles: %f\n", numCycles);
    printf("AmplitudeModelUnit: %f\n", amplitudeModelUnit);*/

    double zFactor = 1.0 / amplitude;
    std::vector<double> verticesHeight(alignedIntV.rows());
    for(int i = 0; i < alignedIntV.rows(); ++i)
    {
        // x mapped onto the sine function domain [0 - 2 * PI * numCycles]
        const double xPrime = (numCycles * 2.0 * M_PI) * alignedIntV(i, 0) / xExtent;
        double z = amplitude * sin(xPrime);

        // If the curve was rotated to make an invalid direction to work, we should avoid
        // carving towards its side
        if(compHadInvaliDir)
            z += amplitude;
        else if(adjCompsHadInvalidDir)
            z -= amplitude;

        // mapping z back to the model unit
        const double zM = z * amplitudeModelUnit * zFactor;
        verticesHeight.at(i) = zM;
    }

//#defined DISABLED_SMOOTH_REGION
#if defined(DISABLED_SMOOTH_REGION)
    std::vector<double> smoothverticesHeight = verticesHeight;
#else
    std::vector<double> smoothverticesHeight;
    applyGradualTransitionRegion(globalV, alignedIntV, T,
                                 adjV2T,
                                 gVID2sVID,
                                 labels,
                                 slicingFaces,
                                 compInfo, 
                                 patch,
                                 safetyConeAngle,
                                 verticesHeight,
                                 validDirs,
                                 data,
                                 smoothRegionLength,
                                 smoothverticesHeight);
#endif

    const auto &patchVertsDispDir = data.compPatchesVertDisplacementDir.at(compID).at(patchID);
    for(int i = 0; i < alignedIntV.rows(); ++i)
    {
        double z = smoothverticesHeight.at(i);

        int gVID = sVID2gVID.find(i)->second;
        auto query = patchVertsDispDir.find(gVID);
        if(query == patchVertsDispDir.end())
            throw std::runtime_error("Error while deforming vertices. Invalid displacement direction.");

        if (compInfo.sideVIDs.count(gVID) > 0)
            continue;

        const Eigen::Vector3d &dispDir = query->second;

        const Eigen::Vector3d vert = toDeformV.row(gVID);
        toDeformV.row(gVID) = vert + z * dispDir;
    }
}

bool doesWaveNeedShrinking(const Eigen::MatrixXd &origV,
                           const Eigen::MatrixXi &T,
                           const Eigen::MatrixXd &displacedV,
                           const std::vector<TetFace> &slicingFaces,
                           const ComponentsInfo       &compInfo,
                           const ProcessingData &data,
                           const PatchInfo &patch,
                           double &outShrinkingFactor)
{
    const int compID  = patch.compID;
    const int patchID = patch.patchID;
    const auto &adjComps = patch.adjComps;
    const auto &patchVertsDispDir = data.compPatchesVertDisplacementDir.at(compID).at(patchID);

    std::unordered_map<int, double> vertsMaxDisplacement;
    vertsMaxDisplacement = maxDisplacementForSlicingVerts(origV, T,
                                                          slicingFaces,
                                                          adjComps,
                                                          patchVertsDispDir,
                                                          compInfo,
                                                          compID);

    std::unordered_map<int, double> actualDisplacement;
    for(auto &pair : vertsMaxDisplacement)
    {
        const int vid = pair.first;

        const Eigen::Vector3d &v  = origV.row(vid);
        const Eigen::Vector3d &vP = displacedV.row(vid);

        double disp = (vP - v).norm();
        actualDisplacement.insert({vid, disp});
    }

    // Compute how far a vertex move more than its maximum displacement
    int    vertWithMaximumViolation = -1;
    double minShrinkingFac = -DBL_MAX;

    int vertWithMaxDisp = -1;
    double maxDispFound = -DBL_MAX;
    for(auto &pair : vertsMaxDisplacement)
    {
        const int vid = pair.first;

        const double maxDisp = pair.second;
        const double actDisp = actualDisplacement.find(vid)->second;

        if(actDisp >= maxDisp)
        {
            double currShrinkingF = maxDisp / actDisp;

            if(currShrinkingF < minShrinkingFac || minShrinkingFac < 0.0)
            {
                minShrinkingFac = currShrinkingF;
                vertWithMaximumViolation = vid;
            }
        }

        if(actDisp > maxDispFound)
        {
            maxDispFound = actDisp;
            vertWithMaxDisp = vid;
        }
    }

    /*if(RegistrationData::ExportDebugData())
    {
        std::string fn0 = fs_utils::joinPath(RegistrationData::TempFolder(), "wave_violation_f_" + STR(minShrinkingFac) + "_comp_" + STR(compID) + "_waved.obj");
        std::string fn1 = fs_utils::joinPath(RegistrationData::TempFolder(), "wave_violation_f_" + STR(minShrinkingFac) + "_comp_" + STR(compID) + "_non_waved.obj");

        std::ofstream outFile0(fn0);
        std::ofstream outFile1(fn1);
        if(vertWithMaximumViolation > 0)
        {
            outFile0 << "v " << displacedV(vertWithMaximumViolation, 0) << " " << displacedV(vertWithMaximumViolation, 1) << " " << displacedV(vertWithMaximumViolation, 2);
            outFile1 << "v " << origV(vertWithMaximumViolation, 0) << " " << origV(vertWithMaximumViolation, 1) << " " << origV(vertWithMaximumViolation, 2);
        }

        std::string fn2 = fs_utils::joinPath(RegistrationData::TempFolder(), "wave_violation_vert_with_max_displacement_" + STR(vertWithMaxDisp) + "_comp_" + STR(compID) + "_non_waved.obj");
        std::ofstream outFile2(fn2);
        outFile2 << "v " << displacedV(vertWithMaxDisp, 0) << " " << displacedV(vertWithMaxDisp, 1) << " " << displacedV(vertWithMaxDisp, 2);
    }*/

    printf("Vertex with maximum displacement: %d (disp %f)\n", vertWithMaxDisp, maxDispFound);

    bool isOK = minShrinkingFac < 0.0;
    if(isOK)
        outShrinkingFactor = 1.0;
    else
        outShrinkingFactor = minShrinkingFac;

    return !isOK;
}

void registerSlicingFaces(const Eigen::MatrixXd &V,
                          const Eigen::MatrixXi &T,
                          const std::vector<std::vector<int>> &adjV2T,
                          const std::vector<int> &labels,
                          const std::vector<TetFace> &slicingFaces,
                          const std::vector<int>     &slicingFacesAdjComp,
                          const std::vector<Eigen::Vector3d> &sliceDirs,
                          const std::vector<double> &slicesThickness,
                          const ComponentsInfo &compInfo,
                          const double safetyConeAngle,
                          const double waveAmplitudePerc,
                          const double smoothRegionMult,
                          const PatchInfo &patch,
                          std::unordered_set<int> &updatedVerts,
                          Eigen::MatrixXd &NV,
                          const ProcessingData &data)
{
    const int compID  = patch.compID;
    const int patchID = patch.patchID;

    const Eigen::Vector3d &sliceD = sliceDirs.at(compID);
    Eigen::Vector3d mostCommonN = getMostCommonSlicingPlaneNormal(data, patch);

    Eigen::MatrixXd alignedV;
    std::unordered_map<int, int> gVID2sVID;
    std::unordered_map<int, int> sVID2gVID;
    std::vector<Eigen::Vector3d> rotatedSlicedDirs;
    alignSlicingFacesToXYPlane(V, T,
                               slicingFaces,
                               mostCommonN,
                               alignedV, 
                               gVID2sVID,
                               sVID2gVID,
                               compID,
                               sliceDirs,
                               rotatedSlicedDirs);

    std::unordered_set<int> adjSlices;
    for(int i = 0; i < slicingFaces.size(); ++i)
        adjSlices.insert(slicingFacesAdjComp.at(i));

    bool compHadInvaliDir = false;
    bool adjCompsHadInvalidDir = false; 
    std::vector<Eigen::Vector3d> validDirs;
    bool canBeDeformed = alignSlicesFacesToEnforceMilleability(compID,
                                                               adjSlices,
                                                               rotatedSlicedDirs,
                                                               Eigen::Vector3d::UnitZ(),
                                                               safetyConeAngle,
                                                               alignedV,
                                                               compHadInvaliDir,
                                                               adjCompsHadInvalidDir,
                                                               validDirs);

    if(!canBeDeformed)
        return;

    Eigen::AlignedBox3d bbox = boundingBox(alignedV);
    const double xExtent = bbox.sizes().x();

    bool wasDeformed = false;
    const double initialAmplitudeInModelUnit = slicesThickness.at(compID) * waveAmplitudePerc;
    double amplitudeInModelUnit = initialAmplitudeInModelUnit;
    const double smoothregionLen = smoothRegionMult * amplitudeInModelUnit;
    do
    {
        Eigen::MatrixXd attemptV = V;

        deformInterface(alignedV, V, gVID2sVID, sVID2gVID, T, adjV2T, labels, slicingFaces, compInfo,
                        validDirs, data, patch, amplitudeInModelUnit, smoothregionLen, safetyConeAngle,
                        xExtent, compHadInvaliDir, adjCompsHadInvalidDir, attemptV);

        double shrinkingFactor = 1.0;
        if(!doesWaveNeedShrinking(V, T, attemptV, slicingFaces, compInfo, data, patch, shrinkingFactor))
        {
            printf("waved accepted with amplitute %f (orig %f)\n", amplitudeInModelUnit, slicesThickness.at(compID) * waveAmplitudePerc);

            if (RegistrationData::ExportDebugData())
            {
                Eigen::MatrixXd FV;
                Eigen::MatrixXi FT;
                extractSurfaceFromFilteredFaces(attemptV, T, 
                                                compInfo.compInterfaceFaces.at(compID), FV, FT);
    
                std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "wave_accepted_" + STR(amplitudeInModelUnit) +"_comp_" + STR(compID) + "_patch_" + STR(patchID) + "_tris_" + STR(slicingFaces.size()) + ".obj");
                io::saveOBJ(fn.c_str(), FV, FT);
            }

            for(int i = 0; i < alignedV.rows(); ++i)
            {
                const int gID = sVID2gVID.find(i)->second;
                if(updatedVerts.count(gID) > 0)
                    continue;

                NV.row(gID) = attemptV.row(gID);
                updatedVerts.insert(gID);
            }

            break;
        }
        else
        {
            if (RegistrationData::ExportDebugData())
            {
                Eigen::MatrixXd FV;
                Eigen::MatrixXi FT;
                extractSurfaceFromFilteredFaces(attemptV, T, 
                                                compInfo.compInterfaceFaces.at(compID), FV, FT);
    
                std::string fn = fs_utils::joinPath(RegistrationData::TempFolder(), "wave_rejected_" + STR(amplitudeInModelUnit) +"_comp_" + STR(compID) + "_patch_" + STR(patchID) + "_tris_" + STR(slicingFaces.size()) + ".obj");
                io::saveOBJ(fn.c_str(), FV, FT);
            }

            const double factor = 0.9;
            //printf("reducing the wave amplitude by %f -> %f (%f)\n", amplitudeInModelUnit, amplitudeInModelUnit * shrinkingFactor * factor, shrinkingFactor * factor);
            amplitudeInModelUnit *= shrinkingFactor * factor;

            // TODO: check if the wave height is already too low
            if((amplitudeInModelUnit / initialAmplitudeInModelUnit) < 0.05)
                break;
        }
    } while (true);
}

void registerSlicingInterfaces(const Eigen::MatrixXd  &V,
                               const Eigen::MatrixXi  &T,
                               const std::vector<int> &labels,
                               const SlicesInfo &slices,
                               const ComponentsInfo &compInfo,
                               const double safetyConeAngle,
                               const double waveAmplitudePerc,
                               const double smoothRegionMult,
                               Eigen::MatrixXd &wavedV)
{
    ProcessingData data(V, wavedV, T, slices.slicesIterID, labels, slices.slicesD, compInfo);
    data.V = data.origV;

    vertexTetAdjacency((int) data.origV.rows(), data.T, data.adjV2T);
    adjacencyList((int) data.origV.rows(), data.T, data.adjV2V);

    computeAllDeformationPatches(data);
    computePatchesCommonNormals(data);
    computeVerticesDisplacementDirections(data);

    /*if(RegistrationData::ExportDebugData())
    {
        exportSlices(data.V, T, compInfo, "after_fix");
        exportDeformationPatches(data.origV, T, compInfo, data.compPatches,
                                 data.compPatchesAdjComp, "non_waved_before_fix");
        exportDeformationPatches(data.V, T, compInfo, data.compPatches,
                                 data.compPatchesAdjComp, "non_waved_after_fix");
    }*/

    std::vector<PatchInfo> allPatchesInfo = extractAllPatchesInfo(data.compIterID,
                                                                  data.compInfo,
                                                                  data.compPatches,
                                                                  data.compPatchesAdjComp);
    std::sort(allPatchesInfo.begin(), allPatchesInfo.end());

    // Deforming patches based on the slicing order
    data.wavedV = data.V;
    std::unordered_set<int> updatedVerts;
    for(size_t p = 0; p < allPatchesInfo.size(); ++p)
    {
        const auto& patchInfo = allPatchesInfo.at(p);

        printf("\n\nDeforming patch %d out of %d\n", (int) p, (int) allPatchesInfo.size());
        printf("    Comp: %d\n", patchInfo.compID);
        printf("    Patch %d\n", (int) p);

        const auto &faces = data.compPatches.at(patchInfo.compID).at(patchInfo.patchID);
        const auto &facesAdjComp = data.compPatchesAdjComp.at(patchInfo.compID).at(patchInfo.patchID);

        // TODO: nothing to do if the patch is too small. Improve this criterion
        if(faces.size() < 10)
            continue;

        registerSlicingFaces(data.V, T,
                             data.adjV2T,
                             labels,
                             faces,
                             facesAdjComp,
                             slices.slicesD,
                             slices.slicesThickness,
                             compInfo,
                             safetyConeAngle,
                             waveAmplitudePerc,
                             smoothRegionMult,
                             patchInfo,
                             updatedVerts,
                             data.wavedV,
                             data); // TODO: clean this list of params

        /*if(RegistrationData::ExportDebugData())
            exportWavedSlices(data.V, T, compInfo, RegistrationData::TempFolder(), "temp_iter_" + STR(p));*/
    }
}
