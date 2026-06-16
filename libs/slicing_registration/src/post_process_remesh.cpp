#include "post_process_remesh.h"
#include "components_info.h"
#include "tet_face_vids.h"
#include "tet_face_centroid.h"
#include "tet_face_area.h"
#include "plane_utils.h"
#include "patch_info.h"

#include <unordered_set>
#include <unordered_map>
#include <map>
#include <array>

// TODO: remove it
#include <fstream>

// An interface is defined by its two adjacent components
using Interface = std::pair<int, int>;

// Stores the list of interfaces that a vertex is shared by
using PerVertexInterfaces = std::unordered_map<int, std::vector<Interface>>;

// For each interface, it stores the centroid to be used in the plane computation
using PerInterfaceCentroid = std::map<Interface, Eigen::Vector3d>;

//void projectInterfaceVerticesToSlicingPlanes(Eigen::MatrixXd       &V,
//                                             const Eigen::MatrixXi &T,
//                                             const std::vector<std::vector<int>> &adjV2T,
//                                             const std::vector<int> &labels,
//                                             const std::vector<int> &slicesIterID,
//                                             const std::vector<Eigen::Vector3d> &slicesD,
//                                             const ComponentsInfo  &compInfo,
//                                             const std::vector<std::vector<std::vector<TetFace>>> &compPatches,
//                                             const std::vector<std::vector<std::vector<int>>>     &compPatchesAdjComp,
//                                             const std::vector<std::vector<std::unordered_map<int, Eigen::Vector3d>>> &compPatchesAdjCompCentroid,
//                                             const std::vector<std::vector<std::unordered_map<int, Eigen::Vector3d>>> &compPatchesAdjCompNormal)
//{
//    std::vector<PatchInfo> patchesInfo = extractAllPatchesInfo(slicesIterID, compInfo, compPatches, compPatchesAdjComp);
//    std::sort(patchesInfo.begin(), patchesInfo.end());
//
//    printf("Fixing Vertices on interfaces... ");
//
//    std::unordered_set<int> processedVerts;
//    for(int i = 0; i < patchesInfo.size(); ++i)
//    {
//        const PatchInfo &patchInfo = patchesInfo.at(i);
//
//        const auto &patch    = compPatches.at(patchInfo.compID).at(patchInfo.patchID);
//        const auto &adjComps = compPatchesAdjComp.at(patchInfo.compID).at(patchInfo.patchID);
//
//        const auto &adjCompCentroid = compPatchesAdjCompCentroid.at(patchInfo.compID).at(patchInfo.patchID);
//        const auto &adjCompNormal   = compPatchesAdjCompNormal.at(patchInfo.compID).at(patchInfo.patchID);
//
//        if(patch.size() < 8)
//        {
//            // TODO: this is done only to solve the problems with isolated and tiny patches created by the remesher.
//            continue;
//        }
//
//        for(int f = 0; f < patch.size(); ++f)
//        {
//            const auto &face  = patch.at(f);
//            const int adjComp = adjComps.at(f);
//
//            std::array<int, 3> faceVIDs;
//            tetFaceVIDs(T, face, faceVIDs);
//
//            const Eigen::Vector3d &planeC = adjCompCentroid.find(adjComp)->second;
//            const Eigen::Vector3d &planeN = adjCompNormal.find(adjComp)->second;
//
//            for(int vid : faceVIDs)
//            {
//                if(processedVerts.count(vid) > 0 || compInfo.sideVIDs.count(vid) > 0)
//                    continue;
//
//                Eigen::Vector3d vert = V.row(vid);
//                vert = projectPointOntoPlane(vert, planeN, planeC);
//
//                V.row(vid) = vert;
//                processedVerts.insert(vid);
//            }
//        }
//    }
//
//    printf("done.\n");
//}

PerVertexInterfaces getPerVertexInterfaces(const Eigen::MatrixXd &V,
                                           const Eigen::MatrixXi &T,
                                           const ComponentsInfo  &compsInfo,
                                           const std::vector<CompDeformationPatches> &allCompPatches)
{
    PerVertexInterfaces perVertInterfaces;

    std::array<int, 3> faceVIDs;
    const int numComps = compsInfo.numComponents;
    for(int c = 0; c < numComps; ++c)
    {
        const auto &compPatches = allCompPatches.at(c);

        for(int p = 0; p < compPatches.patches.size(); ++p)
        {
            const auto &patch   = compPatches.patches.at(p);
            const auto &adjComp = compPatches.patchAdjComp.at(p);

            Interface patchInterface = SORTED_PAIR(c, adjComp);

            for(const auto &face : patch)
            {
                tetFaceVIDs(T, face, faceVIDs);
                for(int vid : faceVIDs)
                {
                    if(perVertInterfaces.find(vid) == perVertInterfaces.end())
                        perVertInterfaces[vid] = std::vector<Interface>();

                    perVertInterfaces[vid].push_back(patchInterface);
                }
            }
        }
    }

    // Removing duplicates
    for(auto &vertInterfaces : perVertInterfaces)
    {
        auto &ints = vertInterfaces.second;
        std::sort(ints.begin(), ints.end());

        auto it = std::unique(ints.begin(), ints.end());
        ints.resize(std::distance(ints.begin(), it));
    }

    return perVertInterfaces;
}

PerInterfaceCentroid getPerInterfaceCentroid(Eigen::MatrixXd       &V,
                                             const Eigen::MatrixXi &T,
                                             const ComponentsInfo  &compsInfo,
                                             const std::vector<CompDeformationPatches> &allCompPatches)
{
    PerInterfaceCentroid perInterfaceCentroid;
    std::map<Interface, double> perInterfaceDen;

    const int numComps = compsInfo.numComponents;
    for(int c = 0; c < numComps; ++c)
    {
        const auto &compPatches = allCompPatches.at(c);

        for(int p = 0; p < compPatches.patches.size(); ++p)
        {
            const auto &patch   = compPatches.patches.at(p);
            const auto &adjComp = compPatches.patchAdjComp.at(p);

            Interface patchInterface = SORTED_PAIR(c, adjComp);
            if(perInterfaceCentroid.find(patchInterface) == perInterfaceCentroid.end())
            {
                perInterfaceCentroid.insert({patchInterface, Eigen::Vector3d::Zero()});
                perInterfaceDen.insert({patchInterface, 0.0});
            }

            for(const auto &face : patch)
            {
                Eigen::Vector3d c = tetFaceCentroid(V, T, face);
                double area = tetFaceArea(V, T, face);

                perInterfaceCentroid[patchInterface] += c * area;
                perInterfaceDen[patchInterface] += area;
            }
        }
    }

    for(auto &pair : perInterfaceCentroid)
    {
        const double den = perInterfaceDen[pair.first];
        pair.second /= den;
    }

    return perInterfaceCentroid;
}

void projectVertexWithSingleInterface(const int vid,
                                      Eigen::MatrixXd       &V,
                                      const Eigen::MatrixXi &T,
                                      const ComponentsInfo  &compsInfo,
                                      const std::vector<Eigen::Vector3d> &slicesDir,
                                      const std::vector<int> &slicesIterID,
                                      const Eigen::Vector3d &centroid,
                                      const Interface &interface)
{
    const int comp0Iter = slicesIterID.at(interface.first);
    const int comp1Iter = slicesIterID.at(interface.second);

    if(comp0Iter == comp1Iter)
    {
        // Same iteration slices were sliced using the same milling direction
        Eigen::Vector3d planeN = slicesDir.at(interface.first);
        Eigen::Vector3d vert = V.row(vid);
        vert = projectPointOntoPlane(vert, planeN, centroid);
        V.row(vid) = vert;
    }
    else
    {
        const int earliestComp = comp0Iter < comp1Iter ? interface.first : interface.second;

        // If both adjcent slices have different iterations, we should use the normal
        // from the earliest slice.
        Eigen::Vector3d planeN = slicesDir.at(earliestComp);
        Eigen::Vector3d vert = V.row(vid);
        vert = projectPointOntoPlane(vert, planeN, centroid);
        V.row(vid) = vert;
    }
}

void projectVertexWithMultipleInterfaces(const int vid,
                                         Eigen::MatrixXd       &V,
                                         const Eigen::MatrixXi &T,
                                         const ComponentsInfo &compsInfo,
                                         const PerInterfaceCentroid &intsCentroid,
                                         const std::vector<Eigen::Vector3d> &slicesDir,
                                         const std::vector<int> &slicesIterID,
                                         const std::vector<Interface> &ints)
{
    // For now, we only project this vertex if all its interfaces have the same slicing direction. otherwise,
    // there is nothing to do so far (project to the intersection line in the future)

    bool hasCommonN = true;
    Eigen::Vector3d commonC;
    Eigen::Vector3d commonN(std::numeric_limits<double>::infinity(),
                            std::numeric_limits<double>::infinity(),
                            std::numeric_limits<double>::infinity());
    for(const Interface &inter : ints)
    {
        const int comp0Iter = slicesIterID.at(inter.first);
        const int comp1Iter = slicesIterID.at(inter.second);

        Eigen::Vector3d n;
        if(comp0Iter == comp1Iter)
        {
            // Same iteration slices were sliced using the same milling direction
            n = slicesDir.at(inter.first);
        }
        else
        {
            const int earliestComp = comp0Iter < comp1Iter ? inter.first : inter.second;
            n = slicesDir.at(earliestComp);
        }
        
        if(std::isinf(commonN.x()))
        {
            auto query = intsCentroid.find(ints.front());
            if(query == intsCentroid.end())
                throw std::runtime_error("Error while projecting interface vertices onto slicing planes. Could not find an interface centroid.");

            commonN = n;
            commonC = query->second;
        }

        if(commonN.dot(n) < (1.0 - 1.0e-6))
        {
            hasCommonN = false;
            break;
        }
    }

    Eigen::Vector3d vert = V.row(vid);
    vert = projectPointOntoPlane(vert, commonN, commonC);
    V.row(vid) = vert;
}

void projectSlicingVerticesOntoPlanes(Eigen::MatrixXd       &V,
                                      const Eigen::MatrixXi &T,
                                      const ComponentsInfo &compsInfo,
                                      const std::vector<CompDeformationPatches> &allCompPatches,
                                      const std::vector<Eigen::Vector3d> &slicesDir,
                                      const std::vector<int> &slicesIterID)
{
    // For each vertex, it encodes the list of interfaces adjacent to it, where
    // an interface is defined by its two adjacent components
    PerVertexInterfaces perVertInterfaces = getPerVertexInterfaces(V, T, compsInfo, allCompPatches);

    // For each interface, it stores its centroid
    PerInterfaceCentroid perInterfaceCentroid = getPerInterfaceCentroid(V, T, compsInfo, allCompPatches);

    // If a vertex lie on only one interface, it is projected onto the interface plane.
    // Otherwise, we need to find the intersection between the two adjacent interfaces (planes),
    // and project the vertex onto it.
    for(const auto &vertInterfaces : perVertInterfaces)
    {
        const int vid    = vertInterfaces.first;
        const auto &ints = vertInterfaces.second;

        if(compsInfo.sideVIDs.count(vid) > 0)
            continue;

        const int numInterfaces = (int) ints.size();
        if(numInterfaces == 1)
        {
            const Eigen::Vector3d centroid = perInterfaceCentroid[ints.front()];
            projectVertexWithSingleInterface(vid, V, T,
                                             compsInfo,
                                             slicesDir,
                                             slicesIterID,
                                             centroid,
                                             ints.front());
        }
        else
            projectVertexWithMultipleInterfaces(vid, V, T,
                                                compsInfo,
                                                perInterfaceCentroid,
                                                slicesDir,
                                                slicesIterID,
                                                ints);
    }
}
