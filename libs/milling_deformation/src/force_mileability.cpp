#include "force_mileability.h"
#include "triangle_vertices_to_local_frame.h"
#include "debug_utils/debug_utils.h"
#include "debug_utils/filesystem_utils.h"
#include "debug_utils/saveOBJ.h"
#include "smooth_target_normals.h"
#include "active_set_patches.h"
#include "laplacian_smooth.h"

#include <gurobi_c++.h>
#include <Eigen/Sparse>
#include <unsupported/Eigen/SparseExtra>

#include <vector>
#include <iomanip>
#include <fstream>
#include <iostream>

//#define ENABLE_PRE_SMOOTHING_STEP

static GRBEnv GRB_ENV;

struct OptimizationData
{
    OptimizationData(const Eigen::MatrixXd &verts,
                     const Eigen::MatrixXi &faces,
                     const std::vector<std::vector<int>> &v2v,
                     const std::vector<std::vector<int>> &v2f,
                     const Eigen::MatrixXi               &f2f,
                     const std::unordered_set<int> &hcs,
                     const AccessibilityFunc &accessFunc)
    : V(verts)
    , F(faces)
    , adjV2V(v2v)
    , adjV2F(v2f)
    , adjF2F(f2f)
    , hardConstraints(hcs)
    , accessibilityFunc(accessFunc)
    {

    }

    const Eigen::MatrixXd &V;
    const Eigen::MatrixXi &F;

    // Adjacency information
    //
    // e.g. adjV2F encodes the list of adjacent faces for each
    // mesh vertex
    const std::vector<std::vector<int>> &adjV2V;
    const std::vector<std::vector<int>> &adjV2F;
    const Eigen::MatrixXi               &adjF2F;

    const std::unordered_set<int> &hardConstraints;
    const AccessibilityFunc       &accessibilityFunc;

    Eigen::Vector3d                millingDir;
    Eigen::MatrixXd                currSolution;
    std::vector<Eigen::Matrix3d>   targetRotations;
    std::vector<Eigen::Vector3d>   targetNormals;
    std::vector<Eigen::Vector3d>   currNormals;      // TODO: is it needed?
    std::vector<Eigen::Vector3d>   rotationAxis;     // TODO: is it needed?
    std::vector<double>            confidenceDegree; // TODO: is it needed?
    std::vector<bool>              isTriangleOnActiveSet;
    std::vector<bool>              isTriangleOnExtendedActiveSet;
    std::vector<AccessibilityType> isTriangleAccessible;
    std::vector<AccessibilityType> isTriangleAccessibleLowPrecision;
    std::vector<double>            triangleArea;
    std::vector<bool>              isFixedTriangle;

    std::vector<double> trianglesAccessibilityError;
    std::vector<double> trianglesAccessibilityWeight;

    // For each triangle t, it encodes the list of all triangles that are adjacent
    // to any vertex of t
    std::vector<std::vector<int>> trianglesRing;

    // It encodes whether a triangle has a fixed edge and its index.
    // During the optimization process, we are only interested in triangles
    // that have a single or none fixed edges.
    // 
    //     - If a triangle has a single fixed edge, its value in the vector will be
    //       in the range [0, 2];
    //     - If a triangle has multiple fixed edges, its value in the vector will be greater than 2;
    //     - If a triangle has none fixed edges, its vlaue in the vector will be negative.
    std::vector<int> trianglesFixedEdgeInfo;

    // Stores the list of patches considering the active set triangles
    struct SmoothGroups
    {
        std::vector<ActiveSetPatch> patches;
        std::vector<int>            triPatchID;
        std::vector<int>            patchSize;
    } smoothGroups;

    struct YankGroups
    {
        std::vector<ActiveSetPatch> patches;
        std::vector<int>            triPatchID;
        std::vector<int>            patchSize;
    } yankGroups;
    //std::vector<ActiveSetPatch> activeSetPatches;
    //std::vector<int>            activeSetPatchesSize;
    //std::vector<double>         perPatchAVGError;
    //std::vector<int>            triActiveSetPatchID;
    //std::vector<double>         perPatchArea;
    double allAVGError;
    //double boostMinPatchArea;

    int    currIteration;
    int    maxIterations;
    double bcWeight;
    double laplacianWeight;
    double constrainedWeight;   // Active-set weight
    double unconstrainedWeight; // Non active-set weight
    double extendedActiveSetWeight;
    double activeSetWeight;

    double minChangeTol;        // Defined as TOL * avgEdgeLength
    double nonFixedArea;

    // Debugging Data
    bool debugEnabled;
    std::string debugFolder;
    std::string outFolder;
    std::string modelName;

    std::string gurobiFailureFN;
    std::string targetRotationsLogFN;
    std::string iterationsLogFN;
    std::string weightLogFN;

    std::vector<bool>   triangleOfLowQuality;
    std::vector<bool>   gurobiFailures;
    std::vector<double> rotationAngles;
    std::vector<Eigen::Vector3d> origFrameVectors[3];
    std::vector<Eigen::Vector3d> targetFrameVectors[3];
    std::vector<Eigen::Vector3d> beforeSmoothingTargetNormals;
};

// TODO: remove ti
bool isBoostedTriangle(const OptimizationData &data, const int fid);

bool isFixedVertex(const OptimizationData &data, const int vid)
{
    return data.hardConstraints.find(vid) != data.hardConstraints.end();
}

bool isFixedTriangle(const OptimizationData &data, const int fid)
{
    return isFixedVertex(data, data.F(fid, 0)) &&
           isFixedVertex(data, data.F(fid, 1)) &&
           isFixedVertex(data, data.F(fid, 2));
}

bool triangleHasSingleFixedEdge(const OptimizationData &data, const int fid)
{
    return data.trianglesFixedEdgeInfo.at(fid) >= 0 &&
           data.trianglesFixedEdgeInfo.at(fid) <= 2;
}

std::pair<int, int> triangleFixedEdgeVIDs(const OptimizationData &data, const int fid)
{
    if(triangleHasSingleFixedEdge(data, fid))
    {
        const int edgeI = data.trianglesFixedEdgeInfo.at(fid);
        return {data.F(fid, edgeI), data.F(fid, (edgeI + 1) % 3)};
    }
    else
    {
        throw std::runtime_error(std::string("ForceMileability: could not compute the fixed edge vector of a triangle. ") +
                                 " FixedEdgeID: " + std::to_string(data.trianglesFixedEdgeInfo.at(fid)));
    }
}

bool isTriangleAccessible(const OptimizationData &data, const int fid)
{
    return data.isTriangleAccessible.at(fid) != AccessibilityType::NEITHER;
}

void allocateOptimizationVectors(OptimizationData &data)
{
    const size_t numVerts = data.V.rows();
    const size_t numFaces = data.F.rows();

    data.isTriangleOnActiveSet.resize(numFaces, false);
    data.isTriangleOnExtendedActiveSet.resize(numFaces, false);
    data.targetRotations.resize(numFaces);
    data.isTriangleAccessible.resize(numFaces);
    data.isTriangleAccessibleLowPrecision.resize(numFaces);
    data.trianglesFixedEdgeInfo.resize(numFaces);
    data.confidenceDegree.resize(numFaces);

    data.targetRotations.resize(numFaces);
    data.targetNormals.resize(numFaces);
    data.rotationAxis.resize(numFaces);
    data.currNormals.resize(numFaces);
    data.triangleArea.resize(numFaces);
    data.trianglesAccessibilityError.resize(numFaces);
    data.trianglesAccessibilityWeight.resize(numFaces);
    data.trianglesRing.resize(numFaces);

//#if defined(ENABLE_DEBUG_DATA)
//    data.triangleOfLowQuality.resize(numFaces);
//    data.gurobiFailures.resize(numFaces);
//    data.rotationAngles.resize(numFaces);
//    data.rotationAxis.resize(numFaces);
//
//    for(int i = 0; i < 3; ++i)
//    {
//        data.origFrameVectors[i].resize(numFaces);
//        data.targetFrameVectors[i].resize(numFaces);
//    }
//
//    data.beforeSmoothingTargetNormals.resize(numFaces);
//#endif
}

void defineTrianglesRing(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

#pragma omp parallel for
    for(size_t t = 0; t < numFaces; ++t)
    {
        std::unordered_set<int> ring;

        for(int v = 0; v < 3; ++v)
        {
            const int vid = data.F(t, v);

            for(int fid : data.adjV2F.at(vid))
                ring.insert(fid);
        }

        data.trianglesRing.at(t).insert(data.trianglesRing.at(t).begin(),
                                        ring.begin(), ring.end());
    }
}

void defineMinChangeTolerance(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

    double avgEdgeLen = 0.0; 
#pragma omp parallel for
    for(int f = 0; f < numFaces; ++f)
    {
        const Eigen::Vector3d &v0 = data.V.row(data.F(f, 0));
        const Eigen::Vector3d &v1 = data.V.row(data.F(f, 1));
        const Eigen::Vector3d &v2 = data.V.row(data.F(f, 2));

        for(int i = 0; i < 3; ++i)
        {
            double edgeLen = (data.V.row(data.F(f, i)) - 
                              data.V.row(data.F(f, (i + 1) % 3))).norm();
            avgEdgeLen += edgeLen;
        }
    }

    avgEdgeLen /= numFaces * 3;
    data.minChangeTol = avgEdgeLen * 1e-6;
}

void defineFixedTriangles(OptimizationData &data)
{
    data.isFixedTriangle.resize(data.F.rows());

#pragma omp parallel for
    for(int i = 0; i < data.F.rows(); ++i)
        data.isFixedTriangle.at(i) = isFixedTriangle(data, i);
}

void defineFixedEdgeInfo(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

#pragma omp parallel for
    for(size_t f = 0; f < numFaces; ++f)
    {
        std::vector<int> fixedEdges;
        fixedEdges.reserve(3);

        for(int i = 0; i < 3; ++i)
        {
            const int vid0 = data.F(f, i);
            const int vid1 = data.F(f, (i + 1) % 3);

            if(isFixedVertex(data, vid0) && isFixedVertex(data, vid1))
                fixedEdges.push_back(i);
        }

        int fixedEdgeID = -1;           // No fixed edge
        if(fixedEdges.size() == 1)      // Single fixed edge
            fixedEdgeID = fixedEdges.front();
        else if(fixedEdges.size() == 3) // Multiple fixed edges
            fixedEdgeID = 3;

        data.trianglesFixedEdgeInfo.at(f) = fixedEdgeID;
    }
}

// TODO: remove it
//void definePerPatchAreaBoostTolerance(OptimizationData &data)
//{
//    const int numFaces = data.F.rows();
//
//    double areaAVG = 0.0;
//    int    numValidTris = 0;
//#pragma omp parallel for reduction(+: avgAVG) reduction(+: numValidTris)
//    for(int i = 0; i < numFaces; ++i)
//    {
//        if(isFixedTriangle(data, i))
//            continue;
//
//        areaAVG += data.triangleArea.at(i);
//        numValidTris++;
//    }
//
//    areaAVG /= numValidTris;
//    data.boostMinPatchArea = 20.0 * areaAVG;
//    printf("boostMinPatchArea: %f\n", data.boostMinPatchArea);
//}

void initializeNonFixedArea(OptimizationData &data)
{
    const int numFaces = data.F.rows();

    double nonFixedArea = 0.0;

#pragma omp parallel for reduction(+: nonFixedArea)
    for(int f = 0; f < numFaces; ++f)
    {
        if(isFixedTriangle(data, f))
            continue;

        nonFixedArea += data.triangleArea.at(f);
    }

    data.nonFixedArea = nonFixedArea;
}

void updateAccessibility(OptimizationData &data)
{
    const bool useHighPrecision = true;
    data.isTriangleAccessible = data.accessibilityFunc(data.currSolution, data.F,
                                                       data.millingDir, useHighPrecision, data.currIteration);
}

void updateAccessibilityLowPrecision(OptimizationData &data)
{
    const bool useHighPrecision = false;
    data.isTriangleAccessibleLowPrecision = data.accessibilityFunc(data.currSolution, data.F,
                                                                   data.millingDir, useHighPrecision, data.currIteration);
}

void updateCurrentNormalsAndAreas(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        const Eigen::Vector3d &v0 = data.currSolution.row(data.F(i, 0));
        const Eigen::Vector3d &v1 = data.currSolution.row(data.F(i, 1));
        const Eigen::Vector3d &v2 = data.currSolution.row(data.F(i, 2));

        Eigen::Vector3d e0 = v1 - v0;
        Eigen::Vector3d e1 = v2 - v0;

        Eigen::Vector3d normal = e0.cross(e1);

        data.currNormals.at(i)  = normal.normalized();
        data.triangleArea.at(i) = normal.norm() * 0.5;
    }
}

double getNonAccessibleArea(const OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

    double nonAccessibleArea = 0.0;
#pragma omp parallel for reduction(+: nonAccessibleArea)
    for(int i = 0; i < numFaces; ++i)
    {
        if(isTriangleAccessible(data, i))
            continue;

        nonAccessibleArea += data.triangleArea.at(i);
    }

    return nonAccessibleArea;
}

void augmentActiveSet(OptimizationData &data)
{
    //// TODO: temporary
    //{
    //    std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_before_fixing_overhangs.obj");

    //    const int numVerts = (int) data.V.rows();
    //    const int numFaces = (int) data.F.rows();
    //    
    //    std::vector<bool> hasFixedEdge(numFaces);
    //    std::vector<bool> fixedTriangle(numFaces);
    //    std::vector<bool> boostedTriangle(numFaces, false);
    //    #pragma omp parallel for
    //    for(int i = 0; i < numFaces; ++i)
    //    {
    //        hasFixedEdge.at(i)  = triangleHasSingleFixedEdge(data, i);
    //        fixedTriangle.at(i) = isFixedTriangle(data, i);
    //    }
    //    
    //    std::vector<bool> fixedVertex(numVerts, false);
    //    #pragma omp parallel for
    //    for(int vid : data.hardConstraints)
    //        fixedVertex.at(vid) = true;
    //    
    //    exportOptimizationDataToOBJ(data.debugFolder.c_str(), -2, data.currSolution,
    //                                data.F, data.isTriangleOnActiveSet, data.isTriangleOnExtendedActiveSet,
    //                                data.isTriangleAccessible, data.isTriangleAccessibleLowPrecision, fixedTriangle,
    //                                boostedTriangle, data.confidenceDegree, data.currNormals, data.beforeSmoothingTargetNormals,
    //                                data.targetNormals, data.millingDir);
    //}

    const size_t numFaces = data.F.rows();

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        if(!isFixedTriangle(data, i) && !data.isTriangleOnActiveSet.at(i))
            data.isTriangleOnActiveSet.at(i) = !isTriangleAccessible(data, i);
    }

    auto getOverhangsOnActiveSetBorder = [numFaces, &data]() -> std::vector<int> 
    {
        std::vector<int> activeSetOverhangs;

        for(int fid = 0; fid < numFaces; ++fid)
        {
            if(isFixedTriangle(data, fid) || data.isTriangleOnActiveSet.at(fid))
                continue;

            bool isOnActiveSetBorder = false;
            for(int j = 0; j < 3; ++j)
            {
                const int adjFID = data.adjF2F(fid, j);
                if(data.isTriangleOnActiveSet.at(adjFID))
                {
                    isOnActiveSetBorder = true;
                    break;
                }
            }

            if(isOnActiveSetBorder)
            {
                const auto accessibilityType = data.isTriangleAccessible.at(fid);

                Eigen::Vector3d d = data.millingDir;
                if(accessibilityType == AccessibilityType::NEGATIVE_DIR)
                    d *= -1.0;
                else if (accessibilityType == AccessibilityType::NEITHER)
                {
                    std::string errorMsg = "Overhang triangle (" + std::to_string(fid) + ") on the active_set border and non-accessible.";
                    throw std::runtime_error(errorMsg);
                }

                const Eigen::Vector3d &n = data.currNormals.at(fid);
                double nDotD = n.dot(d);
                if(nDotD < 0.0 && accessibilityType != AccessibilityType::BOTH_DIRS)
                    activeSetOverhangs.push_back(fid);
            }
        }

        return activeSetOverhangs;
    };

    auto reclassifyTriangles = [&data](const std::vector<int> &tris, bool occluded, bool activeSet)
    {
        for(int fid : tris)
        {
            if(occluded)
                data.isTriangleAccessible.at(fid)  = AccessibilityType::NEITHER;

            if(activeSet)
                data.isTriangleOnActiveSet.at(fid) = true;
        }
    };

    auto getIslands = [&data, numFaces](std::vector<int> &occlusionIslands,
                                        std::vector<int> &activeIslands)
    {
        std::vector<int> missingTris;
        for(int fid = 0; fid < numFaces; ++fid)
        {
            if(isFixedTriangle(data, fid) || data.isTriangleOnActiveSet.at(fid))
                continue;
    
            int numActiveSetNeighbors = 0;
            int numOccludedNeighbors  = 0;
            for(int j = 0; j < 3; ++j)
            {
                const int adjFID = data.adjF2F(fid, j);
    
                if(!isTriangleAccessible(data, adjFID))
                    numOccludedNeighbors++;
    
                if(data.isTriangleOnActiveSet.at(adjFID))
                    numActiveSetNeighbors++;
            }
    
            if(numActiveSetNeighbors > 1)
                activeIslands.push_back(fid);
            if(numOccludedNeighbors > 1)
                occlusionIslands.push_back(fid);
        }
    };

    // Reclassify overhang triangles as occluded. We repeat this operation as long as a new triangle
    // was classified in the last iteration.
    int iter = 0;
    while(true)
    {
        std::vector<int> overhangs = getOverhangsOnActiveSetBorder();
        reclassifyTriangles(overhangs, true, true);

        if(overhangs.size() == 0)
            break;
        else
        {
            /*std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_active_set_overhangs_iter_" + std::to_string(iter) + ".obj");
            saveOBJ(fn.c_str(), data.currSolution, data.F, overhangs);*/
            iter++;
        }
    }

    
    std::vector<int> occlusionIslands;
    std::vector<int> activeIslands;
    while(true)
    {
        occlusionIslands.clear();
        activeIslands.clear();
        getIslands(occlusionIslands, activeIslands);

        reclassifyTriangles(activeIslands   , false, true);
        reclassifyTriangles(occlusionIslands, true , false);

        if(occlusionIslands.empty() && activeIslands.empty())
            break;
        else
        {
            std::vector<int> temp = occlusionIslands;
            temp.insert(temp.end(), activeIslands.begin(), activeIslands.end());

            //// TODO: temporary
            //std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_active_set_overhangs_missings_iter_" + std::to_string(iter) + ".obj");
            //saveOBJ(fn.c_str(), data.currSolution, data.F, temp);
            iter++;
        }
    }
}

void computeExtendedActiveSet(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

    auto addOneRing = [&data, numFaces]()
    {
        const std::vector<bool> prevExtendedActiveSet = data.isTriangleOnExtendedActiveSet;

#pragma omp parallel for
        for(int i = 0; i < numFaces; ++i)
        {
            if(isFixedTriangle(data, i)         ||
               data.isTriangleOnActiveSet.at(i) || 
               prevExtendedActiveSet.at(i))
                continue;
   
            for(int v = 0; v < 3; ++v)
            {
                const int vid = data.F(i, v);
  
                const auto &adjV2F = data.adjV2F.at(vid);
                for(int adjFID : adjV2F)
                    if(prevExtendedActiveSet.at(adjFID) || data.isTriangleOnActiveSet.at(adjFID))
                    {
                        data.isTriangleOnExtendedActiveSet.at(i) = true;
                        break;
                    }
            }
        }
    };

    std::fill(data.isTriangleOnExtendedActiveSet.begin(), 
              data.isTriangleOnExtendedActiveSet.end(), false);

    const int numRings = 1;
    for(int i = 0; i < numRings; ++i)
        addOneRing();

    // Removing spikes from the extended active set
#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        if(data.isTriangleOnExtendedActiveSet.at(i) ||
           data.isTriangleOnActiveSet.at(i)         ||
           isFixedTriangle(data, i)) 
            continue;

        int numNeighborsOnExtendedSet = 0;
        for(int f = 0; f < 3; ++f)
        {
            const int adjFID = data.adjF2F(i, f);
            if(data.isTriangleOnExtendedActiveSet.at(adjFID))
                numNeighborsOnExtendedSet++;
        }

        if(numNeighborsOnExtendedSet == 2)
            data.isTriangleOnExtendedActiveSet.at(i) = true;
    }
}

void computeSmoothPatches(OptimizationData &data)
{
    data.smoothGroups.patches = getActiveSetPatches(data.F,
                                                    data.adjF2F,
                                                    data.isTriangleOnActiveSet);

#if defined(ENABLE_DEBUG_DATA)
    for(int i = 0; i < data.smoothGroups.patches.size(); ++i)
    {
        std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_smooth_patch_" + std::to_string(i) + ".obj");

        const auto &patch = data.smoothGroups.patches.at(i);
        saveOBJ(fn.c_str(), data.currSolution, data.F, patch);
    }
#endif

    data.smoothGroups.triPatchID.resize(data.F.rows());
    std::fill(data.smoothGroups.triPatchID.begin(), data.smoothGroups.triPatchID.end(), -1);
    for(int i = 0; i < data.smoothGroups.patches.size(); ++i)
        for(const int fid : data.smoothGroups.patches.at(i))
            data.smoothGroups.triPatchID.at(fid) = i;

    data.smoothGroups.patchSize = computeActiveSetPatchesSize(data.F,
                                                              data.adjF2F,
                                                              data.isTriangleOnActiveSet,
                                                              nullptr,
                                                              data.smoothGroups.patches);

//    // Compute per-patch area
//    data.perPatchArea.resize(data.activeSetPatches.size());
//#pragma omp parallel for
//    for(int i = 0; i < data.activeSetPatches.size(); ++i)
//    {
//        const auto &patch = data.activeSetPatches.at(i);
//
//        double area = 0.0;
//        for(const int fid : patch)
//            area += data.triangleArea.at(fid);
//
//        data.perPatchArea.at(i) = area;
//    }
//
//    printf("PATCHES AREAS\n");
//    for(int i = 0; i < data.activeSetPatches.size(); ++i)
//    {
//        const auto &patch = data.activeSetPatches.at(i);
//        printf("    %d: Area %f\n", i, data.perPatchArea.at(i));
//    }
}

void computeYankPatches(OptimizationData &data)
{
    data.yankGroups.patches = getActiveSetPatches(data.F,
                                                  data.adjF2F,
                                                  data.isTriangleOnActiveSet,
                                                  &data.isTriangleAccessible);

//#if defined(ENABLE_DEBUG_DATA)
//    for(int i = 0; i < data.yankGroups.patches.size(); ++i)
//    {
//        std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_yank_patch_" + std::to_string(i) + ".obj");
//
//        const auto &patch = data.yankGroups.patches.at(i);
//        saveOBJ(fn.c_str(), data.currSolution, data.F, patch);
//    }
//#endif

    data.yankGroups.triPatchID.resize(data.F.rows());
    std::fill(data.yankGroups.triPatchID.begin(), data.yankGroups.triPatchID.end(), -1);
    for(int i = 0; i < data.yankGroups.patches.size(); ++i)
        for(const int fid : data.yankGroups.patches.at(i))
            data.yankGroups.triPatchID.at(fid) = i;

    data.yankGroups.patchSize = computeActiveSetPatchesSize(data.F,
                                                            data.adjF2F,
                                                            data.isTriangleOnActiveSet,
                                                            &data.isTriangleAccessible,
                                                            data.yankGroups.patches);
}

bool isBoostedTriangle(const OptimizationData &data,
                       const int fid)
{
#if 1
    const int patchID = data.yankGroups.triPatchID.at(fid);
    return patchID >= 0 && data.yankGroups.patchSize.at(patchID) <= 2;
#else
    const int patchID = data.triActiveSetPatchID.at(fid);
    return patchID >= 0 && 
           !isTriangleAccessible(data, fid) &&
           data.perPatchArea.at(patchID) <= data.boostMinPatchArea;
#endif
}

std::pair<bool, Eigen::Vector3d> getOptimalTriangleOrientation(const int fid,
                                                               const Eigen::Vector3d &currNormal,
                                                               const Eigen::Vector3d &millingDir,
                                                               const Eigen::Vector3d *fixedEdgeVec,
                                                               const int     currIteration,
                                                               const char   *gurobiFailureFN)
{
    Eigen::Vector3d newNormal;
    try
    {
        GRBModel model(GRB_ENV);
        
        // Feasibility tolerance. 1e-6 by default
        //model.getEnv().set(GRB_DoubleParam_FeasibilityTol, 1e-6);

        // Kill solver output (comment for debugging)
        model.getEnv().set(GRB_IntParam_OutputFlag, 0);

        GRBVar nx = model.addVar(-1.0, 1.0, currNormal.x(), GRB_CONTINUOUS, "nx");
        GRBVar ny = model.addVar(-1.0, 1.0, currNormal.y(), GRB_CONTINUOUS, "ny");
        GRBVar nz = model.addVar(-1.0, 1.0, currNormal.z(), GRB_CONTINUOUS, "nz");

        GRBQuadExpr obj = 0.0;

        // arg min | n - n_old |^2
        obj += (nx - currNormal.x()) * (nx - currNormal.x()) +
               (ny - currNormal.y()) * (ny - currNormal.y()) +
               (nz - currNormal.z()) * (nz - currNormal.z());

        // s.t.
        // n . millingDir = 0
        model.addConstr(nx * millingDir.x() + ny * millingDir.y() + nz * millingDir.z(), GRB_EQUAL, 0.0);

        // if fixedEdgeVec is provided, a new constrained is added to the model
        // s.t.
        // n * fixedEdgeVec = 0
        if (fixedEdgeVec)
            model.addConstr(nx * fixedEdgeVec->x() + ny * fixedEdgeVec->y() + nz * fixedEdgeVec->z(), GRB_EQUAL, 0.0);

        model.update();
        model.setObjective(obj, GRB_MINIMIZE);
        model.optimize();

        newNormal << nx.get(GRB_DoubleAttr_X),
                     ny.get(GRB_DoubleAttr_X),
                     nz.get(GRB_DoubleAttr_X);

        // Checking for vanishing normal
        if(newNormal.norm() < 1e-4)
        {
            std::string errorDesc = "Gurobi has found a vanishing direction for triangle " + std::to_string(fid) +
                                     " (Iteration " + std::to_string(currIteration) + ")";

            logGurobiFailure(gurobiFailureFN, errorDesc.c_str(), currNormal, newNormal, millingDir, fixedEdgeVec);
        }
        else
            return {true, newNormal};
    }
    catch(const GRBException &e)
    {
        std::string errorDesc = "Gurobi error: " + e.getMessage() +
                                ". Triangle " + std::to_string(fid) + " (Iteration " + std::to_string(currIteration) + ")";

        logGurobiFailure(gurobiFailureFN, errorDesc.c_str(), currNormal, newNormal, millingDir, fixedEdgeVec);
        printf("%s\n", errorDesc.c_str());
    }
    catch(...)
    {
        std::string errorDesc = "Unknown Gurobi Error! Triangle " + std::to_string(fid) + " (Iteration " + std::to_string(currIteration) + ")";
        logGurobiFailure(gurobiFailureFN, errorDesc.c_str(), currNormal, newNormal, millingDir, fixedEdgeVec);

        printf("%s\n", errorDesc.c_str());
    }

    // Killing warning
    return {false, newNormal};
}

void computeTargetNormals(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        data.targetRotations.at(i)     = Eigen::Matrix3d::Identity();
        data.targetNormals.at(i)       = data.currNormals.at(i);
        data.trianglesAccessibilityError.at(i) = 0.0;

//#if defined(ENABLE_DEBUG_DATA)
//        data.gurobiFailures.at(i) = false;
//        data.rotationAngles.at(i) = 0.0;
//        data.rotationAxis.at(i)   = Eigen::Vector3d(0.0, 0.0, 0.0);
//
//        for(int j = 0; j < 3; ++j)
//        {
//            data.origFrameVectors[j].at(i)   = Eigen::Vector3d(0.0, 0.0, 0.0);
//            data.targetFrameVectors[j].at(i) = Eigen::Vector3d(0.0, 0.0, 0.0);
//        }
//#endif
	}

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        // Ignore fixed triangles
        if(!data.isTriangleOnActiveSet.at(i) || isTriangleAccessible(data, i))
            continue;

        // Computing new target normal
        bool hasSingleFixedEdge = triangleHasSingleFixedEdge(data,  i);
        Eigen::Vector3d fixedEdgeVec;
        if(hasSingleFixedEdge)
        {
            auto fixedEdgeVIDs = triangleFixedEdgeVIDs(data, i);

            const Eigen::Vector3d &fixedEdgeV0 = data.currSolution.row(fixedEdgeVIDs.first);
            const Eigen::Vector3d &fixedEdgeV1 = data.currSolution.row(fixedEdgeVIDs.second);

            fixedEdgeVec = fixedEdgeV1 - fixedEdgeV0;
            fixedEdgeVec.normalize();
        }

        const Eigen::Vector3d &currNormal  = data.currNormals.at(i);
        const Eigen::Vector3d *inFixedEdge = hasSingleFixedEdge ? &fixedEdgeVec : nullptr;
        auto res = getOptimalTriangleOrientation(i, currNormal, data.millingDir, inFixedEdge, data.currIteration, data.gurobiFailureFN.c_str());

        bool succ = res.first;
        if(succ)
            data.targetNormals.at(i) = res.second;

//#if defined(ENABLE_DEBUG_DATA)
//        data.gurobiFailures.at(i) = !succ;
//#endif
    }

    data.beforeSmoothingTargetNormals = data.targetNormals;
}

void smoothTargetNormals(OptimizationData &data)
{
    std::vector<bool> isFixed(data.F.rows(), false);

#pragma omp parallel for 
    for(int i = 0; i < data.F.rows(); ++i)
        isFixed.at(i) = isFixedTriangle(data, i);

    std::unordered_set<int> blockedTris;
    for(int i = 0; i < data.F.rows(); ++i)
    {
        if(isFixedTriangle(data, i) || isTriangleAccessible(data, i))
            continue;

        const int patchID = data.yankGroups.triPatchID.at(i);
        if(patchID < 0)
        {
            printf("[WARNING] Iteration(%d)    Triangle(%d)    PatchId(%d)\n", data.currIteration, i, patchID);
            continue;
        }

        const int patchSize = data.yankGroups.patchSize.at(patchID);
        if(patchSize <= 1)
            blockedTris.insert(i);
    }

    std::string baseFN = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_");
    std::unordered_set<int> smoothedTris;
    smoothTargetNormals(1, 2, 0.4, 
                        data.currSolution, data.F,
                        data.adjV2F, data.adjF2F,
                        data.isTriangleOnActiveSet,
                        data.isTriangleOnExtendedActiveSet,
                        isFixed,
                        data.isTriangleAccessible,
                        blockedTris,
#if defined(ENABLE_DEBUG_DATA)
                        data.targetNormals,
                        baseFN.c_str(),
                        &smoothedTris);
#else
                        data.targetNormals);
#endif

  /*  std::string fn = baseFN + "smoothed_tris.obj";
    exportSmoothedTriangles(fn.c_str(), data.currSolution, data.F, smoothedTris);*/
}

void computeTargetRotations(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

    // Compute the rotation matrix for each triangle in the ActiveSet

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        // Ignore triangles that are not in the active-set
        if(!data.isTriangleOnExtendedActiveSet.at(i) &&
           !data.isTriangleOnActiveSet.at(i))
            continue;

        const Eigen::Vector3d &currNormal   = data.currNormals.at(i);
        const Eigen::Vector3d &targetNormal = data.targetNormals.at(i);

        const double cosAngle = currNormal.normalized().dot(targetNormal.normalized());

        double rotAngle = 0.0;
        if(cosAngle < (1.0 - 1e-6))
            rotAngle = acos(cosAngle);

        Eigen::Vector3d rotAxis = currNormal;
        if(rotAngle > 1e-6)
            rotAxis = currNormal.cross(targetNormal).normalized();

#if defined(ENABLE_DEBUG_DATA)
        data.rotationAngles.at(i) = rotAngle;
        data.rotationAxis.at(i)   = rotAxis;
#endif

        // Computing new target normal
        bool hasSingleFixedEdge = triangleHasSingleFixedEdge(data,  i);
        if(hasSingleFixedEdge)
        {
            auto fixedEdgeVIDs = triangleFixedEdgeVIDs(data, i);

            const Eigen::Vector3d &fixedEdgeV0 = data.currSolution.row(fixedEdgeVIDs.first);
            const Eigen::Vector3d &fixedEdgeV1 = data.currSolution.row(fixedEdgeVIDs.second);

            Eigen::Vector3d fixedEdgeVec = fixedEdgeV1 - fixedEdgeV0;
            fixedEdgeVec.normalize();

            Eigen::Vector3d crossN_E  = currNormal.cross(fixedEdgeVec);
            Eigen::Vector3d crossTN_E = targetNormal.cross(fixedEdgeVec);

            crossN_E.normalize();
            crossTN_E.normalize();

            Eigen::Matrix3d currFrame;
            currFrame << fixedEdgeVec.x(), crossN_E.x(), currNormal.x(),
                         fixedEdgeVec.y(), crossN_E.y(), currNormal.y(),
                         fixedEdgeVec.z(), crossN_E.z(), currNormal.z();

            Eigen::Matrix3d targetFrame;
            targetFrame << fixedEdgeVec.x(), crossTN_E.x(), targetNormal.x(),
                           fixedEdgeVec.y(), crossTN_E.y(), targetNormal.y(),
                           fixedEdgeVec.z(), crossTN_E.z(), targetNormal.z();

            Eigen::Matrix3d transMat = targetFrame * currFrame.transpose();
            //data.targetRotations.at(i) = transMat;

            Eigen::Matrix3d rotMat = Eigen::Matrix3d::Identity();
            if(rotAngle > 1e-5)
                rotMat = Eigen::AngleAxisd(rotAngle, fixedEdgeVec).toRotationMatrix();

            data.targetRotations.at(i) = rotMat;

#if defined(ENABLE_DEBUG_DATA)
            data.origFrameVectors[0].at(i) = fixedEdgeVec;
            data.origFrameVectors[1].at(i) = crossN_E;
            data.origFrameVectors[2].at(i) = currNormal;

            data.targetFrameVectors[0].at(i) = fixedEdgeVec;
            data.targetFrameVectors[1].at(i) = crossTN_E;
            data.targetFrameVectors[2].at(i) = targetNormal;

            //logTargetTransformation(data.targetRotationsLogFN.c_str(), data.currIteration, i,
            //                        data.gurobiFailures.at(i), isTriangleAccessible(data, i),
            //                        data.isTriangleOnActiveSet.at(i), rotAngle, data.millingDir,
            //                        currNormal, targetNormal, currFrame, targetFrame,
            //                        crossN_E, crossTN_E, fixedEdgeVec);
#endif
        }
        else
        {
            Eigen::Matrix3d rotMat = Eigen::Matrix3d::Identity();
            if(rotAngle > 1e-5)
                rotMat = Eigen::AngleAxisd(rotAngle, Eigen::Vector3d(rotAxis.x(), rotAxis.y(), rotAxis.z())).toRotationMatrix();

            data.targetRotations.at(i) = rotMat;

#if defined(ENABLE_DEBUG_DATA)
            const Eigen::Vector3d &v0 = data.currSolution.row(data.F(i, 0));
            const Eigen::Vector3d &v1 = data.currSolution.row(data.F(i, 1));
            const Eigen::Vector3d &v2 = data.currSolution.row(data.F(i, 2));

            Eigen::Vector3d e10 = v1 - v0;
            Eigen::Vector3d e20 = v2 - v0;
            Eigen::Vector3d e30 = currNormal;
            e10.normalize();
            e20.normalize();
            e30.normalize();

            Eigen::Vector3d e10T = rotMat * e10;
            Eigen::Vector3d e20T = rotMat * e20;
            Eigen::Vector3d e30T = rotMat * e30;

            data.origFrameVectors[0].at(i) = e10;
            data.origFrameVectors[1].at(i) = e20;
            data.origFrameVectors[2].at(i) = e30;

            data.targetFrameVectors[0].at(i) = e10T;
            data.targetFrameVectors[1].at(i) = e20T;
            data.targetFrameVectors[2].at(i) = e30T;

            /*logTargetTransformation(data.targetRotationsLogFN.c_str(), data.currIteration, i,
                                    data.gurobiFailures.at(i), isTriangleAccessible(data, i),
                                    data.isTriangleOnActiveSet.at(i), rotAngle,
                                    data.millingDir, currNormal, targetNormal, rotMat,
                                    v0, v1, v2, e10, e20, e30, e10T, e20T, e30T);*/
#endif
        }
    }
}

void computeRotationsConfidence(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

//#pragma omp parallel for
    for(size_t i = 0; i < numFaces; ++i)
    {
        if(!data.isTriangleOnActiveSet.at(i))
            continue;

        const Eigen::Vector3d &targetNormal = data.targetNormals.at(i);

        double maxRingAngle = -DBL_MAX;

        int numAdjacentTris = 0;
        const auto &trisOnRing = data.trianglesRing.at(i);
        for(int adjFid : trisOnRing)
        {
            // Ignore triangles that are located on fixed regions
            if(isFixedTriangle(data, adjFid))
                continue;

            const Eigen::Vector3d &adjNormal = data.targetNormals.at(adjFid);

            // Avoiding nan values generated by acos(1.0)
            const double cosAngle = targetNormal.dot(adjNormal);

            double angle = 0.0;
            if(cosAngle < (1.0 - 1e-6))
                angle = acos(cosAngle);

            maxRingAngle = std::max(angle, maxRingAngle);
            numAdjacentTris++;
        }

        if(numAdjacentTris == 0)
        {
            printf("Error while computing confidence level of a target rotation. ");
            printf("Triangle %d does not have non-fixed neighbors.\n", i);
            for(int adjFid : trisOnRing)
                printf("    AdjFID: %d   IsFixed: %d\n", adjFid, isFixedTriangle(data, adjFid));

           /* Eigen::MatrixXi FACES(trisOnRing.size(), 3);
            int row = 0;
            for(int adjFid : trisOnRing)
            {
                FACES(row, 0) = data.F(adjFid, 0);
                FACES(row, 1) = data.F(adjFid, 1);
                FACES(row, 2) = data.F(adjFid, 2);
                row++;
            }

            std::string fnTemp = fs_utils::joinPath(data.debugFolder, "ring.obj");
            saveOBJ(fnTemp.c_str(),data.V, FACES);*/

            throw std::runtime_error(std::string("Error while computing confidence level of a target rotation.") +
                                     " Triangle #" + std::to_string(i) + " has no valid neighbor.");
        }

        data.confidenceDegree.at(i) = 1.0 - (maxRingAngle / M_PI);
    }
}

void computeAccessibilityWeight(OptimizationData &data)
{
    const size_t numFaces = data.F.rows();

    // Computing per-triangle error
#pragma omp parallel for
    for(size_t i = 0; i < numFaces; ++i)
    {
        double error = 0.0;
        if(data.isTriangleOnActiveSet.at(i) && !isTriangleAccessible(data, i))
        {
            const Eigen::Vector3d &currNormal = data.currNormals.at(i);
            error = fabs(currNormal.dot(data.millingDir));
        }

        data.trianglesAccessibilityError.at(i) = error;
    }

#if !defined(PER_PATCH_LOCAL_AVERAGE)
    int allValidTrianglesCount = 0;
    data.allAVGError           = 0.0;
#endif

    // Computing per-patch average error

    // TODO: remove it
    //data.perPatchAVGError.resize(numPatches);
    const int numPatches = data.smoothGroups.patches.size();
#pragma omp parallel for
    for(int i = 0; i < numPatches; ++i)
    {
        double avgError   = 0.0;
        int    errorCount = 0;
        for(int fid : data.smoothGroups.patches.at(i))
            if(data.isTriangleOnActiveSet.at(fid) && !isTriangleAccessible(data, fid))
            {
                avgError += data.trianglesAccessibilityError.at(fid);
                errorCount++;

#if !defined(PER_PATCH_LOCAL_AVERAGE)
                allValidTrianglesCount++;
                data.allAVGError += data.trianglesAccessibilityError.at(fid);
#endif
            }

        if(errorCount > 0)
            avgError /= errorCount;
        else
            avgError = 1e-4; // TODO: move it to a common place

        //data.perPatchAVGError.at(i) = avgError;
    }

#if !defined(PER_PATCH_LOCAL_AVERAGE)
    if(allValidTrianglesCount > 0)
        data.allAVGError /= allValidTrianglesCount;
    else
        data.allAVGError = 1e-4; // TODO: move it to a common place
#endif


#pragma omp parallel for
    for(size_t i = 0; i < numFaces; ++i)
    {
        double weight = 0.0;
        if(data.isTriangleOnActiveSet.at(i) && !isTriangleAccessible(data, i))
        {
//#if defined(PER_PATCH_LOCAL_AVERAGE)
//            const int patchID     = data.triActiveSetPatchID.at(i);
//            const double avgError = data.perPatchAVGError.at(patchID);
//            weight = data.trianglesAccessibilityError.at(i) / avgError;
//#else
            weight = data.trianglesAccessibilityError.at(i) / data.allAVGError;
//#endif
        }

        data.trianglesAccessibilityWeight.at(i) = weight;
    }
}

double solveForNewPositions(OptimizationData &data)
{
    const size_t numVerts = data.V.rows();
    const size_t numFaces = data.F.rows();
    const size_t numConstrainedVerts = data.hardConstraints.size();

    const Eigen::Matrix3d IDENTITY = Eigen::Matrix3d::Identity();

    std::vector<Eigen::Triplet<double>> entries;

    // TODO: temporary
    //std::string fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_weights.txt");
    //std::ofstream weightsFile(fn);
    std::vector<int> yankedTriangles;

    Eigen::VectorXd bx = Eigen::VectorXd::Zero(numFaces * 3 + numVerts);
    Eigen::VectorXd by = Eigen::VectorXd::Zero(numFaces * 3 + numVerts);
    Eigen::VectorXd bz = Eigen::VectorXd::Zero(numFaces * 3 + numVerts);
    Eigen::VectorXd w  = Eigen::VectorXd::Zero(numFaces * 3 + numVerts);

    int currRow = 0;
    for (unsigned int fid = 0; fid < numFaces; ++fid)
    {
        int vid0 = data.F(fid, 0);
        int vid1 = data.F(fid, 1);
        int vid2 = data.F(fid, 2);
        int vid3 = (int) numVerts + fid;

        const Eigen::Vector3d &v0 = data.currSolution.row(vid0);
        const Eigen::Vector3d &v1 = data.currSolution.row(vid1);
        const Eigen::Vector3d &v2 = data.currSolution.row(vid2);

        Eigen::Vector3d v3;
        Eigen::Matrix3d coeffs;
        triangleVerticesToLocalFrame(v0, v1, v2, v3, coeffs);

        Eigen::Matrix3d coeffs_inv = coeffs.inverse();

        const bool isAccessible           = isTriangleAccessible(data, fid);
        const bool isOnActiveSet          = data.isTriangleOnActiveSet.at(fid);
        const bool isOnExtendedActiveSet  = data.isTriangleOnExtendedActiveSet.at(fid);

        if(isOnActiveSet || isOnExtendedActiveSet)
        {
            // Targeting rotation matrices
            // \psi_f * ||V'^{-1}V - T_F||^2
            //
            //      where \psi_f = \psi_1 + \psi_2
            //
            // \psi_1 = 0 , f is accessible
            //        = e / avg_error * constrainedWeight, otherwise
            //
            // \psi_2 = 11 , f is on ActiveSet
            //        = 1  , f is on ExtendedActiveSet and f is not on ActiveSet

            double psi_1 = 0.0;
            if(!isAccessible)
                psi_1 = data.trianglesAccessibilityWeight.at(fid) * data.constrainedWeight; // Offending weight

            double psi_2 = data.extendedActiveSetWeight;
            //if(isOnActiveSet)
                psi_2 += data.activeSetWeight;

            double weight = psi_1 + psi_2;

#if defined(STRONGER_WEIGHT_TO_SMALL_PATCHES)
            //const int patchID = data.triActiveSetPatchID.at(fid);
            //if(data.activeSetPatchSize.at(patchID) <= 2)
            //    weight *= 100;

            //if(isBoostedTriangle(data, fid))
            //{
            //    weight *= 1000;
            //    yankedTriangles.push_back(fid);
            //}
#endif

            /*weightsFile << "Triangle " << fid << " OnExtendedActiveSet" << std::endl;
            weightsFile << "    psi_1: " << psi_1 << std::endl;
            weightsFile << "    psi_2: " << psi_2 << std::endl;
            weightsFile << "    boost: " << isBoostedTriangle(data, fid) << std::endl;
            weightsFile << "    error: " << data.trianglesAccessibilityError.at(fid) << std::endl;
            weightsFile << "    relE : " << data.trianglesAccessibilityWeight.at(fid) << std::endl;*/
#if defined(PER_PATCH_LOCAL_AVERAGE)
            //weightsFile << "    patch: " << data.triActiveSetPatchID.at(fid) << std::endl;
            /*if(data.triActiveSetPatchID.at(fid) >= 0)
                weightsFile << "    avgE : " << data.perPatchAVGError.at(data.triActiveSetPatchID.at(fid)) << std::endl << std::endl;*/
#else
            //weightsFile << "    avgE : " << data.allAVGError << std::endl << std::endl;
#endif
            //weightsFile << "    weight: " << weight << std::endl;

            const Eigen::Matrix3d *target_rot = &data.targetRotations.at(fid);
            for (int i = 0; i < 3; ++i)
            {
                const auto &coeffs = coeffs_inv.col(i);

                entries.emplace_back(currRow, vid0, -(coeffs(0) + coeffs(1) + coeffs(2)));
                entries.emplace_back(currRow, vid1, coeffs(0));
                entries.emplace_back(currRow, vid2, coeffs(1));
                entries.emplace_back(currRow, vid3, coeffs(2));

                bx[currRow] = (*target_rot)(0, i);
                by[currRow] = (*target_rot)(1, i);
                bz[currRow] = (*target_rot)(2, i);
                w [currRow] = weight;

                currRow++;
            }

            // TODO: make it work again
//#if defined(ENABLE_DEBUG_DATA)
//            logFirstEnergyTermWeights(data.weightLogFN.c_str(), fid, data.currIteration,
//                                      isOnActiveSet, isAccessible, offendingWeight,
//                                      data.constrainedWeight, confidenceLevel, weight);
//#endif
        }
        else
        {
            // Targeting Identity transformation
            // \phi * ||V'^{-1}V - I||^2
            //
            //      where \phi = unconstrainedWeight
            const double weight = data.unconstrainedWeight;

            /*weightsFile << "Triangle " << fid << " Unconstrained" << std::endl;
            weightsFile << "    phi: " << weight << std::endl << std::endl;*/

            const Eigen::Matrix3d &target_rot = IDENTITY;
            for (int i = 0; i < 3; ++i)
            {
                const auto &coeffs = coeffs_inv.col(i);

                entries.emplace_back(currRow, vid0, -(coeffs(0) + coeffs(1) + coeffs(2)));
                entries.emplace_back(currRow, vid1, coeffs(0));
                entries.emplace_back(currRow, vid2, coeffs(1));
                entries.emplace_back(currRow, vid3, coeffs(2));

                bx[currRow] = target_rot(0, i);
                by[currRow] = target_rot(1, i);
                bz[currRow] = target_rot(2, i);
                w [currRow] = weight;

                currRow++;
            }
        }
    }

    //std::unordered_set<int> extendedSet;
    //for(int f = 0; f < data.F.rows(); ++f) 
    //    if(data.isTriangleOnExtendedActiveSet.at(f))
    //        for(int i = 0; i < 3; ++i)
    //            extendedSet.insert(data.F(f, i));

    // Boundary conditions
    for(int i = 0; i < numVerts; ++i)
    {
        const Eigen::Vector3d &v = data.V.row(i);

        if(isFixedVertex(data, i))
        {
            entries.emplace_back(currRow, i, 1.0);

            bx[currRow] = v[0];
            by[currRow] = v[1];
            bz[currRow] = v[2];
            w [currRow] = data.bcWeight;
        }
        //else if(extendedSet.find(i) != extendedSet.end() &&
        //        !data.isTriangleOnActiveSet.at(i))
        //{
        //    // Delta laplacian term
        //    const auto &adjV2V = data.adjV2V.at(i);

        //    Eigen::Vector3d initialDelta = v;
        //    for (int j : adjV2V)
        //      initialDelta = initialDelta - (Eigen::Vector3d) data.V.row(j);

        //    entries.emplace_back(currRow, i, 1.0);
        //    for (int j : adjV2V)
        //      entries.emplace_back(currRow, j, -1.0);

        //    bx[currRow] = initialDelta.x();
        //    by[currRow] = initialDelta.y();
        //    bz[currRow] = initialDelta.z();
        //    w[currRow]  = data.laplacianWeight;
        //}

        currRow++;
    }

    // TODO: temporary
   /* std::string fn2 = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_yanked.obj");
    saveOBJ(fn2.c_str(), data.currSolution, data.F, yankedTriangles);*/

    assert(bx.rows() == by.rows() == bz.rows() == w.rows());

    const size_t numRows = bx.rows();
    const size_t numCols = numVerts + numFaces; // number of vertices plus one extra per triangle (v4);

    Eigen::SparseMatrix<double> A((int) numRows, (int) numCols);
    A.setFromTriplets(entries.begin(), entries.end());

    Eigen::SparseMatrix<double> At    = A.transpose();
    Eigen::SparseMatrix<double> AtWA  = At * w.asDiagonal() * A;
    Eigen::VectorXd             AtWbx = At * w.asDiagonal() * bx;
    Eigen::VectorXd             AtWby = At * w.asDiagonal() * by;
    Eigen::VectorXd             AtWbz = At * w.asDiagonal() * bz;

    Eigen::SimplicialLLT<Eigen::SparseMatrix<double>> solver(AtWA);
    assert(solver.info() == Eigen::Success);

    std::cout << "solver.info() == Eigen::Success: " << (solver.info() == Eigen::Success) << std::endl;

    Eigen::VectorXd x = solver.solve(AtWbx).eval();
    Eigen::VectorXd y = solver.solve(AtWby).eval();
    Eigen::VectorXd z = solver.solve(AtWbz).eval();

    // TODO: temporary
    //{
    //    // Saving before snapping
    //    Eigen::MatrixXd newV(numVerts, 3);

    //    for(int i = 0; i < numVerts; ++i)
    //       newV.row(i) << x(i), y(i), z(i);

    //    fn = fs_utils::joinPath(data.debugFolder, "iter_" + std::to_string(data.currIteration) + "_before_snap" + ".obj");
    //    saveOBJ(fn.c_str(), newV, data.F);
    //}

    // Snapping boundary conditions
#pragma omp parallel for
    for(int i = 0; i < numVerts; ++i)
    {
        if(!isFixedVertex(data, i))
            continue;

        x(i) = data.V(i, 0);
        y(i) = data.V(i, 1);
        z(i) = data.V(i, 2);
    }

    double avgVertChange = 0.0;
#pragma omp parallel for reduction(+:avgVertChange)
    for(int i = 0; i < numVerts; ++i)
    {
        if(isFixedVertex(data, i))
            continue;

        const Eigen::Vector3d &v = data.currSolution.row(i);

        double dist = (Eigen::Vector3d(x(i), y(i), z(i)) - v).norm();
        avgVertChange += dist;

        data.currSolution.row(i) << x(i), y(i), z(i);
    }

    /*{
        std::vector<double> verts(x.rows() * 3);
        for(int i = 0; i < x.rows(); ++i)
        {
            verts.at(i * 3 + 0) = x(i);
            verts.at(i * 3 + 1) = y(i);
            verts.at(i * 3 + 2) = z(i);
        }

        std::vector<int> tris(data.F.rows() * 3);
        for(int i = 0; i < data.F.rows(); ++i)
        {
            tris.at(i * 3 + 0) = data.F(i, 0);
            tris.at(i * 3 + 1) = data.F(i, 1);
            tris.at(i * 3 + 2) = data.F(i, 2);
        }
            
        std::string fn = fs_utils::joinPath(data.debugFolder, "deformed_iter_" + std::to_string(data.currIteration) + ".obj");
        saveOBJ(fn.c_str(), verts, tris);
    }*/

    return avgVertChange / numVerts;
}

// Returns <#non accessible triangles, non accessible area>
std::pair<int, double> computeNonAccessibleAreaInfo(const OptimizationData &data, bool useHighPrecision)
{
    const size_t numFaces = data.F.rows();

    const auto &accessibility = useHighPrecision ? data.isTriangleAccessible  : data.isTriangleAccessibleLowPrecision;

    int    numNonAccessibleTris = 0;
    double nonAccessibleArea    = 0.0;
#pragma omp parallel for reduction(+: numNonAccessibleTris) reduction(+: nonAccessibleArea)
    for(size_t i = 0; i < numFaces; ++i)
    {
        bool isAccessible = accessibility.at(i) != AccessibilityType::NEITHER;
        if(isFixedTriangle(data, i) || isAccessible)
            continue;

        numNonAccessibleTris++;
        nonAccessibleArea += data.triangleArea.at(i);
    }

    return {numNonAccessibleTris, nonAccessibleArea};
}

//void exportIterationData(const OptimizationData &data, double iter)
//{
//    const int numVerts = (int) data.V.rows();
//    const int numFaces = (int) data.F.rows();
//
//    std::vector<bool> hasFixedEdge(numFaces);
//    std::vector<bool> fixedTriangle(numFaces);
//    std::vector<bool> boostedTriangle(numFaces);
//#pragma omp parallel for
//    for(int i = 0; i < numFaces; ++i)
//    {
//        hasFixedEdge.at(i)    = triangleHasSingleFixedEdge(data, i);
//        fixedTriangle.at(i)   = isFixedTriangle(data, i);
//        boostedTriangle.at(i) = isBoostedTriangle(data, i);
//    }
//
//    std::vector<bool> fixedVertex(numVerts, false);
//#pragma omp parallel for
//    for(int vid : data.hardConstraints)
//        fixedVertex.at(vid) = true;
//
//    /*std::string fn = fs_utils::joinPath(data.debugFolder, "in_data_iter_" + std::to_string(data.currIteration) + ".vtk");
//    exportOptimizationDataToVTK(fn.c_str(), data.currSolution, data.F,
//                                fixedTriangle, fixedVertex, data.isTriangleOnActiveSet, data.isTriangleOnExtendedActiveSet,
//                                data.isTriangleAccessible, hasFixedEdge, data.trianglesAccessibilityError, data.confidenceDegree,
//                                data.trianglesAccessibilityWeight, data.currNormals, data.beforeSmoothingTargetNormals,
//                                data.targetNormals, data.origFrameVectors[0], data.origFrameVectors[1],
//                                data.origFrameVectors[2], data.targetFrameVectors[0], data.targetFrameVectors[1],
//                                data.targetFrameVectors[2], data.millingDir);
//
//    exportOptimizationDataToOBJ(data.debugFolder.c_str(), iter, data.currSolution,
//                                data.F, data.isTriangleOnActiveSet, data.isTriangleOnExtendedActiveSet,
//                                data.isTriangleAccessible, data.isTriangleAccessibleLowPrecision, fixedTriangle,
//                                boostedTriangle, data.confidenceDegree, data.currNormals, data.beforeSmoothingTargetNormals,
//                                data.targetNormals, data.millingDir);*/
//}

/*oid exportInputData(const OptimizationData &data)
{
    const int numVerts = (int) data.V.rows();
    const int numFaces = (int) data.F.rows();

    std::vector<bool> hasFixedEdge(numFaces);
    std::vector<bool> fixedTriangle(numFaces);
#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        hasFixedEdge.at(i)  = triangleHasSingleFixedEdge(data, i);
        fixedTriangle.at(i) = isFixedTriangle(data, i);
    }

    std::vector<bool> fixedVertex(numVerts, false);
#pragma omp parallel for
    for(int vid : data.hardConstraints)
        fixedVertex.at(vid) = true;

    {
        std::string fn = fs_utils::joinPath(data.debugFolder, "input_model.vtk");
        exportModelBasicInfoToVTK(fn.c_str(), data.V, data.F, fixedVertex, hasFixedEdge, fixedTriangle);
    }

}*/

//void resetLogFiles(const OptimizationData &data)
//{
//    std::vector<std::string> filenames;
//    filenames.push_back(data.gurobiFailureFN);
//    filenames.push_back(data.iterationsLogFN);
//    filenames.push_back(data.targetRotationsLogFN);
//    filenames.push_back(data.weightLogFN);
//
//    resetLogFiles(filenames);
//}

void logIterationConvergence(const OptimizationData &data, const bool consoleEnabled)
{
    bool lowPrecision = false;
    auto nonAccessibleInfoLP   = computeNonAccessibleAreaInfo(data, lowPrecision);
    int numNonAccessibleTrisLP = nonAccessibleInfoLP.first;
    double nonAccessibleAreaLP = nonAccessibleInfoLP.second;

    bool highPrecision = true;
    auto nonAccessibleInfoHP   = computeNonAccessibleAreaInfo(data, highPrecision);
    int numNonAccessibleTrisHP = nonAccessibleInfoHP.first;
    double nonAccessibleAreaHP = nonAccessibleInfoHP.second;
    
    logIterationConvergence(data.iterationsLogFN.c_str(), -1,
                            numNonAccessibleTrisHP, nonAccessibleAreaHP, numNonAccessibleTrisLP, nonAccessibleAreaLP,  data.nonFixedArea,
                            0.0, data.minChangeTol, consoleEnabled);
}

void logIterationConvergence(const OptimizationData &data, const double avgChange, const bool consoleEnabled)
{
    bool lowPrecision = false;
    auto nonAccessibleInfoLP   = computeNonAccessibleAreaInfo(data, lowPrecision);
    int numNonAccessibleTrisLP = nonAccessibleInfoLP.first;
    double nonAccessibleAreaLP = nonAccessibleInfoLP.second;

    bool highPrecision = false;
    auto nonAccessibleInfoHP   = computeNonAccessibleAreaInfo(data, highPrecision);
    int numNonAccessibleTrisHP = nonAccessibleInfoHP.first;
    double nonAccessibleAreaHP = nonAccessibleInfoHP.second;
    
    logIterationConvergence(data.iterationsLogFN.c_str(), data.currIteration,
                            numNonAccessibleTrisHP, nonAccessibleAreaHP, numNonAccessibleTrisLP, nonAccessibleAreaLP,  data.nonFixedArea,
                            avgChange, data.minChangeTol, consoleEnabled);
}

std::unordered_set<int> getSmoothableVerts(const OptimizationData &data)
{
    std::unordered_set<int> smoothableVerts;

    const int numFaces = data.F.rows();
#pragma omp parallel for
    for(int f = 0; f < numFaces; ++f)
    {
        if(!data.isTriangleOnActiveSet.at(f))
            continue;

        for(int i = 0; i < 3; ++i)
        {
            if(isFixedVertex(data, data.F(f, i)))
                continue;

#pragma omp critical
            smoothableVerts.insert(data.F(f, i));
        }
    }

    return smoothableVerts;
}

void preProcessMesh(OptimizationData &data, int numRings)
{
    const size_t numFaces = data.F.rows();

    auto addRing = [&data](std::unordered_set<int> &ring)
    {
        const std::unordered_set<int> currRing = ring;

        for(int vid : currRing)
        {
            const auto &adjVerts = data.adjV2V.at(vid);
            for(int adjVID : adjVerts)
                if(!isFixedVertex(data, adjVID))
                    ring.insert(adjVID);
        }
    };

    // Get the set of vertices located on non-accessible areas
    std::unordered_set<int> vertsToBeSmoothed;
    for(int fid = 0; fid < numFaces; ++fid)
    {
        if(isTriangleAccessible(data, fid))
            continue;

        for(int i = 0; i < 3; ++i)
            if(!isFixedVertex(data, data.F(fid, i)))
                vertsToBeSmoothed.insert(data.F(fid, i));
    }

    for(int i = 0; i < numRings; ++i)
        addRing(vertsToBeSmoothed);

   /* {
        std::string fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_smooth_points.obj");
        std::ofstream temp(fn);
            for(int vid : vertsToBeSmoothed)
                temp << "v " << data.currSolution(vid, 0) << " " << data.currSolution(vid, 1) << " " << data.currSolution(vid, 2) << std::endl;
    }*/

    smoothMeshVerts(8, 0.7, data.currSolution, data.F, data.adjV2V, vertsToBeSmoothed, data.currSolution);
}

void increaseMileability(OptimizationData &data)
{
    updateCurrentNormalsAndAreas(data);
    //definePerPatchAreaBoostTolerance(data);
    initializeNonFixedArea(data);
    updateAccessibility(data);
    updateAccessibilityLowPrecision(data);

    /*{
        std::string fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityHP_initial.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, data.isFixedTriangle, data.isTriangleAccessible);

        fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityLP_initial.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, data.isFixedTriangle, data.isTriangleAccessibleLowPrecision);
    }*/

    // Check if there is anything to deform
    {
        bool useHighPrecision    = true;
        auto nonAccessibleInfo   = computeNonAccessibleAreaInfo(data, useHighPrecision);
        int numNonAccessibleTris = nonAccessibleInfo.first;
        double nonAccessibleArea = nonAccessibleInfo.second;

        if(numNonAccessibleTris == 0)
        {
            printf(".... Nothing to be deformed.\n");
            return;
        }
    }

#if defined(ENABLE_PRE_SMOOTHING_STEP)
    preProcessMesh(data, 1);
    updateCurrentNormalsAndAreas(data);
    updateAccessibility(data);
    updateAccessibilityLowPrecision(data);
	printf("ENABLE_PER_SMOOTHING_STEP ACTIVE!!!\n");
	throw std::runtime_error("ENABLE_PER_SMOOTHING_STEP ACTIVE!!!");
#endif

    logIterationConvergence(data, true);

    /*{
        std::string fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityHP_initial_smooth.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, data.isFixedTriangle, data.isTriangleAccessible);

        fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityLP_initial_smooth.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, data.isFixedTriangle, data.isTriangleAccessibleLowPrecision);
    }*/

    while(true)
    {
        augmentActiveSet(data);
        computeExtendedActiveSet(data);
        //computeActiveSetPatches(data);
        computeSmoothPatches(data);
        computeYankPatches(data);
        computeTargetNormals(data);
        smoothTargetNormals(data);
        computeTargetRotations(data);
        computeRotationsConfidence(data);
        computeAccessibilityWeight(data);
        //exportIterationData(data, data.currIteration);

        double avgChange = solveForNewPositions(data);

        updateCurrentNormalsAndAreas(data);

        //exportIterationData(data, data.currIteration + 0.5);

        updateAccessibility(data);
        updateAccessibilityLowPrecision(data);

        bool useHighPrecision = false;
        auto nonAccessibleInfo   = computeNonAccessibleAreaInfo(data, useHighPrecision);
        int numNonAccessibleTris = nonAccessibleInfo.first;
        double nonAccessibleArea = nonAccessibleInfo.second;

        logIterationConvergence(data, avgChange, true);

        data.currIteration++;
        if(data.currIteration   > data.maxIterations || 
           avgChange            < data.minChangeTol  ||
           numNonAccessibleTris == 0)
        {
            //if(data.currIteration > 3)
            {
               // exportIterationData(data, data.currIteration);
                break;
            }
        }
    }

    {
        std::vector<bool> fixedTriangle(data.F.rows());
    #pragma omp parallel for
        for(int i = 0; i < data.F.rows(); ++i)
            fixedTriangle.at(i) = isFixedTriangle(data, i);

        std::string fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityHP_final.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, fixedTriangle, data.isTriangleAccessible);

        fn = fs_utils::joinPath(data.outFolder, std::string(data.modelName) + "_accessibilityLP_final.obj");
        exportAccessibilityOBJ(fn.c_str(), data.currSolution, data.F, fixedTriangle, data.isTriangleAccessibleLowPrecision);
    }
}

Eigen::MatrixXd forceMileability(const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &F,
                                 const std::vector<std::vector<int>> &adjV2V,
                                 const std::vector<std::vector<int>> &adjV2F,
                                 const Eigen::MatrixXi               &adjF2F,
                                 const std::unordered_set<int>       &hardConstraints,
                                 const AccessibilityFunc             &accessibilityFunc,
                                 const Eigen::Vector3d               &millingDir,
                                 const int   maxNumIterations,
                                 const char *outFolder,
                                 const char *modelName,
                                 const char *debugFolder)
{
    OptimizationData data(V, F, adjV2V, adjV2F, adjF2F, hardConstraints, accessibilityFunc);
    data.millingDir           = millingDir;
    data.currSolution         = V;
    data.constrainedWeight    = 1000.0;
    data.unconstrainedWeight  = 1.0;
    data.extendedActiveSetWeight = 1.0;
    data.activeSetWeight         = 10.0;
    data.bcWeight             = 1e8;
    data.laplacianWeight      = 10.0;
    data.currIteration        = 0;
    data.maxIterations        = maxNumIterations;
    data.gurobiFailureFN      = std::string(debugFolder) + "/gurobiFailures.log";
    data.targetRotationsLogFN = std::string(debugFolder) + "/targetRotations.log";
    data.iterationsLogFN      = std::string(debugFolder) + "/optimization.log";
    data.weightLogFN          = std::string(debugFolder) + "/weights.log";
    data.debugFolder          = debugFolder;
    data.debugEnabled         = (bool) debugFolder;
    data.outFolder = outFolder;
    data.modelName = modelName;

    //resetLogFiles(data);
    allocateOptimizationVectors(data);
    defineTrianglesRing(data);
    defineMinChangeTolerance(data);
    defineFixedTriangles(data);
    defineFixedEdgeInfo(data);
    //exportInputData(data);

    increaseMileability(data);

    return data.currSolution;
}
