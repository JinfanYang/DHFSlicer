#include "smooth_target_normals.h"
#include <unordered_set>
#include <unordered_map>

// TODO: temp
#include <fstream>
#include <string>
#include "debug_utils/saveOBJ.h"

// TODO: remove it
const char* AccessibilityTypeStr(AccessibilityType accType)
{
    if(accType == AccessibilityType::POSITIVE_DIR)
        return "POSITIVE_DIR";
    else if(accType == AccessibilityType::NEGATIVE_DIR)
        return "NEGATIVE_DIR";
    else if(accType == AccessibilityType::BOTH_DIRS)
        return "BOTH_DIRS";
    else if(accType == AccessibilityType::NEITHER)
        return "NEITHER";
    else
        return "ERROR"; // Killing warning
}

struct SmoothGroups
{
    std::vector<std::vector<int>> groups;
    std::unordered_set<int> triOnAnyGroup; // TODO: remove it
    std::unordered_map<int, int> triToGroupID; 
};

// TODO: remove it from here
Eigen::MatrixXi filterFaces(const Eigen::MatrixXi  &F,
                            const std::vector<int> &filteredFaces)
{
    Eigen::MatrixXi NF(filteredFaces.size(), 3);
#pragma omp parallel for
    for(int i = 0; i < filteredFaces.size(); ++i)
        NF.row(i) = F.row(filteredFaces.at(i));

    return NF;
}

void buildActiveSetSmoothGroup(const int numRings,
                               const Eigen::MatrixXi &F,
                               const std::vector<std::vector<int>> &adjV2F,
                               const Eigen::MatrixXi               &adjF2F,
                               const std::vector<bool>             &isTriOnActiveSet,
                               const std::vector<bool>             &isTriOnExtendedActiveSet,
                               const std::vector<bool>             &isTriFixed,
                               SmoothGroups                        &activeSetGroups)
{
    const int numFaces = F.rows();

    // First ring has active set triangles that has an edge on the active_set's border
    activeSetGroups.groups.emplace_back();
    for(int f = 0; f < numFaces; ++f)
    {
        const bool isOnActiveSet = isTriOnActiveSet.at(f);

        if(!isOnActiveSet)
            continue;

        for(int i = 0; i < 3; ++i)
        {
            const int adjF = adjF2F(f, i);
            if(isTriOnExtendedActiveSet.at(adjF) &&
               activeSetGroups.triOnAnyGroup.find(adjF) == activeSetGroups.triOnAnyGroup.end())
            {
                activeSetGroups.groups.back().push_back(f);
                activeSetGroups.triOnAnyGroup.insert(f);
                activeSetGroups.triToGroupID[f] = activeSetGroups.groups.size() - 1;
                break;
            }
        }
    }
    
    // Adding a second row of triangles that are on the active set and has a vertex on its border
    activeSetGroups.groups.emplace_back();
    for(int f = 0; f < numFaces; ++f)
    {
        const bool isOnExtendedActiveSet = isTriOnExtendedActiveSet.at(f);

        if(!isOnExtendedActiveSet)
            continue;

        for(int i = 0; i < 3; ++i)
        {
            const int vid = F(f, i);
            for(int adjF : adjV2F.at(vid))
            {
                if(isTriOnActiveSet.at(adjF) &&
                   activeSetGroups.triOnAnyGroup.find(adjF) == activeSetGroups.triOnAnyGroup.end())
                {
                    activeSetGroups.groups.back().push_back(adjF);
                    activeSetGroups.triOnAnyGroup.insert(adjF);
                    activeSetGroups.triToGroupID[adjF] = activeSetGroups.groups.size() - 1;
                }
            }
        }
    }
}

void initExtendedSetSmoothGroup(const int numRings,
                                const Eigen::MatrixXi &F,
                                const std::vector<std::vector<int>> &adjV2F,
                                const Eigen::MatrixXi               &adjF2F,
                                const std::vector<bool>             &isTriOnActiveSet,
                                const std::vector<bool>             &isTriOnExtendedActiveSet,
                                const std::vector<bool>             &isTriFixed,
                                SmoothGroups                        &extendedSetGroups)
{
    const int numFaces = F.rows();

    // Building first group on the borders of the active set
    extendedSetGroups.groups.emplace_back();

    for(int f = 0; f < numFaces; ++f)
    {
        const bool isOnExtendedSet = isTriOnExtendedActiveSet.at(f);
        if(!isOnExtendedSet)
            continue;

        for(int i = 0; i < 3; ++i)
        {
          const int adjF = adjF2F(f, i);
          if(isTriOnActiveSet.at(adjF))
          {
              extendedSetGroups.groups.back().push_back(f);
              extendedSetGroups.triOnAnyGroup.insert(f);
              extendedSetGroups.triToGroupID[f] = extendedSetGroups.groups.size() - 1;
              break;
          }
        }
    }
}

void addRingToExtendedSmoothGroup(const Eigen::MatrixXi               &F,
                                  const std::vector<std::vector<int>> &adjV2F,
                                  const Eigen::MatrixXi               &adjF2F,
                                  const std::vector<bool>             &isTriOnActiveSet,
                                  const std::vector<bool>             &isTriOnExtendedActiveSet,
                                  const std::vector<bool>             &isTriFixed,
                                  SmoothGroups                        &extendedSetGroups)
{
    const int numFaces = F.rows();
    extendedSetGroups.groups.emplace_back();

    //std::ofstream temp("d:\\smooth_groups_creation_" + std::to_string(extendedSetGroups.groups.size() - 2) + " .txt");

    const auto &prevGroup = extendedSetGroups.groups.at(extendedSetGroups.groups.size() - 2);

    //temp << "Previous Group Faces - Front: " << std::to_string(extendedSetGroups.groups.size() - 2) << std::endl;
    for(int f : prevGroup)
    {
      //  temp << "    prev Face: " << f << std::endl;
        for(int i = 0; i < 3; ++i)
        {
            int adjF = adjF2F(f, i);

        /*    temp << "        adj Face: " << adjF << std::endl;
            temp << "             onAnygroup: " << (extendedSetGroups.triOnAnyGroup.find(adjF) != extendedSetGroups.triOnAnyGroup.end()) << std::endl;*/
            if(extendedSetGroups.triOnAnyGroup.find(adjF) != extendedSetGroups.triOnAnyGroup.end()) // TODO: use triToGroupID
                continue;

            //temp << "             onExtendedSet: " << (isTriOnExtendedActiveSet.at(adjF)) << std::endl;
            if(isTriOnExtendedActiveSet.at(adjF))
            {
              //  temp << "             ADDED" << std::endl;

                extendedSetGroups.groups.back().push_back(adjF);
                extendedSetGroups.triOnAnyGroup.insert(adjF);
                extendedSetGroups.triToGroupID[adjF] = extendedSetGroups.groups.size() - 1;
            }
        }
    }

    if(extendedSetGroups.groups.back().size() == 0)
        extendedSetGroups.groups.erase(extendedSetGroups.groups.end() - 1);
}

void addIslandsToExtendedSmoothGroup(const Eigen::MatrixXi               &F,
                                     const std::vector<std::vector<int>> &adjV2F,
                                     const Eigen::MatrixXi               &adjF2F,
                                     const std::vector<bool>             &isTriOnActiveSet,
                                     const std::vector<bool>             &isTriOnExtendedActiveSet,
                                     const std::vector<bool>             &isTriFixed,
                                     SmoothGroups                        &extendedSetGroups)
{
    const int numFaces = F.rows();

    std::unordered_set<int> triOnAnyPrevGroup;
    for(const auto &group : extendedSetGroups.groups)
        for(int fid : group)
            triOnAnyPrevGroup.insert(fid);

    std::vector<int> islands;
    for(int fid = 0; fid < numFaces; ++fid)
    {
        if(triOnAnyPrevGroup.count(fid) == 0 && isTriOnExtendedActiveSet.at(fid))
            islands.push_back(fid);
    }

    if(islands.size() > 0)
    {
        extendedSetGroups.groups.push_back(islands);

        for(int fid : islands)
        {
            extendedSetGroups.triOnAnyGroup.insert(fid);
            extendedSetGroups.triToGroupID[fid] = extendedSetGroups.groups.size() - 1;
        }
    }
}

void exportDebugFiles(const Eigen::MatrixXd &V,
                      const Eigen::MatrixXi &F,
                      const SmoothGroups &activeSetSmothGroups,
                      const SmoothGroups &extendedSetSmothGroups,
                      const char         *baseFN)
{
    for(int i = 0; i < activeSetSmothGroups.groups.size(); ++i)
    {
        const Eigen::MatrixXi NF = filterFaces(F, activeSetSmothGroups.groups.at(i));

        std::string fn = std::string(baseFN) + "_active_smooth_group_" + std::to_string(i) + ".obj";
        saveOBJ(fn.c_str(), V, NF);
    }
    
    for(int i = 0; i < extendedSetSmothGroups.groups.size(); ++i)
    {
        const Eigen::MatrixXi NF = filterFaces(F, extendedSetSmothGroups.groups.at(i));

        std::string fn = std::string(baseFN) + "_extended_smooth_group_" + std::to_string(i) + ".obj";
        saveOBJ(fn.c_str(), V, NF);
    }
}

void smoothExtendedSet(const double smoothFactor,
                       const Eigen::MatrixXd &V,
                       const Eigen::MatrixXi &F,
                       const std::vector<std::vector<int>>  &adjV2F,
                       const Eigen::MatrixXi                &adjF2F,
                       const std::vector<bool>              &isTriOnActiveSet,
                       const std::vector<bool>              &isTriOnExtendedActiveSet,
                       const std::vector<bool>              &isTriFixed,
                       const std::vector<AccessibilityType> &triAccessibility,
                       const SmoothGroups                   &smoothGroups,
                       const int                             groupIDx,
                       std::vector<Eigen::Vector3d>         &targetNormals,
                       std::unordered_set<int>              *smoothedTris=nullptr)
{
    const std::vector<Eigen::Vector3d> prevNormals = targetNormals;
    const std::vector<int> &group = smoothGroups.groups.at(groupIDx);

// TODO: uncomment it
//#pragma omp parallel for
    for(int fid : group)
    {
        if(!isTriOnExtendedActiveSet.at(fid))
            continue;

        const auto accessibility = triAccessibility.at(fid);

        double den = 1.0;
        Eigen::Vector3d smoothN = prevNormals.at(fid);
        for(int f = 0; f < 3; ++f)
        {
            const int adjFID = adjF2F(fid, f);
            if(isTriFixed.at(adjFID))
                continue;

            const auto neighborAccessibility = triAccessibility.at(adjFID);

            bool isValidNeighbor = false;
            if(accessibility == AccessibilityType::BOTH_DIRS)
                isValidNeighbor = true;
            else if(neighborAccessibility == AccessibilityType::BOTH_DIRS)
                isValidNeighbor = true;
            else if(accessibility == neighborAccessibility || isTriOnActiveSet.at(adjFID))
                isValidNeighbor = true;

            if(isValidNeighbor)
            {
                const auto currFaceQuery = smoothGroups.triToGroupID.find(fid);
                const auto adjFaceQuery  = smoothGroups.triToGroupID.find(adjFID);

                if((currFaceQuery == smoothGroups.triToGroupID.end()) ||
                   (adjFaceQuery  == smoothGroups.triToGroupID.end() && isTriOnExtendedActiveSet.at(adjFID)))
                    throw std::runtime_error("Could not find groupID of a triangle in the extended smooth group.");

                const int currFrontID = currFaceQuery->second;
                const int adjFrontID  = (adjFaceQuery == smoothGroups.triToGroupID.end()) ? INT_MAX : adjFaceQuery->second;

                double weight = 1.0;
                if(isTriOnActiveSet.at(adjFID) || 
                   adjFrontID < currFrontID)
                    weight = 5.0;

                smoothN += prevNormals.at(adjFID) * weight;
                den += weight;
            }
        }

        smoothN /= den;
        smoothN.normalize(); // TODO: only normalize it
        targetNormals.at(fid) = smoothN;
        //targetNormals.at(fid) = (1.0 - smoothFactor) * prevNormals.at(fid) +
        //                               smoothFactor  * smoothN;

        if(smoothedTris)
            smoothedTris->insert(fid);
    }
}

void smoothActiveSet(const double smoothFactor,
                     const Eigen::MatrixXd &V,
                     const Eigen::MatrixXi &F,
                     const std::vector<std::vector<int>>  &adjV2F,
                     const Eigen::MatrixXi                &adjF2F,
                     const std::vector<bool>              &isTriOnActiveSet,
                     const std::vector<bool>              &isTriOnExtendedActiveSet,
                     const std::vector<bool>              &isTriFixed,
                     const std::vector<AccessibilityType> &triAccessibility,
                     const std::unordered_set<int>        &blockedTris,
                     const SmoothGroups                   &smoothGroups,
                     const int                             groupIDx,
                     std::vector<Eigen::Vector3d>         &targetNormals,
                     std::unordered_set<int>              *smoothedTris)
{
    const std::vector<Eigen::Vector3d> prevNormals = targetNormals;
    const std::vector<int> &group = smoothGroups.groups.at(groupIDx);

    // TODO: uncomment it
//#pragma omp parallel for
    for(int fid : group)
    {
        if(!isTriOnActiveSet.at(fid))
            continue;

        if(blockedTris.count(fid) > 0)
            continue;

        int numValidNeighbors = 0;
        Eigen::Vector3d smoothN = prevNormals.at(fid);
        for(int f = 0; f < 3; ++f)
        {
            const int adjFID = adjF2F(fid, f);
            if(isTriFixed.at(adjFID))
                continue;

            smoothN += prevNormals.at(adjFID);
            numValidNeighbors++;

        }

        smoothN /= numValidNeighbors + 1;
        smoothN.normalize(); // TODO: only normalize it
        targetNormals.at(fid) = (1.0 - smoothFactor) * prevNormals.at(fid) +
                                       smoothFactor  * smoothN;

        if(smoothedTris)
            smoothedTris->insert(fid);
    }
}

void buildSmoothGroups(const int numRings,
                       const Eigen::MatrixXd &V,
                       const Eigen::MatrixXi &F,
                       const std::vector<std::vector<int>>  &adjV2F,
                       const Eigen::MatrixXi                &adjF2F,
                       const std::vector<bool>              &isTriOnActiveSet,
                       const std::vector<bool>              &isTriOnExtendedActiveSet,
                       const std::vector<bool>              &isTriFixed,
                       const std::vector<AccessibilityType> &accessibility,
                       const char                           *baseFN,
                       SmoothGroups                         &activeSetSmothGroups,
                       SmoothGroups                         &extendedSetSmothGroups)
{
    buildActiveSetSmoothGroup(numRings, F,
                              adjV2F, adjF2F,
                              isTriOnActiveSet, isTriOnExtendedActiveSet,
                              isTriFixed, activeSetSmothGroups);

    initExtendedSetSmoothGroup(numRings, F,
                               adjV2F  , adjF2F,
                               isTriOnActiveSet, isTriOnExtendedActiveSet,
                               isTriFixed, extendedSetSmothGroups);

    for(int i = 0; i < numRings; ++i)
        addRingToExtendedSmoothGroup(F, adjV2F, adjF2F,
                                     isTriOnActiveSet, isTriOnExtendedActiveSet,
                                     isTriFixed, extendedSetSmothGroups);

    addIslandsToExtendedSmoothGroup(F, adjV2F, adjF2F,
                                    isTriOnActiveSet, isTriOnExtendedActiveSet,
                                    isTriFixed, extendedSetSmothGroups);

    /*if(baseFN)
        exportDebugFiles(V, F,
                         activeSetSmothGroups,
                         extendedSetSmothGroups,
                         baseFN);*/
}

void smoothTargetNormals(const int    numIters,
                         const int    numRings,
                         const double smoothFactor,
                         const Eigen::MatrixXd &V,
                         const Eigen::MatrixXi &F,
                         const std::vector<std::vector<int>>  &adjV2F,
                         const Eigen::MatrixXi                &adjF2F,
                         const std::vector<bool>              &isTriOnActiveSet,
                         const std::vector<bool>              &isTriOnExtendedActiveSet,
                         const std::vector<bool>              &isTriFixed,
                         const std::vector<AccessibilityType> &accessibility,
                         const std::unordered_set<int>        &blockedTris,
                         std::vector<Eigen::Vector3d>         &targetNormals,
                         const char                           *baseFN,
                         std::unordered_set<int>              *smoothedTris)
{
    const int numFaces = F.rows();

    SmoothGroups activeSetSmothGroups;
    SmoothGroups extendedSetSmothGroups;
    buildSmoothGroups(numRings, V, F,
                      adjV2F, adjF2F, isTriOnActiveSet,
                      isTriOnExtendedActiveSet, isTriFixed,
                      accessibility, baseFN,
                      activeSetSmothGroups, extendedSetSmothGroups);

   /* {
        for(int g = 0; g < extendedSetSmothGroups.groups.size(); ++g)
        {
            const auto &group = extendedSetSmothGroups.groups.at(g);

            std::string fn = std::string(baseFN) + "_extended_smooth_group_" + std::to_string(g) + ".obj";
            saveOBJ(fn.c_str(), V, F, group);
        }
    }*/

    for(int i = 0; i < numIters; ++i)
    {
        for(int groupIdx = 0; groupIdx < extendedSetSmothGroups.groups.size(); ++groupIdx)
            smoothExtendedSet(smoothFactor, V, F,
                              adjV2F, adjF2F,
                              isTriOnActiveSet, isTriOnExtendedActiveSet,
                              isTriFixed, accessibility, extendedSetSmothGroups, groupIdx,
                              targetNormals, smoothedTris);

        for(int groupIdx = 0; groupIdx < activeSetSmothGroups.groups.size(); ++groupIdx)
            smoothActiveSet(smoothFactor, V, F,
                            adjV2F, adjF2F,
                            isTriOnActiveSet, isTriOnExtendedActiveSet,
                            isTriFixed, accessibility, 
                            blockedTris,
                            activeSetSmothGroups, groupIdx,
                            targetNormals, smoothedTris);
    }
}
