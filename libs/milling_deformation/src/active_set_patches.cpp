#include "active_set_patches.h"
#include <queue>
#include <unordered_set>
#include <unordered_map>

// TODO
#include "debug_utils\saveOBJ.h"

void BFS(const int               fid,
         const Eigen::MatrixXi   &F,
         const Eigen::MatrixXi   &adjF2F,
         const std::vector<bool> &isOnActiveSet,
         const std::vector<AccessibilityType> *isAccessible, // if null, this info is ignored
         ActiveSetPatch &patch)
{
    std::unordered_set<int> visited;

    std::queue<int> queue;
    queue.push(fid);
    visited.insert(fid);

    while(!queue.empty())
    {
        const int fid = queue.front();
        queue.pop();

        patch.push_back(fid);

        for(int i = 0; i < 3; ++i)
        {
            const int adjFID = adjF2F(fid, i);
            if(isOnActiveSet.at(adjFID) &&
               (!isAccessible || isAccessible->at(adjFID) == AccessibilityType::NEITHER) &&
               visited.count(adjFID)   == 0)
            {
                queue.push(adjFID);
                visited.insert(adjFID);
            }
        }
    }
}

std::vector<ActiveSetPatch> getActiveSetPatches(const Eigen::MatrixXi   &F,
                                                const Eigen::MatrixXi   &adjF2F,
                                                const std::vector<bool> &isTriOnActiveSet,
                                                const std::vector<AccessibilityType> *isTriAccessible)
{
    std::vector<ActiveSetPatch> patches;

    const int numFaces = F.rows();

    std::unordered_set<int> toProcess;
    for(int i = 0; i < numFaces; ++i)
        if(isTriOnActiveSet.at(i) &&
          (!isTriAccessible || isTriAccessible->at(i) == AccessibilityType::NEITHER))
            toProcess.insert(i);

    while(!toProcess.empty())
    {
        const int sourceFID = *toProcess.begin();
        toProcess.erase(toProcess.begin());

        patches.emplace_back();
        BFS(sourceFID, F, adjF2F, isTriOnActiveSet, isTriAccessible, patches.back());

        for(int fid : patches.back())
            toProcess.erase(fid);
    }

    return patches;
}

std::vector<int> advanceFront(const Eigen::MatrixXi   &F,
                              const Eigen::MatrixXi   &adjF2F,
                              const std::vector<bool> &isTriOnActiveSet,
                              const std::vector<AccessibilityType> *isTriAccessible, // if null, this info is ignored
                              const ActiveSetPatch    &patch,
                              const int               &currFrontID,
                              std::unordered_map<int, int> &triFrontID)
{
    std::vector<int> frontTris;

    std::vector<std::pair<int, int>> lastFrontIds;
    for(auto pair : triFrontID)
    {
        const int fid     = pair.first;
        const int frontID = pair.second;

        if(frontID == currFrontID - 1)
            lastFrontIds.push_back(pair);
    }

    for(auto pair : lastFrontIds)
    {
        const int fid     = pair.first;
        const int frontID = pair.second;

        for(int i = 0; i < 3; ++i)
        {
            const int adjFID = adjF2F(fid, i);
            if(isTriAccessible)
            {
                if(isTriAccessible->at(adjFID) == AccessibilityType::NEITHER &&
                   triFrontID.count(adjFID) == 0)
                {
                    triFrontID[adjFID] = currFrontID;
                    frontTris.push_back(adjFID);
                }
            }
            else if(isTriOnActiveSet.at(adjFID) && triFrontID.count(adjFID) == 0)
            {
                    triFrontID[adjFID] = currFrontID;
                    frontTris.push_back(adjFID);
            }
        }
    }

     return frontTris;
}

int computeActiveSetPatchSize(const Eigen::MatrixXi   &F,
                              const Eigen::MatrixXi   &adjF2F,
                              const std::vector<bool> &isTriOnActiveSet,
                              const std::vector<AccessibilityType> *isTriAccessible,
                              const ActiveSetPatch    &patch)
{
    std::unordered_map<int, int> triFrontID;  

    // Initialize the set with triangles that lie on the active set border
    for(int fid : patch)
    {
        bool onBorder = false;
        for(int i = 0; i < 3; ++i)
        {
            const int adjFID = adjF2F(fid, i);
            if(isTriAccessible)
            {
                if(isTriAccessible->at(adjFID) != AccessibilityType::NEITHER)
                {
                    onBorder = true; 
                    break;
                }
            }
            else if(!isTriOnActiveSet.at(adjFID))
            {
                onBorder = true; 
                break;
            }
        }

        if(onBorder)
            triFrontID[fid] = 0;
    }
     
    int frontID = 1;
    while(triFrontID.size() < patch.size())
    {
        std::vector<int> lastFrontFids = advanceFront(F,
                                                      adjF2F,
                                                      isTriOnActiveSet,
                                                      isTriAccessible,
                                                      patch,
                                                      frontID,
                                                      triFrontID);
        frontID++;
    }

    return frontID;
}

std::vector<int> computeActiveSetPatchesSize(const Eigen::MatrixXi   &F,
                                             const Eigen::MatrixXi   &adjF2F,
                                             const std::vector<bool> &isTriOnActiveSet,
                                             const std::vector<AccessibilityType> *isTriAccessible,
                                             const std::vector<ActiveSetPatch> &patches)
{
    std::vector<int> patchesSize(patches.size(), 0);

#pragma omp parallel for
    for(int i = 0; i < patches.size(); ++i)
        patchesSize.at(i) = computeActiveSetPatchSize(F,
                                                      adjF2F,
                                                      isTriOnActiveSet,
                                                      isTriAccessible,
                                                      patches.at(i));

    return patchesSize;
}
