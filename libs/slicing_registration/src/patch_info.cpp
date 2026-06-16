#include "patch_info.h"
#include "components_info.h"
#include <unordered_set>

bool PatchInfo::operator<(const PatchInfo &o) const
{
    if(compIter < o.compIter)
        return true;
    else if(compIter == o.compIter && adjComps.size() > o.adjComps.size())
        return true;
    else
        return false;
}

std::vector<PatchInfo> extractAllPatchesInfo(const std::vector<int> &slicesIterID,
                                             const ComponentsInfo  &compInfo,
                                             const std::vector<std::vector<std::vector<TetFace>>> &compPatches,
                                             const std::vector<std::vector<std::vector<int>>>     &compPatchesAdjComp)
{
    std::vector<PatchInfo> patchesInfo;

    const int numComps = compInfo.numComponents;
    for(int c = 0; c < numComps; ++c)
    {
        const int iterID = slicesIterID.at(c);
        const int numPatches = (int) compPatches.at(c).size();

        for(int p = 0; p < numPatches; ++p)
        {
            const auto &patch = compPatches.at(c).at(p);
            std::unordered_set<int> adjComps(compPatchesAdjComp.at(c).at(p).begin(),
                                             compPatchesAdjComp.at(c).at(p).end());

            PatchInfo info;
            info.compID   = c;
            info.patchID  = p;
            info.compIter = iterID;
            info.adjComps.insert(info.adjComps.begin(), adjComps.begin(), adjComps.end());

            patchesInfo.push_back(info);
        }
    }

    return patchesInfo;
}
