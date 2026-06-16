#pragma once

#include "common_types.h"
#include <vector>

struct ComponentsInfo;

struct PatchInfo
{
    int compID;
    int patchID;
    int compIter;
    std::vector<int> adjComps;

    bool operator<(const PatchInfo &o) const;
};

std::vector<PatchInfo> extractAllPatchesInfo(const std::vector<int> &slicesIterID,
                                             const ComponentsInfo  &compInfo,
                                             const std::vector<std::vector<std::vector<TetFace>>> &compPatches,
                                             const std::vector<std::vector<std::vector<int>>>     &compPatchesAdjComp);
