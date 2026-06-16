#pragma once

struct TetFace
{
    TetFace(int tid, int fid);

    int tetID;  // [0 - #Tets]
    int faceID; // [0 - 3]

    bool operator==(const TetFace &o) const;
    bool operator<(const TetFace &o) const;
};
