#include "tet_face.h"

TetFace::TetFace(int tid, int fid)
: tetID(tid)
, faceID(fid)
{

};

bool TetFace::operator==(const TetFace &o) const
{
    return this->tetID == o.tetID && this->faceID == o.faceID;
}

bool TetFace::operator<(const TetFace &o) const
{
    if(this->tetID < o.tetID)
        return true;
    else if(this->tetID == o.tetID && this->faceID < o.faceID)
        return true;
    else
        return false;
}
