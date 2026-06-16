#include "tet_face_vids.h"

const int TET_FACES_TEMPLATE[4][3] = 
{
    {0, 1, 2},
    {0, 1, 3},
    {1, 2, 3},
    {2, 0, 3},
};

void tetFaceVIDs(const Eigen::MatrixXi &T,
                 const int tid,
                 const int f,
                 std::array<int, 3> &faceVIDs)
{
    for(int i = 0; i < 3; ++i)
        faceVIDs[i] = T(tid, TET_FACES_TEMPLATE[f][i]);
}

void tetFaceVIDs(const Eigen::MatrixXi &T,
                 const TetFace         &tetFace,
                 std::array<int, 3>    &faceVIDs)
{
    tetFaceVIDs(T, tetFace.tetID, tetFace.faceID, faceVIDs);
}