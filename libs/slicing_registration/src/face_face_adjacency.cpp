#include "face_face_adjacency.h"
//#include "tet_face_vids.h"
//
//#define SORTED_PAIR(i, j) {std::min(i, j), std::max(i, j)}
//
//static bool isAdjacent(const std::array<int, 3> &vertsF0,
//                       const std::array<int, 3> &vertsF1)
//{
//    for(int i = 0; i < 3; ++i)
//    {
//        const int edgeF0[2] = SORTED_PAIR(vertsF0[i], vertsF0[(i + 1) % 3]);
//
//        for(int j = 0; j < 3; ++j)
//        {
//            const int edgeF1[2] = SORTED_PAIR(vertsF1[j], vertsF1[(j + 1) % 3]);
//            if(edgeF0[0] == edgeF1[0] && edgeF1[0] == edgeF1[0])
//                return true;
//        }
//    }
//
//    return false;
//}
//
//void faceToFaceAdjacency(const Eigen::MatrixXi &T,
//                         const std::vector<std::vector<int>> &adjV2T,
//                         const TetFace &face,
//                         std::vector<TetFace> &adjFaces)
//{
//    std::array<int, 3> faceVIDs;
//    tetFaceVIDs(T, face, faceVIDs);
//
//    for(int vid : faceVIDs)
//    {
//        const auto &adjTets = adjV2T.at(vid);
//        for(int tet : adjTets)
//        {
//            for(int f = 0 ; f < 4; ++f)
//            {
//                const TetFace adjFace(tet, f);
//
//                std::array<int, 3> adjFaceVIDs;
//                tetFaceVIDs(T, adjFace, adjFaceVIDs);
//
//                if(isAdjacent(faceVIDs, adjFaceVIDs))
//                    adjFaces.push_back(adjFace);
//            }
//        }
//    }
//}
