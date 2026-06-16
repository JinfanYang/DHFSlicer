#include "tet_face_centroid.h"
#include "common_types.h"
#include "tet_face_vids.h"

Eigen::Vector3d tetFaceCentroid(const Eigen::MatrixXd &V,
                                const Eigen::MatrixXi &T,
                                const TetFace &face)
{
    std::array<int, 3> faceVIDs;
    tetFaceVIDs(T, face, faceVIDs);

    Eigen::Vector3d c(0.0, 0.0, 0.0);
    for(int vid : faceVIDs)
        c += V.row(vid);

    c /= 3;
    return c;
}
