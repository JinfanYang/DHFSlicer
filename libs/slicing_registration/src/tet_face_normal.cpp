#include "tet_face_normal.h"
#include "tet_face_vids.h"

Eigen::Vector3d tetFaceNormal(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const int tid,
                              const int fid)
{
    std::array<int, 3> faceVIDs;
    tetFaceVIDs(T, tid, fid, faceVIDs);

    const Eigen::Vector3d &v0 = V.row(faceVIDs[0]);
    const Eigen::Vector3d &v1 = V.row(faceVIDs[1]);
    const Eigen::Vector3d &v2 = V.row(faceVIDs[2]);

    return (v1 - v0).cross(v2 - v0).normalized();
}

Eigen::Vector3d tetFaceNormal(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const TetFace         &tetFace)
{
    return tetFaceNormal(V, T, tetFace.tetID, tetFace.faceID);
}
