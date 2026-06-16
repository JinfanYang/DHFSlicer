#include "tet_face_area.h"
#include "tet_face_vids.h"

double tetFaceArea(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &T,
                   const TetFace         &tetFace)
{
    std::array<int, 3> faceVIDs;
    tetFaceVIDs(T, tetFace, faceVIDs);

    const Eigen::Vector3d &v0 = V.row(faceVIDs[0]);
    const Eigen::Vector3d &v1 = V.row(faceVIDs[1]);
    const Eigen::Vector3d &v2 = V.row(faceVIDs[2]);

    double area = 0.5 * (v1 - v0).cross(v2 - v0).normalized().norm();
    return area;
}
