#include "triangle_vertices_to_local_frame.h"

Eigen::Vector3d computeLocalFrameExtraVertex(const Eigen::Vector3d &v0,
                                             const Eigen::Vector3d &v1,
                                             const Eigen::Vector3d &v2)
{
    Eigen::Vector3d orthoVec = (v1 - v0).cross(v2 - v0);

    return v0 + orthoVec / sqrt(orthoVec.norm());
}

void triangleVerticesToLocalFrame(const Eigen::Vector3d &v0,
                                  const Eigen::Vector3d &v1,
                                  const Eigen::Vector3d &v2,
                                  Eigen::Vector3d &v3,
                                  Eigen::Matrix3d &frame)
{
    v3 = computeLocalFrameExtraVertex(v0, v1, v2);

    frame << v1[0] - v0[0], v2[0] - v0[0], v3[0] - v0[0],
             v1[1] - v0[1], v2[1] - v0[1], v3[1] - v0[1],
             v1[2] - v0[2], v2[2] - v0[2], v3[2] - v0[2];
}
