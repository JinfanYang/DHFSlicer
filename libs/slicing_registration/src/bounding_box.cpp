#include "bounding_box.h"

Eigen::AlignedBox3d boundingBox(const Eigen::MatrixXd &V)
{
    Eigen::AlignedBox3d bbox;
    for(int i = 0; i < V.rows(); ++i)
    {
        const Eigen::Vector3d &vert = V.row(i);
        bbox.extend(vert);
    }

    return bbox;
}
