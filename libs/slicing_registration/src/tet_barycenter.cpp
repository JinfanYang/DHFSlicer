#include "tet_barycenter.h"

Eigen::Vector3d tetBarycenter(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &T,
                              const int tetID)
{
    Eigen::Vector3d bc(0.0, 0.0, 0.0);
    for (int j = 0; j < T.cols(); j++)
        bc += V.row(T(tetID, j));

    bc /= double(T.cols());
    return bc;
}
