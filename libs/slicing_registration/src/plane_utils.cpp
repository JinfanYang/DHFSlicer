#include "plane_utils.h"

//http://mathworld.wolfram.com/Point-PlaneDistance.html
double pointPlaneDist(const Eigen::Vector3d &p,
                      const Eigen::Vector3d &n,
                      const Eigen::Vector3d &o)
{
    Eigen::Vector3d u = p - o;
    if(u.norm() < 1e-8)
        return 0.0;

    double dist = fabs(u.dot(n));
    return dist;
}

Eigen::Vector3d  projectPointOntoPlane(const Eigen::Vector3d &p,
                                       const Eigen::Vector3d &n,
                                       const Eigen::Vector3d &o)
{
    double d = n.dot(o);
    if ((n.dot(p) - d) > 0.0)
        return p - n * pointPlaneDist(p, n, o);
    else
        return p + n * pointPlaneDist(p, n, o);
}
