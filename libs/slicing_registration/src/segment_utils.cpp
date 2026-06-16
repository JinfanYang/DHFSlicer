#include "segment_utils.h"

double distPointToSegment(const Eigen::Vector3d &p,
                          const Eigen::Vector3d segV0,
                          const Eigen::Vector3d segV1,
                          Eigen::Vector3d *projP)
{
    Eigen::Vector3d pPrime = projectPointOntoSegment(p, segV0, segV1);

    if(projP)
        *projP = pPrime;

    return (pPrime - p).norm();
}

Eigen::Vector3d projectPointOntoSegment(const Eigen::Vector3d &p,
                                        const Eigen::Vector3d segV0,
                                        const Eigen::Vector3d segV1)
{
    Eigen::Vector3d v = segV1 - segV0;
    Eigen::Vector3d w = p - segV0;
  
    const float cosWV = w.dot(v);
    const float cosVV = v.dot(v);
  
    if (cosWV <= 0.0)   return segV0;
    if (cosVV <= cosWV) return segV1;
  
    float b = cosWV / cosVV;
    Eigen::Vector3d pb = segV0 + v * b;
  
    return pb;
}
