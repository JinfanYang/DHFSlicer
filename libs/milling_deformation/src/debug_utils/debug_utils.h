#pragma once

#include "../common_types.h"

#include <Eigen/Geometry>
#include <vector>
#include <unordered_set>
#include <string>

void logGurobiFailure(const char            *gurobiFailureFN,
                      const char            *errorDesc,
                      const Eigen::Vector3d &currNormal,
                      const Eigen::Vector3d &newNormal,
                      const Eigen::Vector3d &millingDir,
                      const Eigen::Vector3d *fixedEdgeVec=nullptr);

void logTargetTransformation(const char  *targetRotationsLogFN,
                             const int    currIteration,
                             const int    fid,
                             const bool   gurobiFailed,
                             const bool   isAccessible,
                             const bool   isOnActiveSet,
                             const double rotAngle,
                             const Eigen::Vector3d &millingDir,
                             const Eigen::Vector3d &currNormal,
                             const Eigen::Vector3d &targetNormal,
                             const Eigen::Matrix3d &rotMatrix,
                             const Eigen::Vector3d &v0 ,  const Eigen::Vector3d &v1 ,  const Eigen::Vector3d &v2,
                             const Eigen::Vector3d &e10,  const Eigen::Vector3d &e20,  const Eigen::Vector3d &e30,
                             const Eigen::Vector3d &e10T, const Eigen::Vector3d &e20T, const Eigen::Vector3d &e30T);

void logTargetTransformation(const char  *targetRotationsLogFN,
                             const int    currIteration,
                             const int    fid,
                             const bool   gurobiFailed,
                             const bool   isAccessible,
                             const bool   isOnActiveSet,
                             const double rotAngle,
                             const Eigen::Vector3d &millingDir,
                             const Eigen::Vector3d &currNormal,
                             const Eigen::Vector3d &targetNormal,
                             const Eigen::Matrix3d &currFrame,
                             const Eigen::Matrix3d &targetFrame,
                             const Eigen::Vector3d &crossN_E,
                             const Eigen::Vector3d &crossTN_E,
                             const Eigen::Vector3d &fixedEdgeVec);

void logIterationConvergence(const char  *iterationLogFN,
                             const int    iteration,
                             const int    numNonAccessibleTrisHP,
                             const double nonAccessibleAreaHP,
                             const int    numNonAccessibleTrisLP,
                             const double nonAccessibleAreaLP,
                             const double nonFixedArea,
                             const double avgChange,
                             const double minChangeTol,
                             const bool   consoleEnabled);

void logFirstEnergyTermWeights(const char   *fn,
                               const int    fid,
                               const int    iteration,
                               const bool   isOnActiveSet,
                               const bool   isAccessible,
                               const double offendingWeight,
                               const double constrainedWeight,
                               const double confidenceWeight,
                               const double finalWeight);

void logSecondEnergyTermWeights(const char   *fn,
                                const int    fid,
                                const int    iteration,
                                const bool   isOnActiveSet,
                                const bool   isAccessible,
                                const double finalWeight);

void resetLogFiles(const std::vector<std::string> &filenames);

void exportOptimizationDataToVTK(const char *fn,
                                 const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &F,
                                 const std::vector<bool> &isFixedTri,
                                 const std::vector<bool> &isFixedVert,
                                 const std::vector<bool> &isOnActiveSet,
                                 const std::vector<bool> &isExtendedOnActiveSet,
                                 const std::vector<AccessibilityType> &isAccessible,
                                 const std::vector<bool> &hasFixedEdge,
                                 const std::vector<double> &offendingError,
                                 const std::vector<double> &confidence,
                                 const std::vector<double> &offendingWeight,
                                 const std::vector<Eigen::Vector3d> &currNormal,
                                 const std::vector<Eigen::Vector3d> &nonSmoothTargetNormal,
                                 const std::vector<Eigen::Vector3d> &targetNormal,
                                 const std::vector<Eigen::Vector3d> &currFrameVec0,
                                 const std::vector<Eigen::Vector3d> &currFrameVec1,
                                 const std::vector<Eigen::Vector3d> &currFrameVec2,
                                 const std::vector<Eigen::Vector3d> &targetFrameVec0,
                                 const std::vector<Eigen::Vector3d> &targetFrameVec1,
                                 const std::vector<Eigen::Vector3d> &targetFrameVec2,
                                 const Eigen::Vector3d &millingDir);

void exportModelBasicInfoToVTK(const char *fn,
                               const Eigen::MatrixXd &V,
                               const Eigen::MatrixXi &F,
                               const std::vector<bool> &isFixedVert,
                               const std::vector<bool> &hasFixedEdge,
                               const std::vector<bool> &isFixedTri);

void exportOptimizationDataToOBJ(const char  *folder,
                                 const double currIteration,
                                 const Eigen::MatrixXd &V,
                                 const Eigen::MatrixXi &F,
                                 const std::vector<bool> &isOnActiveSet,
                                 const std::vector<bool> &isExtendedOnActiveSet,
                                 const std::vector<AccessibilityType> &isAccessible,
                                 const std::vector<AccessibilityType> &isAccessibleLowAccuracy,
                                 const std::vector<bool> &isFixed,
                                 const std::vector<bool> &isBoosted,
                                 const std::vector<double> &confidence,
                                 const std::vector<Eigen::Vector3d> &currNormal,
                                 const std::vector<Eigen::Vector3d> &beforeSmoothTargetNormal,
                                 const std::vector<Eigen::Vector3d> &targetNormal,
                                 const Eigen::Vector3d &millingDir);

bool exportSmoothedTriangles(const char *fn,
                             const Eigen::MatrixXd &V,
                             const Eigen::MatrixXi &F,
                             const std::unordered_set<int> &smoothedTris);

bool exportAccessibilityOBJ(const char *fn,
                            const Eigen::MatrixXd &V,
                            const Eigen::MatrixXi &F,
                            const std::vector<bool> &isFixed,
                            const std::vector<AccessibilityType> &isAccessible);
