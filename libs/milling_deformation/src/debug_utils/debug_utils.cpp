#include "debug_utils.h"
#include "filesystem_utils.h"
#include "saveOBJ.h"
#include "saveVTK.h"

#include <fstream>
#include <iomanip>
#include <unordered_map>
#include <sstream>
#include <iostream>

struct OBJProperty
{
    std::vector<OBJMaterial> materials;
    std::vector<int> faceToMaterialID;
};

std::vector<double> flatten(const std::vector<Eigen::Vector3d> &vec)
{
    std::vector<double> flattened(vec.size() * 3);
#pragma omp parallel for
    for(int i = 0; i < vec.size(); ++i)
    {
        flattened.at(i * 3 + 0) = vec.at(i).x();
        flattened.at(i * 3 + 1) = vec.at(i).y();
        flattened.at(i * 3 + 2) = vec.at(i).z();
    }

    return flattened;
}

void logGurobiFailure(const char            *gurobiFailureFN,
                      const char            *errorDesc,
                      const Eigen::Vector3d &currNormal,
                      const Eigen::Vector3d &newNormal,
                      const Eigen::Vector3d &millingDir,
                      const Eigen::Vector3d *fixedEdgeVec)
{
    std::ofstream logFile(gurobiFailureFN, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + gurobiFailureFN);

    logFile << "COMPUTING_TARGET_NORMAL: " << errorDesc << std::endl;
    logFile << std::setprecision(10) << std::fixed;
    logFile << "    currNormal: (" << currNormal.x() << ", " << currNormal.y() << ", " << currNormal.z() << ")" << std::endl;
    logFile << "    millingDir: (" << millingDir.x() << ", " << millingDir.y() << ", " << millingDir.z() << ")" << std::endl;

    if(fixedEdgeVec)
        logFile << "    fixedEdgeV: (" << fixedEdgeVec->x() << ", " << fixedEdgeVec->y() << ", " << fixedEdgeVec->z() << ")" << std::endl;

    logFile << "    newNormal : (" << newNormal.x() << ", " << newNormal.y() << ", " << newNormal.z() << ")" << std::endl;
    logFile << "   |newNormal|: " << newNormal.norm() << std::endl << std::endl;
} 

void logTargetTransformation(const char   *targetRotationsLogFN,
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
                             const Eigen::Vector3d &e10T, const Eigen::Vector3d &e20T, const Eigen::Vector3d &e30T)
{
    std::ofstream logFile(targetRotationsLogFN, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + targetRotationsLogFN);

    logFile << std::setprecision(10) << std::fixed;
    logFile << "NonFixedEdge Face " << fid << " (Iteration " + std::to_string(currIteration) + ")" << std::endl;
    logFile << "    Valid Normal (!Gurobi Failed): " << gurobiFailed << std::endl;

    logFile << "    IsAccessible: "  << isAccessible << std::endl;
    logFile << "    ActiveSet   : "  << isOnActiveSet << std::endl;
    logFile << "    TargetNormal: (" << targetNormal.x() << ", " << targetNormal.y() << ", " << targetNormal.z() << ")" << std::endl;
    logFile << "    MillingDir  : (" << millingDir.x()   << ", " << millingDir.y()   << ", " << millingDir.z()   << ")" << std::endl;
    logFile << "    N_DOT_MD    : "  << targetNormal.dot(millingDir) << std::endl;

    logFile << "    v0: (" << v0.x() << ", " << v0.y() << ", " << v0.z() << ")" << std::endl;
    logFile << "    v1: (" << v1.x() << ", " << v1.y() << ", " << v1.z() << ")" << std::endl;
    logFile << "    v2: (" << v2.x() << ", " << v2.y() << ", " << v2.z() << ")" << std::endl << std::endl;

    logFile << "    RotAngle: "  << rotAngle << std::endl;
    logFile << "    Edge  10: (" << e10.x()  << ", " << e10.y()  << ", " << e10.z()  << ")" << std::endl;
    logFile << "    Edge  20: (" << e20.x()  << ", " << e20.y()  << ", " << e20.z()  << ")" << std::endl;
    logFile << "    Edge  30: (" << e30.x()  << ", " << e30.y()  << ", " << e30.z()  << ")" << std::endl;
    logFile << "    EdgeT 10: (" << e10T.x() << ", " << e10T.y() << ", " << e10T.z() << ")" << std::endl;
    logFile << "    EdgeT 20: (" << e20T.x() << ", " << e20T.y() << ", " << e20T.z() << ")" << std::endl;
    logFile << "    EdgeT 30: (" << e30T.x() << ", " << e30T.y() << ", " << e30T.z() << ")" << std::endl;

    logFile << "    N       : (" << currNormal.x()   << ", " << currNormal.y()   << ", " << currNormal.z()   << ")" << std::endl;
    logFile << "    TN      : (" << targetNormal.x() << ", " << targetNormal.y() << ", " << targetNormal.z() << ")" << std::endl;

    Eigen::IOFormat CleanFmt(10, 0, ", ", "\n", "[", "]");
    logFile << "........ T" << "\n" << rotMatrix.format(CleanFmt) << std::endl;

    logFile << "........ T Edge 1-0       : (" << e10T.x() << ", " << e10T.y() << ", " << e10T.z() << ")" << std::endl;
    logFile << "........ T Edge 2-0       : (" << e20T.x() << ", " << e20T.y() << ", " << e20T.z() << ")" << std::endl;
    logFile << "........ T Edge 3-0       : (" << e30T.x() << ", " << e30T.y() << ", " << e30T.z() << ")" << std::endl << std::endl << std::endl;
}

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
                             const Eigen::Vector3d &fixedEdgeVec)
{
    std::ofstream logFile(targetRotationsLogFN, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + targetRotationsLogFN);

    logFile << std::setprecision(10) << std::fixed;
    logFile << std::endl;
    logFile << "FixedEdge Face " << fid << " (Iteration " + std::to_string(currIteration) + ")" << std::endl;

    logFile << "    Valid Normal (!Gurobi Failed): " << gurobiFailed << std::endl;
    logFile << "    IsAccessible: " << isAccessible  << std::endl;
    logFile << "    ActiveSet   : " << isOnActiveSet << std::endl;
    logFile << "    TargetNormal: (" << targetNormal.x() << ", " << targetNormal.y() << ", " << targetNormal.z() << ")" << std::endl;
    logFile << "    MillingDir  : (" << millingDir.x()   << ", " << millingDir.y()   << ", " << millingDir.z()   << ")" << std::endl;

    logFile << "    N_DOT_MD    : " << targetNormal.dot(millingDir) << std::endl;

    logFile << "    Edge Vec       : (" << fixedEdgeVec.x() << ", " << fixedEdgeVec.y() << ", " << fixedEdgeVec.z() << ")" << std::endl;
    logFile << "    N              : (" << currNormal.x()   << ", " << currNormal.y()   << ", " << currNormal.z()   << ")" << std::endl;
    logFile << "    TN             : (" << targetNormal.x() << ", " << targetNormal.y() << ", " << targetNormal.z() << ")" << std::endl;
    logFile << "    cross(n , edge): (" << crossN_E.x()     << ", " << crossN_E.y()     << ", " << crossN_E.z()     << ")" << std::endl;
    logFile << "    cross(tn, edge): (" << crossTN_E.x()    << ", " << crossTN_E.y()    << ", " << crossTN_E.z()    << ")" << std::endl;

    Eigen::Matrix3d rotMatrix = targetFrame * currFrame.transpose();

    Eigen::IOFormat CleanFmt(10, 0, ", ", "\n", "[", "]");
    logFile << "    Mo"      << "\n" << currFrame.format(CleanFmt)   << std::endl;
    logFile << "    Mt"      << "\n" << targetFrame.format(CleanFmt) << std::endl;
    logFile << "    Mt Mo^T" << "\n" << rotMatrix.format(CleanFmt)   << std::endl;

    Eigen::Vector3d edgeVec_T  = rotMatrix * fixedEdgeVec;
    Eigen::Vector3d crossN_E_T = rotMatrix * crossN_E;
    Eigen::Vector3d N_T        = rotMatrix * currNormal;

    logFile << "    T EdgeVec          : (" << edgeVec_T.x()  << ", " << edgeVec_T.y()  << ", " << edgeVec_T.z()  << ")" << std::endl;
    logFile << "    T Cross(N, EdgeVec): (" << crossN_E_T.x() << ", " << crossN_E_T.y() << ", " << crossN_E_T.z() << ")" << std::endl;
    logFile << "    T N                : (" << N_T.x()        << ", " << N_T.y()        << ", " << N_T.z()        << ")" << std::endl << std::endl;
}

void logIterationConvergence(const char  *iterationLogFN,
                             const int    iteration,
                             const int    numNonAccessibleTrisHP,
                             const double nonAccessibleAreaHP,
                             const int    numNonAccessibleTrisLP,
                             const double nonAccessibleAreaLP,
                             const double nonFixedArea,
                             const double avgChange,
                             const double minChangeTol,
                             const bool   consoleEnabled)
{
    /*std::ofstream logFile(iterationLogFN, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + iterationLogFN);*/

    std::stringstream ss;
    ss << std::setprecision(8) << std::fixed <<
       "    Iteration: "              << iteration              <<
       "    nonAccessibleAreaHP: "    << nonAccessibleAreaHP    <<
       " (" << nonAccessibleAreaHP / nonFixedArea << "%)"       << 
       "    numNonAccessibleTrisHP: " << numNonAccessibleTrisHP <<
       "    nonAccessibleAreaLP: "    << nonAccessibleAreaLP    <<
       " (" << nonAccessibleAreaLP / nonFixedArea << "%)"       << 
       "    numNonAccessibleTrisLP: " << numNonAccessibleTrisLP <<
       "    avgChange: "              << avgChange              << std::endl;

    /*logFile << ss.str();*/
    if(consoleEnabled)
        std::cout << ss.str();
}

void logFirstEnergyTermWeights(const char   *fn,
                               const int    fid,
                               const int    iteration,
                               const bool   isOnActiveSet,
                               const bool   isAccessible,
                               const double offendingWeight,
                               const double constrainedWeight,
                               const double confidenceWeight,
                               const double finalWeight)
{
    std::ofstream logFile(fn, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + fn);

    logFile << "Iteration: " << iteration << "    Triangle: " << fid << std::endl;
    logFile << "    IsOnActiveSet: " << isOnActiveSet << std::endl;
    logFile << "    isAccessible : " << isAccessible  << std::endl << std::endl;

    logFile << "    First Term \lambda * c_f * i_f * |\\tilde{V}V_{-1} - T_i|^2 " << std::endl;
    logFile << "        \lambda: " << constrainedWeight << std::endl;
    logFile << "        c_f    : " << confidenceWeight  << std::endl;
    logFile << "        i_f    : " << offendingWeight   << std::endl;
    logFile << "        final  : " << finalWeight       << std::endl;
}

void logSecondEnergyTermWeights(const char   *fn,
                                const int    fid,
                                const int    iteration,
                                const bool   isOnActiveSet,
                                const bool   isAccessible,
                                const double finalWeight)
{
    std::ofstream logFile(fn, std::ios_base::app);
    if(!logFile)
        throw std::runtime_error(std::string("Error while creating forced_milling log file: ") + fn);

    logFile << "Iteration: " << iteration << "    Triangle: " << fid << std::endl;
    logFile << "    IsOnActiveSet: " << isOnActiveSet << std::endl;
    logFile << "    isAccessible : " << isAccessible  << std::endl << std::endl;

    logFile << "    Second Term (1 - c_f) * |\\tilde{V}V_{-1} - I|^2 " << std::endl;
    logFile << "        (1 - c_f): " << finalWeight << std::endl << std::endl << std::endl;
}

void resetLogFiles(const std::vector<std::string> &filenames)
{
    for (const auto &fn : filenames)
        std::ofstream file(fn);
}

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
                                 const Eigen::Vector3d &millingDir)
{
    const int numFaces = (int) F.rows();

    std::vector<VTKProperty> props;

    std::vector<double> fixedTriangle(isFixedTri.begin(), isFixedTri.end());
    props.emplace_back("FixedTriangle", 1, fixedTriangle);

    std::vector<double> fixedVertex(isFixedVert.begin(), isFixedVert.end());
    props.emplace_back("FixedVertex", 1, fixedVertex, VTKProperty::POINT_TYPE);

    std::vector<double> onActiveSet(numFaces);
    for(int i = 0; i < numFaces; ++i)
        if(!isOnActiveSet.at(i) && !isExtendedOnActiveSet.at(i))
            onActiveSet.at(i) = 0;
        else if(isOnActiveSet.at(i))
            onActiveSet.at(i) = 1;
        else if(!isOnActiveSet.at(i) && isExtendedOnActiveSet.at(i))
            onActiveSet.at(i) = 2;

    props.emplace_back("OnActiveSet", 1, onActiveSet);

    std::vector<double> accessible(numFaces);
    for(int i = 0; i < numFaces; ++i)
    {
        if(isAccessible.at(i) == AccessibilityType::POSITIVE_DIR)
            accessible.at(i) = 0.0;
        else if(isAccessible.at(i) == AccessibilityType::NEGATIVE_DIR)
            accessible.at(i) = 1.0;
        else if(isAccessible.at(i) == AccessibilityType::BOTH_DIRS)
            accessible.at(i) = 2.0;
        else
            accessible.at(i) = 3.0;
    }
    props.emplace_back("IsAccessible", 1, accessible);

    std::vector<double> fixedEdge(hasFixedEdge.begin(), hasFixedEdge.end());
    props.emplace_back("FixedEdge", 1, fixedEdge);

    props.emplace_back("offendingError" , 1, offendingError);
    props.emplace_back("offendingWeight", 1, offendingWeight);
    props.emplace_back("Confidence"     , 1, confidence);

    std::vector<double> currN = flatten(currNormal);
    props.emplace_back("currNormals", 3, currN);

    std::vector<double> targetN = flatten(targetNormal);
    props.emplace_back("targetNormals", 3, targetN);

    std::vector<double> nonSmoothTargetN = flatten(nonSmoothTargetNormal);
    props.emplace_back("nonSmoothTargetNormals", 3, nonSmoothTargetN);

    std::vector<double> currFrame0 = flatten(currFrameVec0);
    std::vector<double> currFrame1 = flatten(currFrameVec1);
    std::vector<double> currFrame2 = flatten(currFrameVec2);
    props.emplace_back("currFrameVec0", 3, currFrame0);
    props.emplace_back("currFrameVec1", 3, currFrame1);
    props.emplace_back("currFrameVec2", 3, currFrame2);

    std::vector<double> targetFrame0 = flatten(targetFrameVec0);
    std::vector<double> targetFrame1 = flatten(targetFrameVec1);
    std::vector<double> targetFrame2 = flatten(targetFrameVec2);
    props.emplace_back("targetFrameVec0", 3, targetFrame0);
    props.emplace_back("targetFrameVec1", 3, targetFrame1);
    props.emplace_back("targetFrameVec2", 3, targetFrame2);

    std::vector<Eigen::Vector3d> millingDirs(numFaces, millingDir);
    std::vector<double> dirs = flatten(millingDirs);
    props.emplace_back("millingDirs", 3, dirs);

    std::vector<double> hasNanFrameVec(numFaces, 0.0);
    for(int i = 0; i < numFaces; ++i)
    {
        if(currFrameVec0.at(i).hasNaN()   || currFrameVec1.at(i).hasNaN()   || currFrameVec2.at(i).hasNaN() ||
           targetFrameVec0.at(i).hasNaN() || targetFrameVec0.at(i).hasNaN() || targetFrameVec2.at(i).hasNaN())
            hasNanFrameVec.at(i) = 1.0;
    }
    props.emplace_back("HasNanFrames", 1, hasNanFrameVec);

    saveVTK(fn, V, F, props);
}

void exportModelBasicInfoToVTK(const char *fn,
                               const Eigen::MatrixXd &V,
                               const Eigen::MatrixXi &F,
                               const std::vector<bool> &isFixedVert,
                               const std::vector<bool> &hasFixedEdge,
                               const std::vector<bool> &isFixedTri)
{
    std::vector<VTKProperty> props;

    std::vector<double> fixedTriangle(isFixedTri.begin(), isFixedTri.end());
    props.emplace_back("FixedTriangle", 1, fixedTriangle);

    std::vector<double> fixedVertex(isFixedVert.begin(), isFixedVert.end());
    props.emplace_back("FixedVertex", 1, fixedVertex, VTKProperty::POINT_TYPE);

    std::vector<double> fixedEdge(hasFixedEdge.begin(), hasFixedEdge.end());
    props.emplace_back("FixedEdge", 1, fixedEdge);

    saveVTK(fn, V, F, props);
}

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
                                 const Eigen::Vector3d &millingDir)
{
    const Eigen::Vector3d onActiveSetColor        (0.7, 0.3, 0.3);
    const Eigen::Vector3d onExtendedActiveSetColor(0.3, 0.7, 0.3);
    const Eigen::Vector3d inactiveColor           (0.7, 0.7, 0.7);

    const Eigen::Vector3d accColor_POSITIVE(0.3, 0.3, 0.7);
    const Eigen::Vector3d accColor_NEGATIVE(0.3, 0.7, 0.3);
    const Eigen::Vector3d accColor_NEITHER (0.7, 0.3, 0.3);
    const Eigen::Vector3d accColor_BOTH    (1.0, 1.0, 1.0);

    const std::unordered_map<AccessibilityType, int> accessibilityToMatID = {
        {AccessibilityType::POSITIVE_DIR, 0},
        {AccessibilityType::NEGATIVE_DIR, 1},
        {AccessibilityType::NEITHER     , 2},
        {AccessibilityType::BOTH_DIRS   , 3}
    };

    const int numVerts = V.rows();
    const int numFaces = F.rows();

    OBJProperty activeSetProp;
    activeSetProp.materials.emplace_back(inactiveColor);
    activeSetProp.materials.emplace_back(onActiveSetColor);
    activeSetProp.materials.emplace_back(onExtendedActiveSetColor);
    activeSetProp.faceToMaterialID.resize(numFaces);

    OBJProperty accessibleProp;
    accessibleProp.materials.emplace_back(accColor_POSITIVE);
    accessibleProp.materials.emplace_back(accColor_NEGATIVE);
    accessibleProp.materials.emplace_back(accColor_NEITHER);
    accessibleProp.materials.emplace_back(accColor_BOTH);
    accessibleProp.faceToMaterialID.resize(numFaces);

    OBJProperty accessiblePropLow;
    accessiblePropLow.materials.emplace_back(accColor_POSITIVE);
    accessiblePropLow.materials.emplace_back(accColor_NEGATIVE);
    accessiblePropLow.materials.emplace_back(accColor_NEITHER);
    accessiblePropLow.materials.emplace_back(accColor_BOTH);
    accessiblePropLow.faceToMaterialID.resize(numFaces);

    OBJProperty fixedProp;
    fixedProp.materials.emplace_back(inactiveColor);
    fixedProp.materials.emplace_back(onActiveSetColor);
    fixedProp.faceToMaterialID.resize(numFaces);

    OBJProperty boostProp;
    boostProp.materials.emplace_back(inactiveColor);
    boostProp.materials.emplace_back(onActiveSetColor);
    boostProp.faceToMaterialID.resize(numFaces);

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        int activeSetPropID      = 0;
        int accessiblePropID     = 0;
        int accessiblePropLowID  = 0;
        int fixedPropID          = 1;
        int boostedPropID        = 0;

        if(!isFixed.at(i))
        {
            if(!isOnActiveSet.at(i) && !isExtendedOnActiveSet.at(i))
                activeSetPropID = 0;
            else if(isOnActiveSet.at(i))
                activeSetPropID = 1;
            else if(!isOnActiveSet.at(i) && isExtendedOnActiveSet.at(i))
                activeSetPropID = 2;

            if(isBoosted.at(i))
                boostedPropID = 1;

            accessiblePropID    = accessibilityToMatID.find(isAccessible.at(i))->second;
            accessiblePropLowID = accessibilityToMatID.find(isAccessibleLowAccuracy.at(i))->second;
            fixedPropID         = 0;
        }

        activeSetProp.faceToMaterialID.at(i)     = activeSetPropID;
        accessibleProp.faceToMaterialID.at(i)    = accessiblePropID;
        accessiblePropLow.faceToMaterialID.at(i) = accessiblePropLowID;
        boostProp.faceToMaterialID.at(i)         = boostedPropID;
        fixedProp.faceToMaterialID.at(i)         = fixedPropID;
    }

    // Writing activeSet and accessible files
    {
        std::vector<double> verts(numVerts * 3);
        for(int i = 0; i < numVerts; ++i)
        {
            verts.at(i * 3 + 0) = V(i, 0);
            verts.at(i * 3 + 1) = V(i, 1);
            verts.at(i * 3 + 2) = V(i, 2);
        }

        std::vector<int> tris(numFaces * 3);
        for(int i = 0; i < numFaces; ++i)
        {
            tris.at(i * 3 + 0) = F(i, 0);
            tris.at(i * 3 + 1) = F(i, 1);
            tris.at(i * 3 + 2) = F(i, 2);
        }

        std::string accessibleLowFN = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_is_accessible_convergence.obj");
        std::string accessibleFN    = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_is_accessible.obj");
        std::string activeFN        = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_is_on_active_set.obj");
        std::string fixedFN         = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_is_fixed.obj");
        std::string boostedFN       = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_boost.obj");

        saveOBJ(accessibleFN.c_str()   , verts, tris, accessibleProp.materials   , accessibleProp.faceToMaterialID);
        saveOBJ(accessibleLowFN.c_str(), verts, tris, accessiblePropLow.materials, accessiblePropLow.faceToMaterialID);
        saveOBJ(activeFN.c_str()    , verts, tris, activeSetProp.materials , activeSetProp.faceToMaterialID);
        saveOBJ(fixedFN.c_str()     , verts, tris, fixedProp.materials     , fixedProp.faceToMaterialID);
        saveOBJ(boostedFN.c_str()   , verts, tris, boostProp.materials     , boostProp.faceToMaterialID);
    }

    // Computing average edge length
    double avgEdgeLength = 0.0;
    int numNonFixedTri   = 0;
#pragma omp parallel for reduction(+: avgEdgeLength) reduction(+: numNonFixedTri)
    for(int i = 0; i < numFaces; ++i)
    {
        if(isFixed.at(i))
            continue;

        const Eigen::Vector3d &v0 = V.row(F(i, 0));
        const Eigen::Vector3d &v1 = V.row(F(i, 1));
        const Eigen::Vector3d &v2 = V.row(F(i, 2));

        avgEdgeLength += (v0 - v1).norm();
        avgEdgeLength += (v1 - v2).norm();
        avgEdgeLength += (v2 - v0).norm();

        numNonFixedTri++;
    }

    avgEdgeLength /= numNonFixedTri * 3;

    const double lineLen = avgEdgeLength;

    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> millingLines;
    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> currNormalLines;
    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> beforeSmoothTargNormalLines;
    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> targNormalLines;

    for(int i = 0; i < numFaces; ++i)
    {
        const Eigen::Vector3d &v0 = V.row(F(i, 0));
        const Eigen::Vector3d &v1 = V.row(F(i, 1));
        const Eigen::Vector3d &v2 = V.row(F(i, 2));

        const Eigen::Vector3d c = (v0 + v1 + v2) / 3.0;

        millingLines.push_back({c, c + millingDir * lineLen});

        currNormalLines.push_back({c, c + currNormal.at(i)   * lineLen});
        targNormalLines.push_back({c, c + targetNormal.at(i) * lineLen});
        beforeSmoothTargNormalLines.push_back({c, c + beforeSmoothTargetNormal.at(i) * lineLen});
    }

    {
        std::string millingLinesFN = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_milling_dir.obj");
        std::string currNLinesFN   = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_curr_normals.obj");
        std::string targNLinesFN   = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_target_normals.obj");
        std::string befSmoothTargNLinesFN = fs_utils::joinPath(folder, "iter_" + std::to_string(currIteration) + "_non_smooth_target_normals.obj");

        std::ofstream millingLinesFile(millingLinesFN);
        std::ofstream currNLinesFile  (currNLinesFN);
        std::ofstream targNLinesFile  (targNLinesFN);
        std::ofstream befSmoothTargNLinesFile(befSmoothTargNLinesFN);

        const int numNonFixedTris = millingLines.size();
        for(int i = 0; i < numFaces; ++i)
        {
            millingLinesFile << "v " << millingLines.at(i).first.x()  << " " << millingLines.at(i).first.y()  << " " << millingLines.at(i).first.z()  << std::endl;
            millingLinesFile << "v " << millingLines.at(i).second.x() << " " << millingLines.at(i).second.y() << " " << millingLines.at(i).second.z() << std::endl;
            millingLinesFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;

            if(i < currNormalLines.size())
            {
                currNLinesFile << "v " << currNormalLines.at(i).first.x()  << " " << currNormalLines.at(i).first.y()  << " " << currNormalLines.at(i).first.z()  << std::endl;
                currNLinesFile << "v " << currNormalLines.at(i).second.x() << " " << currNormalLines.at(i).second.y() << " " << currNormalLines.at(i).second.z() << std::endl;
                currNLinesFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
            }

            if(i < targNormalLines.size())
            {
                targNLinesFile << "v " << targNormalLines.at(i).first.x()  << " " << targNormalLines.at(i).first.y()  << " " << targNormalLines.at(i).first.z()  << std::endl;
                targNLinesFile << "v " << targNormalLines.at(i).second.x() << " " << targNormalLines.at(i).second.y() << " " << targNormalLines.at(i).second.z() << std::endl;
                targNLinesFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
            }

            if(i < beforeSmoothTargetNormal.size())
            {
                befSmoothTargNLinesFile << "v " << beforeSmoothTargNormalLines.at(i).first.x()  << " " << beforeSmoothTargNormalLines.at(i).first.y()  << " " << beforeSmoothTargNormalLines.at(i).first.z()  << std::endl;
                befSmoothTargNLinesFile << "v " << beforeSmoothTargNormalLines.at(i).second.x() << " " << beforeSmoothTargNormalLines.at(i).second.y() << " " << beforeSmoothTargNormalLines.at(i).second.z() << std::endl;
                befSmoothTargNLinesFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
            }
        }
    }
}

bool exportSmoothedTriangles(const char *fn,
                             const Eigen::MatrixXd &V,
                             const Eigen::MatrixXi &F,
                             const std::unordered_set<int> &smoothedTris)
{
    const Eigen::Vector3d smoothedColor   (0.7, 0.3, 0.3);
    const Eigen::Vector3d nonSmoothedColor(0.7, 0.7, 0.7);

    std::vector<double> colors(F.rows() * 3);
    for(int i = 0; i < F.rows(); ++i)
    {
        const Eigen::Vector3d *c = &nonSmoothedColor;
        if(smoothedTris.count(i) > 0)
            c = &smoothedColor;

        colors[i * 3 + 0] = c->x();
        colors[i * 3 + 1] = c->y();
        colors[i * 3 + 2] = c->z();
    }

    return saveOBJ(fn, V, F, &colors);
}

bool exportAccessibilityOBJ(const char *fn,
                            const Eigen::MatrixXd &V,
                            const Eigen::MatrixXi &F,
                            const std::vector<bool> &isFixed,
                            const std::vector<AccessibilityType> &isAccessible)
{
    const Eigen::Vector3d accColor_POSITIVE(0.3, 0.3, 0.7);
    const Eigen::Vector3d accColor_NEGATIVE(0.3, 0.7, 0.3);
    const Eigen::Vector3d accColor_NEITHER (0.7, 0.3, 0.3);
    const Eigen::Vector3d accColor_BOTH    (1.0, 1.0, 1.0);

    const std::unordered_map<AccessibilityType, int> accessibilityToMatID = {
        {AccessibilityType::POSITIVE_DIR, 0},
        {AccessibilityType::NEGATIVE_DIR, 1},
        {AccessibilityType::NEITHER     , 2},
        {AccessibilityType::BOTH_DIRS   , 3}
    };

    const int numVerts = V.rows();
    const int numFaces = F.rows();

    OBJProperty accessibleProp;
    accessibleProp.materials.emplace_back(accColor_POSITIVE);
    accessibleProp.materials.emplace_back(accColor_NEGATIVE);
    accessibleProp.materials.emplace_back(accColor_NEITHER);
    accessibleProp.materials.emplace_back(accColor_BOTH);
    accessibleProp.faceToMaterialID.resize(numFaces);

#pragma omp parallel for
    for(int i = 0; i < numFaces; ++i)
    {
        int accessiblePropID = 0;

        if(!isFixed.at(i))
            accessiblePropID = accessibilityToMatID.find(isAccessible.at(i))->second;

        accessibleProp.faceToMaterialID.at(i)    = accessiblePropID;
    }

    // Writing activeSet and accessible files
    {
        std::vector<double> verts(numVerts * 3);
        for(int i = 0; i < numVerts; ++i)
        {
            verts.at(i * 3 + 0) = V(i, 0);
            verts.at(i * 3 + 1) = V(i, 1);
            verts.at(i * 3 + 2) = V(i, 2);
        }

        std::vector<int> tris(numFaces * 3);
        for(int i = 0; i < numFaces; ++i)
        {
            tris.at(i * 3 + 0) = F(i, 0);
            tris.at(i * 3 + 1) = F(i, 1);
            tris.at(i * 3 + 2) = F(i, 2);
        }

        return saveOBJ(fn, verts, tris, accessibleProp.materials, accessibleProp.faceToMaterialID);
    }
}