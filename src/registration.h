#pragma once

#include <registration/registration_process.h>
#include <Eigen/Core>
#include <vector>
#include <string>

struct RegistrationParams
{
    RegistrationParams(const std::vector<std::vector<Eigen::MatrixXd>>   &slicesV,
                       const std::vector<std::vector<Eigen::MatrixXi>>   &slicesF,
                       const std::vector<std::vector<std::vector<bool>>> &isCuttingFace,
                       const std::vector<int> &selectedDirs,
                       const std::vector<Eigen::Vector3d> &slicingDirs);

    const std::vector<std::vector<Eigen::MatrixXd>>   &slicesV;
    const std::vector<std::vector<Eigen::MatrixXi>>   &slicesF;
    const std::vector<std::vector<std::vector<bool>>> &isCuttingFace;
    const std::vector<int> &selectedDirs;
    const std::vector<Eigen::Vector3d> &slicingDirs;

    // Slice thickness
    double thickness;

    // Model name
    std::string modelName;

    /***********************************
     * Registration options
     ***********************************/
    // Wave length is defined as a percentage of the slice thickness
    double waveLength;

    // Angle (radians) of the maximum tangent procuded by the wave deformation
    double safetyConeAngle;

    // Smooth region defined around the waved interfaces.
    // It is defined as a multiple of the wave length (model unit). 
    //         i.e. smoothRegionLength =  waveLength * tickness * smoothRegionMult; 
    double smoothRegionMult;

    /***********************************
     * Options
     ***********************************/
    // When enabled, the code will stop right after exporting
    // the labeled tetrahedral mesh. The exportLabeledMesh will
    // be ignored in this case, and the tetmesh will always be
    // exported.
    bool labelingOnly;
    
    // Defines whether the labeled tetmesh must be exported
    bool exportLabeledMesh;

    // Defines whether the debugging files must be generated
    bool exportDebugData;

    /***********************************
     * Paths
     ***********************************/
    // TODO: remove it
    std::string meshFN;

    // Folder where the waved sliced must be exported
    std::string outFolder;

    // Folder's name where the debugging files will be generated.
    // A folder with this name will be created inside the outFolder.
    std::string tempFolderName;

    // Folder where the remesher .exe can be found
    // If nothing is found, it will search inside the executable directory.
    std::string exeFolder;

private:
    RegistrationParams();
};

// This function may throw std::runtime_error
bool slicingRegistration(const RegistrationParams &params);
