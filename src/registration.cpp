#include "registration.h"
#include <registration/registration_process.h>
#include <registration/utils/filesystem_utils.h>

static std::string getSliceName(const std::string &modelName,
                                const int blockID,
                                const int dirID,
								const int sliceID)
{
    return std::to_string(blockID) + "_" + modelName + "_" + std::to_string(dirID) + "_slice_" + std::to_string(sliceID);
}

RegistrationParams::RegistrationParams(const std::vector<std::vector<Eigen::MatrixXd>>   &slicesV,
                                       const std::vector<std::vector<Eigen::MatrixXi>>   &slicesF,
                                       const std::vector<std::vector<std::vector<bool>>> &isCuttingFace,
                                       const std::vector<int> &selectedDirs,
                                       const std::vector<Eigen::Vector3d> &slicingDirs)
: slicesV(slicesV)
, slicesF(slicesF)
, isCuttingFace(isCuttingFace)
, selectedDirs(selectedDirs)
, slicingDirs(slicingDirs)
{
}

bool slicingRegistration(const RegistrationParams &params)
{
    std::string tempFolder         = fs_utils::joinPath(params.outFolder, params.tempFolderName);
    std::string remeshingFolder    = fs_utils::joinPath(tempFolder, "remeshing");
    std::string registrationFolder = fs_utils::joinPath(tempFolder, "registration");

    fs_utils::createFolder(tempFolder);
    fs_utils::createFolder(remeshingFolder);
    fs_utils::createFolder(registrationFolder);

    reg::RemeshingData remeshingData;
    remeshingData.keepResolution = true;
    remeshingData.labelingOnly = params.labelingOnly;
    remeshingData.tempFolder   = remeshingFolder;
    remeshingData.outFolder    = params.outFolder;
    remeshingData.exeFolder    = params.exeFolder;
    remeshingData.exportDebugData   = params.exportDebugData;
    remeshingData.exportLabeledMesh = params.exportLabeledMesh;

    reg::RegistrationData registrationData;
    registrationData.waveLength       = params.waveLength;
    registrationData.safetyConeAngle  = radians(params.safetyConeAngle);
    registrationData.smoothRegionMult = params.smoothRegionMult;
    registrationData.outFolder        = params.outFolder;
    reg::RegistrationData::SetTempFolder(registrationFolder);
    reg::RegistrationData::EnableExportDebugData(params.exportDebugData);

    const int numBlocks = (int) params.slicesV.size();
    int numSlices = 0;
    for(int b = 0; b < numBlocks; ++b)
        numSlices += (int) params.slicesV.at(b).size();

    reg::SlicesInfo slices;
    slices.modelName = params.modelName;
    slices.slicesV.resize(numSlices);
    slices.slicesT.resize(numSlices);
    slices.slicesD.resize(numSlices);
    slices.isSlicingFace.resize(numSlices);
    slices.slicesIterID.resize(numSlices);
    slices.slicesThickness.resize(numSlices, params.thickness);
    slices.slicesName.resize(numSlices);

    int sliceID = 0;
    for(int b = 0; b < numBlocks; ++b)
    {
        const int dirID = params.selectedDirs.at(b);

        for(int s = 0; s < params.slicesV.at(b).size(); ++s)
        {
            slices.slicesV.at(sliceID) = params.slicesV.at(b).at(s);
            slices.slicesT.at(sliceID) = params.slicesF.at(b).at(s);
            slices.isSlicingFace.at(sliceID) = params.isCuttingFace.at(b).at(s);
            slices.slicesIterID.at(sliceID) = b;
            slices.slicesD.at(sliceID) = params.slicingDirs.at(dirID);
            slices.slicesName.at(sliceID) = getSliceName(params.modelName, b, dirID, s);

            sliceID++;
        }
    }

    return reg::performRegistration(slices, remeshingData, registrationData);
}
