#pragma once

#include <Eigen/Core>
#include <vector>
#include <string>
#define _USE_MATH_DEFINES
#include <math.h>

#define radians(deg) ((deg) * M_PI  / 180.0)
#define degrees(rad) ((rad) * 180.0 / M_PI)

// TODO: change name to TO_STR
#define STR(val) (std::to_string(val))

#define SORTED_PAIR(i, j) {std::min(i, j), std::max(i, j)}

#define FTETWILD_EXE "FloatTetwild_bin.exe"

namespace reg {

struct SlicesInfo
{
    std::vector<Eigen::MatrixXd>   slicesV;
    std::vector<Eigen::MatrixXi>   slicesT;
    std::vector<Eigen::Vector3d>   slicesD;
    std::vector<std::vector<bool>> isSlicingFace;
    std::vector<int>               slicesIterID;
    std::vector<double>            slicesThickness;
    std::vector<std::string>       slicesName;

    std::string modelName;
};

struct RemeshingData
{
    RemeshingData();

    // If true, the remeshing tool will be called with an option
    // to not produce edges longer than the average edge lengths
    bool keepResolution;

    // Error tolerance used by the remeshing tool. Any value smaller
    // than zero forces the remeshing tool to use its default value (default is 1e-3).
    // epsilon = diag_of_bbox * errorTol;
    double errorTol;

    // Tetrahedral mesh filename
    // When it is provided, the remesher is not called
    std::string meshFN;

    // Defines the folder where fTetWild.exe can be found
    std::string exeFolder;

    // Extra options
    bool labelingOnly;

    std::string outFolder;
    std::string tempFolder;

    // Debug options
    bool exportLabeledMesh;
    bool exportDebugData;
};

struct RegistrationData
{
    // TODO: make these methods non-static
    static const std::string& TempFolder();
    static void SetTempFolder(const std::string &folder);

    // Debug options
    static bool ExportDebugData();
    static void EnableExportDebugData(bool val);

    // Defined as a percentage of the slice thickness
    double waveLength;
    double safetyConeAngle;
    double smoothRegionMult;

    std::string outFolder;

private:
    static std::string tempFolder;
    static bool exportDebugData;
};
};
