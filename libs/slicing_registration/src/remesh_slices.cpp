#include "remesh_slices.h"
#include "common_types.h"
#include "average_edge_len.h"
#include "components_info.h"
#include "slicing_registration.h"
#include "vertex_tet_adjacency.h"
#include "mesh_from_filtered_faces.h"
#include "post_process_remesh.h"
#include "refine_tet_mesh.h"
#include "tet_face_vids.h"
#include "tet_face_centroid.h"
#include "io/readMSH.h"
#include "utils/filesystem_utils.h"
#include "utils/execute_cmd.h"
#include "io/saveOFF.h"
#include "io/saveVTK.h"

#include <igl/readMESH.h>
#include <igl/writeOBJ.h>
#include <igl/bounding_box_diagonal.h>
#include <igl/barycenter.h>
#include <igl/Hit.h>
#include <igl/embree/EmbreeIntersector.h>
#include <igl/tet_tet_adjacency.h>
#include <sstream>
#include <iomanip>
#include <iostream>

#include <fstream>
#include <chrono>

// TODO: remove it
#include "io/saveOBJ.h"

static const char *REMESHING_TOOL_EXE = "FloatTetwild_bin.exe";

void mergeSlicesIntoMesh(const std::vector<Eigen::MatrixXd> &slicesV,
                         const std::vector<Eigen::MatrixXi> &slicesF,
                         Eigen::MatrixXd &V,
                         Eigen::MatrixXi &F)
{
    const int numSlices = (int) slicesV.size();

    // Merge all slices meshes into a single one
    int numAllVerts = 0;
    int numAllFaces = 0;
#pragma omp parallel for reduction(+: numAllVerts) reduction(+: numAllFaces)
    for(int i = 0; i < numSlices; ++i)
    {
        numAllVerts += (int) slicesV.at(i).rows();
        numAllFaces += (int) slicesF.at(i).rows();
    }

// TODO: make it parallel
    V.resize(numAllVerts, 3);
    F.resize(numAllFaces, 3);
    int lastVertID = 0;
    int lastFaceID = 0;
    for(int i = 0; i < numSlices; ++i)
    {
        const int sliceNumVerts = (int) slicesV.at(i).rows();
        const int sliceNumFaces = (int) slicesF.at(i).rows();

        V.block(lastVertID, 0, sliceNumVerts, 3) = slicesV.at(i);
        F.block(lastFaceID, 0, sliceNumFaces, 3) = slicesF.at(i);
        F.block(lastFaceID, 0, sliceNumFaces, 3).array() += lastVertID;

        lastVertID += (int) slicesV.at(i).rows();
        lastFaceID += (int) slicesF.at(i).rows();
    }
}


double computeRemesherEpsilon(const std::vector<Eigen::MatrixXd>   &slicesV,
                              const std::vector<Eigen::MatrixXi>   &slicesF,
                              const std::vector<std::vector<bool>> &isSlicingFace,
                              const Eigen::MatrixXd                &unifiedV,
                              double &avgEdgeLen)
{
    double accum = 0.0;
    for(int i = 0; i < slicesV.size(); ++i)
    {
        const Eigen::MatrixXd &V = slicesV.at(i);
        const Eigen::MatrixXi &F = slicesF.at(i);

        const std::vector<bool> &isSlice = isSlicingFace.at(i);

        std::vector<bool> selected(isSlice.size());
        for(int x = 0; x < selected.size(); ++x)
            selected.at(x) = !isSlice.at(x);

        accum += computeAverageEdgeLength(V, F, selected);
    }

    avgEdgeLen = accum / slicesV.size();
    printf("AVG Edge Length: %f\n", avgEdgeLen);
    return avgEdgeLen / igl::bounding_box_diagonal(unifiedV);
}

bool exportUnifiedMesh(const std::string &fn,
                       const Eigen::MatrixXd &V,
                       const Eigen::MatrixXi &F)
{
    return io::saveOFF(fn.c_str(), V, F);
}

void callRemeshingTool(const std::string &fn, const reg::RemeshingData &data, double epsilon)
{
    std::cout << "Starting Remesher..." << std::endl;
    auto startTimer = std::chrono::high_resolution_clock::now();

    std::ostringstream oss;
    oss << "-i " << fs_utils::quotePath(fn) << " ";

    if(epsilon > 0.0)
        oss <<  "-l " << std::fixed << std::setprecision(8) << epsilon << " ";

    if(data.errorTol > 0.0)
        oss << "-e " << std::fixed << std::setprecision(8) << data.errorTol << " ";

    oss << "--disable-wn" << " ";
    oss << "--stage 8";

    std::vector<std::string> baseDirs;
    baseDirs.push_back(data.exeFolder);
    baseDirs.push_back("");

    std::string commandStr;
    for(const auto &str : baseDirs)
    {
        std::string tempCMD = fs_utils::joinPath(str, REMESHING_TOOL_EXE);
        if(fs_utils::fileExists(tempCMD))
        {
            printf("[INFO] %s was found at %s.\n", REMESHING_TOOL_EXE, str.c_str());
            commandStr = tempCMD;
            break;
        }
        else
            printf("[WARNING] Could not find %s at %s.\n", REMESHING_TOOL_EXE, str.c_str());
    }

    commandStr = fs_utils::quotePath(commandStr);

    // Export commandStr to a file so that we know the parameters used in case of crashing
    {
        std::string name = fs_utils::getFileName(fn);
        std::string path = fs_utils::getPath(fn);
        std::string paramFN = fs_utils::joinPath(path, name + "_fTetWild_cmd.txt");

        std::ofstream outFile(paramFN);
        outFile << commandStr << " " << oss.str();
    }

	  system("pwd");
    std::cout << commandStr << " " << oss.str() << std::endl;
    if(fs_utils::executeCommand(commandStr.c_str(), oss.str().c_str()) != 0)
    {
        system("pwd");
        throw std::runtime_error("Error while calling the remeshing tool with the following command:\n    " + commandStr);
    }

    auto endTimer = std::chrono::high_resolution_clock::now();
    auto duration = std::chrono::duration_cast<std::chrono::seconds>(endTimer - startTimer).count();

    std::cout << "Remeshing: " << duration << " ms" << std::endl;
}

void loadOutputMesh(const std::string &fn,
                    Eigen::MatrixXd   &tetV,
                    Eigen::MatrixXi   &tetT)
{
    printf("Loading original tetmesh: %s\n", fn.c_str());
    if(!io::readMSH(fn, tetV, tetT))
        throw std::runtime_error("Could not load the remeshed tetrahedral mesh: " + fn);
}

void remeshSlices(const reg::SlicesInfo &slices,
                  const reg::RemeshingData &data,
                  const std::string &inFN,
                  const std::string &outFN,
                  Eigen::MatrixXd &tetV,
                  Eigen::MatrixXi &tetT)
{
    Eigen::MatrixXd unifiedV;
    Eigen::MatrixXi unifiedF;
    mergeSlicesIntoMesh(slices.slicesV, slices.slicesT, unifiedV, unifiedF);

    exportUnifiedMesh(inFN, unifiedV, unifiedF);

    double epsilon = -DBL_MAX;
    double avgEdgeLen;
    if(data.keepResolution)
        epsilon = computeRemesherEpsilon(slices.slicesV, slices.slicesT, slices.isSlicingFace, unifiedV, avgEdgeLen);

    printf("Bbox: %f\n", igl::bounding_box_diagonal(unifiedV));
    printf("Epsilon: %f\n", epsilon);

    callRemeshingTool(inFN, data, epsilon);
    loadOutputMesh(outFN, tetV, tetT);
}