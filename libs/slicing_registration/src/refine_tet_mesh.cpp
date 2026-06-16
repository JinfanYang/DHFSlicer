#include "refine_tet_mesh.h"
#include "common_types.h"

#if defined(ENABLE_MIDPOINT_SUBDIVISION)
#include "mesh_from_filtered_faces.h"
#include "midpoint_subdivision.h"
#include "filesystem_utils.h"
#include "saveVTK.h"

#include <igl/writeOFF.h>
#include <igl/writeMESH.h>
#include <igl/copyleft/tetgen/tetrahedralize.h>
#include <set>

#include "debug_utils/saveOBJ.h"
#endif

void getTriangleMesh(const Eigen::MatrixXd &V,
                     const Eigen::MatrixXi &T,
                     const Eigen::MatrixXi &TT,
                     const Eigen::MatrixXi &TTi,
                     const std::vector<int> &labels,
                     Eigen::MatrixXd &SV,
                     Eigen::MatrixXi &SF)
{
#if defined(ENABLE_MIDPOINT_SUBDIVISION)
    std::set<TetFace> processedFaces;
    std::vector<TetFace> surfFaces;

    for(int i = 0; i < T.rows(); ++i)
    {
        const int label = labels.at(i);
        if(label < 0)
            continue;

        for(int face = 0; face < 4; ++face)
        {
            if(processedFaces.count(TetFace(i, face)) > 0)
                continue;

            const int adjTet    = TT(i, face);
            const int adjTetFid = TTi(i, face);
            const int adjLabel  = adjTet >= 0 ? labels.at(adjTet) : -1;

            if(adjLabel < 0 || adjLabel != label)
            {
                surfFaces.emplace_back(i, face);
                processedFaces.emplace(i, face);
                processedFaces.emplace(adjTet, adjTetFid);
            }
        }
    }

    extractSurfaceFromFilteredFaces(V, T, surfFaces, SV, SF);
#endif
}

void refineTetMesh(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &T,
                   const Eigen::MatrixXi &TT,
                   const Eigen::MatrixXi &TTi,
                   const std::vector<int> &labels,
                   const double idealEdgeLen,
                   const std::string &outFN)
{
#if !defined(ENABLE_MIDPOINT_SUBDIVISION)
    throw std::runtime_error("refineTetMesh function is disable. Check ENABLE_MIDPOINT_SUBDIVISION flag.");
#else
    const std::string folder = fs_utils::getPath(outFN);
    const std::string name   = fs_utils::getFileName(outFN);

    printf("Refining input tetmesh. Folder: %s\n", folder.c_str());

    Eigen::MatrixXd SV;
    Eigen::MatrixXi SF;
    getTriangleMesh(V, T, TT, TTi, labels, SV, SF);

    Eigen::MatrixXd refV;
    Eigen::MatrixXi refF;
    applyMidpointSubdivision(SV, SF, idealEdgeLen, refV, refF);

    std::string inFile = fs_utils::joinPath(folder, name + "_ref.off");
    if(!igl::writeOFF(inFile, refV, refF))
        throw std::runtime_error("refineTetMesh: could not write the refined mesh file: " + inFile);

    Eigen::MatrixXd tTV;
    Eigen::MatrixXi tTT;
    Eigen::MatrixXi tTF;
    igl::copyleft::tetgen::tetrahedralize(refV, refF, "nnpY", tTV, tTT, tTF);

    //std::vector<VTKProperty> props;
    //std::string tetFileFN = fs_utils::joinPath(folder, name + "_ref.vtk");
    //saveVTK(tetFileFN.c_str(), tTV, tTT, props);

    igl::writeMESH(outFN, tTV, tTT, tTF);
    printf("Refined mesh exported to: %s\n", outFN.c_str());
#endif
}