#include "saveOFF.h"
#include "../utils/filesystem_utils.h"

#include <fstream>
#include <iomanip>

using namespace io;

static void eigenToVectorRepr(const Eigen::MatrixXd &V,
                              const Eigen::MatrixXi &F,
                              std::vector<double> &verts,
                              std::vector<int>    &tris)
{
    const int numVerts = V.rows();
    const int numFaces = F.rows();

    verts.resize(numVerts * 3);
    for(int i = 0; i < numVerts; ++i)
    {
        verts.at(i * 3 + 0) = V(i, 0);
        verts.at(i * 3 + 1) = V(i, 1);
        verts.at(i * 3 + 2) = V(i, 2);
    }

    tris.resize(numFaces * 3);
    for(int i = 0; i < numFaces; ++i)
    {
        tris.at(i * 3 + 0) = F(i, 0);
        tris.at(i * 3 + 1) = F(i, 1);
        tris.at(i * 3 + 2) = F(i, 2);
    }
}

bool io::saveOFF(const char *fn,
                 const std::vector<double> &vertices,
                 const std::vector<int>    &triangles)
{
    if(!fn)
        return false;

    std::string name = fs_utils::getFileName(fn);
    std::string dir  = fs_utils::getPath(fn);

    std::ofstream objFile(fn);
    if(!objFile.good())
    {
        printf("Error while creating obj file: %s\n", fn);
        return false;
    }

    const int numVerts = (int) vertices.size() / 3;
    const int numTris  = (int) triangles.size() / 3;

    objFile << "OFF" << std::endl;
    objFile << numVerts << " " << numTris << " 0" << std::endl;

    // Writing vertices
    for(int i = 0; i < numVerts; ++i)
        objFile << std::fixed << std::setprecision(8) << vertices[i * 3 + 0] << " "
                                                         << vertices[i * 3 + 1] << " "
                                                         << vertices[i * 3 + 2] << std::endl;

    for(int t = 0; t < numTris; ++t)
    {
        const int *tri  = &triangles.at(t * 3);
        objFile << "3 " << tri[0] << " " << tri[1] << " " << tri[2] << std::endl;
    }

    return true;
}

bool io::saveOFF(const char *fn,
                 const std::vector<double> &vertices,
                 const std::vector<int>    &triangles,
                 const std::vector<int>    &filteredFaces)
{
    std::vector<int> NF(filteredFaces.size() * 3);
#pragma omp parallel for
    for(int i = 0; i < filteredFaces.size(); ++i)
    {
        const int fid = filteredFaces.at(i);
        NF.at(i * 3 + 0) = triangles.at(fid * 3 + 0);
        NF.at(i * 3 + 1) = triangles.at(fid * 3 + 1);
        NF.at(i * 3 + 2) = triangles.at(fid * 3 + 2);
    }

    return io::saveOFF(fn, vertices, NF);
}

bool io::saveOFF(const char *fn,
                 const Eigen::MatrixXd &V,
                 const Eigen::MatrixXi &F)
{
    std::vector<double> verts;
    std::vector<int>    tris;
    eigenToVectorRepr(V, F, verts, tris);

    return io::saveOFF(fn, verts, tris);
}

bool io::saveOFF(const char *fn,
                 const Eigen::MatrixXd &V,
                 const Eigen::MatrixXi &F,
                 const std::vector<int>    &filteredFaces)
{
    Eigen::MatrixXi NF(filteredFaces.size(), 3);
#pragma omp parallel for
    for(int i = 0; i < filteredFaces.size(); ++i)
        NF.row(i) = F.row(filteredFaces.at(i));

    return io::saveOFF(fn, V, NF);
}
