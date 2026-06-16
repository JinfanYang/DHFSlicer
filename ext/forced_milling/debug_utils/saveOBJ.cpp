#include "saveOBJ.h"
#include "filesystem_utils.h"

#include <fstream>
#include <iomanip>

void eigenToVectorRepr(const Eigen::MatrixXd &V,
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

bool saveOBJ(const char *fn,
             const std::vector<double> &vertices,
             const std::vector<int>    &triangles,
             const std::vector<OBJMaterial> &materials,
             const std::vector<int>         &faceToMaterialID)
{
    if(!fn)
        return false;

    std::string name = fs::getFileName(fn);
    std::string dir  = fs::getPath(fn);
    const bool hasMaterials = materials.size() > 0;

    std::ofstream objFile(fn);
    if(!objFile.good())
    {
        printf("Error while creating obj file: %s\n", fn);
        return false;
    }

    std::string mtlFn = fs::joinPath(dir,  name + ".mtl");
    if(hasMaterials)
        objFile << "mtllib " << name + ".mtl" << std::endl;

    // Writing vertices
    const int numVerts = (int) vertices.size() / 3;
    for(int i = 0; i < numVerts; ++i)
        objFile << "v " << std::fixed << std::setprecision(8) << vertices[i * 3 + 0] << " "
                                                              << vertices[i * 3 + 1] << " "
                                                              << vertices[i * 3 + 2] << std::endl;

    const int numTris = (int) triangles.size() / 3;
    for(int t = 0; t < numTris; ++t)
    {
        const int *tri  = &triangles.at(t * 3);

        if(hasMaterials)
        {
            const int matID = faceToMaterialID.at(t);
            objFile << "usemtl material_" + std::to_string(matID) << std::endl;
        }

        objFile << "f " << tri[0] + 1 << " " << tri[1] + 1 << " " << tri[2] + 1 << std::endl;
    }

    if(hasMaterials)
    {
        std::ofstream mtlFile(mtlFn);
        if(!mtlFile.good())
        {
            printf("Error while creating mtl file: %s\n", fn);
            return false;
        }

        for(int m = 0; m < materials.size(); ++m)
        {
            const auto &material = materials.at(m);

            mtlFile << "newmtl material_" + std::to_string(m) << std::endl;
            mtlFile << "Kd " << std::fixed << std::setprecision(8) << material.Kd.x() << " "
                                                                   << material.Kd.y() << " "
                                                                   << material.Kd.z() << std::endl;
        }
    }

    return true;
}

bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &F,
             const std::vector<OBJMaterial> &materials,
             const std::vector<int>         &faceToMaterialID)
{
    std::vector<double> verts;
    std::vector<int> tris;
    eigenToVectorRepr(V, F, verts, tris);

    return saveOBJ(fn, verts, tris, materials, faceToMaterialID);
}

bool saveOBJ(const char *fn,
             const std::vector<double> &vertices,
             const std::vector<int>    &triangles,
             const std::vector<double> *faceColors)
{
    int numMaterials = faceColors ? triangles.size() / 3 : 0;

    std::vector<OBJMaterial> materials;
    std::vector<int> faceToMatID;
    if(numMaterials > 0)
    {
        materials.resize(triangles.size() / 3);
        faceToMatID.resize(triangles.size() / 3);

        for(int i = 0; i < triangles.size() / 3; ++i)
            materials.at(i).Kd << (*faceColors)[i * 3 + 0], (*faceColors)[i * 3 + 1], (*faceColors)[i * 3 + 2];
    }

    return saveOBJ(fn, vertices, triangles, materials, faceToMatID);
}

bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &F,
             const std::vector<double> *faceColors)
{
    std::vector<double> verts;
    std::vector<int> tris;
    eigenToVectorRepr(V, F, verts, tris);

    return saveOBJ(fn, verts, tris, faceColors);
}

bool saveOBJ(const char *fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &F,
             const std::vector<int>    &filteredFaces,
             const std::vector<double> *faceColors)
{
    Eigen::MatrixXi NF(filteredFaces.size(), 3);
#pragma omp parallel for
    for(int i = 0; i < filteredFaces.size(); ++i)
        NF.row(i) = F.row(filteredFaces.at(i));

    return saveOBJ(fn, V, NF, faceColors);
}
