#include "components_info.h"
#include "mesh_from_filtered_faces.h"
#include "tet_face_vids.h"
#include <igl/tet_tet_adjacency.h>

// TODO: remove it
#include <igl/writeOBJ.h>

ComponentsInfo::ComponentsInfo()
: numComponents(0)
{
}

void computeInterfaceFaces(const Eigen::MatrixXi  &T,
                           const Eigen::MatrixXi  &TT,
                           const std::vector<int> &labels,
                           ComponentsInfo &info)
{
    info.compInterfaceFaces.resize(info.numComponents);
    info.compInterfaceFacesAdjComp.resize(info.numComponents);

    const int numTets = (int) T.rows();
    for(int tet = 0; tet < numTets; ++tet)
    {
        const int label = labels.at(tet);
        if(label < 0)
            continue;

        for(int face = 0; face < 4; ++face)
        {
            const int adjTet = TT(tet, face);
            const int adjLabel = adjTet >= 0 ? labels.at(adjTet) : -1;

            if(adjLabel < 0 || label != adjLabel)
            {
                info.compInterfaceFaces.at(label).emplace_back(tet, face);
                info.compInterfaceFacesAdjComp.at(label).push_back(adjLabel);
            }
        }
    }
}

void classifyVertices(const Eigen::MatrixXd &V,
                      const Eigen::MatrixXi &T,
                      ComponentsInfo &info)
{
    for(int c = 0; c < info.numComponents; ++c)
    {
        const auto &faces = info.compInterfaceFaces.at(c);
        const auto &facesAdjComp = info.compInterfaceFacesAdjComp.at(c);

        for(int f = 0; f < faces.size(); ++f)
        {
            const auto &face = faces.at(f);
            const int adjSliceID = facesAdjComp.at(f);

            std::array<int, 3> faceVIDs;
            tetFaceVIDs(T, face, faceVIDs);

            for(int vid : faceVIDs)
                if(adjSliceID == -1)
                    info.sideVIDs.insert(vid);
                else
                    info.interfaceVIDs.insert(vid);
        }
    }
}

ComponentsInfo computeComponentsInfo(const Eigen::MatrixXd  &V,
                                     const Eigen::MatrixXi  &T,
                                     const std::vector<int> &labels)
{
    ComponentsInfo info;

    const int maxLabel = *std::max_element(labels.begin(), labels.end());
    if(maxLabel <= 0)
        return info;

    info.numComponents = maxLabel + 1;

    Eigen::MatrixXi TT;
    Eigen::MatrixXi TTi;
    igl::tet_tet_adjacency(T, TT, TTi);

    computeInterfaceFaces(T, TT, labels, info);
    classifyVertices(V, T, info);

    return info;
}

std::vector<ComponentMesh> computeComponentsMesh(const Eigen::MatrixXd &V,
                                                 const Eigen::MatrixXi &T,
                                                 const ComponentsInfo  &info)
{
    std::vector<ComponentMesh> meshes(info.numComponents);

    for(int i = 0; i < info.numComponents; ++i)
        extractSurfaceFromFilteredFaces(V, T,
                                        info.compInterfaceFaces.at(i),
                                        meshes.at(i).V, meshes.at(i).F);
    return meshes;
}
