#pragma once

#include "common_types.h"

#include <Eigen/Core>
#include <vector>
#include <unordered_set>

struct ComponentsInfo
{
    ComponentsInfo();

    int numComponents;

    // It stores the list of interface faces for each existing components
    std::vector<std::vector<TetFace>> compInterfaceFaces;
    
    // For each interface face in the compInterfaceFaces, it stores the adjacent
    // component (-1 for boundary faces)
    std::vector<std::vector<int>> compInterfaceFacesAdjComp;
    
    // Vertices located on the model's original surface
    std::unordered_set<int> sideVIDs;

    // Vertices located on internal interfaces
    std::unordered_set<int> interfaceVIDs;
};
ComponentsInfo computeComponentsInfo(const Eigen::MatrixXd  &V,
                                     const Eigen::MatrixXi  &T,
                                     const std::vector<int> &labels);

struct ComponentMesh
{
    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
};
std::vector<ComponentMesh> computeComponentsMesh(const Eigen::MatrixXd &V,
                                                 const Eigen::MatrixXi &T,
                                                 const ComponentsInfo  &info);
