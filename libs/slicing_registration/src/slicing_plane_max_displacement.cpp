#include "slicing_plane_max_displacement.h"
#include "common_types.h"
#include "tet_face_vids.h"
#include "components_info.h"
#include "mesh_from_filtered_faces.h"
#include <set>
#include <unordered_set>
#include <igl/embree/EmbreeIntersector.h>

// TODO: debug only
#include <fstream>
#include <string>
#include "utils/filesystem_utils.h"
#include "io/saveOBJ.h"

using EmbreeIntersector = igl::embree::EmbreeIntersector;


void exportAllTestedVertices(const Eigen::MatrixXd &V,
                             const std::unordered_set<int> &allVerts,
                             const int compID)
{
    std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_verts_comp_" + STR(compID) + ".obj");
    fn = fs_utils::getUniqueFilename(fn);

    std::vector<double> allVertsVec(allVerts.size() * 3);
    int i = 0;
    for(int vid : allVerts)
    {
        allVertsVec.at(i * 3 + 0) = V.row(vid).x();
        allVertsVec.at(i * 3 + 1) = V.row(vid).y();
        allVertsVec.at(i * 3 + 2) = V.row(vid).z();

        i++;
    }

    io::saveOBJ(fn.c_str(), allVertsVec);
}

void exportAllHittingFaces(const Eigen::MatrixXd &V,
                           const Eigen::MatrixXi &T,
                           const std::vector<TetFace> &hittingFaces,
                           const int compID)
{
    Eigen::MatrixXi faces(V.rows(), 3);

    int i = 0;
    for(const auto &face : hittingFaces)
    {
        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);

        faces.row(i) << faceVIDs[0], faceVIDs[1], faceVIDs[2];
        i++;
    }

    std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_faces_comp_" + STR(compID) + ".obj");
    fn = fs_utils::getUniqueFilename(fn);
    io::saveOBJ(fn.c_str(), V, faces);
}

void exportHittingMesh(const Eigen::MatrixXd &V,
                       const Eigen::MatrixXi &F,
                       const int compID) // TODO: debug info only
{
    std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_mesh_comp_" + STR(compID) + ".obj");
    fn = fs_utils::getUniqueFilename(fn);
    io::saveOBJ(fn.c_str(), V, F);
}

void exportHitPoints(const Eigen::MatrixXd &V,
                     const std::unordered_map<int, std::pair<Eigen::Vector3f, Eigen::Vector3f>> &hitPoints,
                     const int compID)
{
    std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_hit_points_comp_" + STR(compID) + ".obj");
    fn = fs_utils::getUniqueFilename(fn);

    std::ofstream outFile(fn);

    int i = 0;
    for(auto hit : hitPoints)
    {
        const int vid = hit.first;

        const Eigen::Vector3d &v = V.row(vid);
        const Eigen::Vector3f &pP = hit.second.first;
        const Eigen::Vector3f &pN = hit.second.second;

        outFile << "v " << v.x()  << " " << v.y() << " " << v.z() << std::endl;
        outFile << "v " << pP.x() << " " << pP.y() << " " << pP.z() << std::endl;
        outFile << "v " << pN.x() << " " << pN.y() << " " << pN.z() << std::endl;
        outFile << "l " << i * 3 + 1 << " " << i * 3 + 2 << std::endl; 
        outFile << "l " << i * 3 + 1 << " " << i * 3 + 3 << std::endl; 

        i++;
    }
}

void exportAllRays(const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &posRays,
                   const std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> &negRays,
                   const int compID)
{
    std::string posfn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_pos_rays_comp_" + STR(compID) + ".obj");
    std::string negfn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_neg_rays_comp_" + STR(compID) + ".obj");
    std::ofstream posRaysFile(posfn);
    std::ofstream negRaysFile(negfn);

    for(int i = 0; i < posRays.size(); ++i)
    {
        const Eigen::Vector3d &v  = posRays.at(i).first;
        const Eigen::Vector3d &ph = v + posRays.at(i).second * 10.0;
        const Eigen::Vector3d &nh = v + negRays.at(i).second * 10.0;

        posRaysFile << "v " << v.x() << " " << v.y() << " " << v.z() << std::endl;
        posRaysFile << "v " << ph.x() << " " << ph.y() << " " << ph.z() << std::endl;
        posRaysFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;

        negRaysFile << "v " << v.x() << " " << v.y() << " " << v.z() << std::endl;
        negRaysFile << "v " << nh.x() << " " << nh.y() << " " << nh.z() << std::endl;
        negRaysFile << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
    }
}

void exportInvalidHits(const std::vector<std::pair<Eigen::Vector3f, Eigen::Vector3f>> &invalidHits,
                       const int compID)
{
    if(invalidHits.empty())
        return;

    std::string fn = fs_utils::joinPath(reg::RegistrationData::TempFolder(), "max_displacement_hit_invalid_comp_" + STR(compID) + ".obj");
    fn = fs_utils::getUniqueFilename(fn);

    std::ofstream outFile(fn);
    int i = 0;
    for(const auto pair: invalidHits)
    {
        const Eigen::Vector3f &v = pair.first;
        const Eigen::Vector3f &d = pair.second;
        Eigen::Vector3f p = v + d * 15.0;
        Eigen::Vector3f q = v - d * 15.0;
        outFile << "v " << v.x() << " " << v.y() << " " << v.z() << std::endl;
        outFile << "v " << q.x() << " " << q.y() << " " << q.z() << std::endl;
        outFile << "v " << p.x() << " " << p.y() << " " << p.z() << std::endl;
        outFile << "l " << i * 3 + 1 << " " << i * 3 + 2 << std::endl;
        outFile << "l " << i * 3 + 1 << " " << i * 3 + 3 << std::endl;
        
        i++;
    }
}

std::vector<TetFace> getAllHittingFaces(const ComponentsInfo &compInfo,
                                        const std::vector<int> &adjComps,
                                        const std::vector<TetFace> &slicingFaces,
                                        const int compID)

{
    std::set<TetFace> slicingFacesQuery(slicingFaces.begin(), slicingFaces.end());

    std::vector<int> allComps = adjComps;
    allComps.push_back(compID);

    std::vector<TetFace> hittingFaces;
    for(int c: allComps)
    {
        const std::vector<TetFace> &sliceFaces = compInfo.compInterfaceFaces.at(c);
        const std::vector<int> &facesAdjComp   = compInfo.compInterfaceFacesAdjComp.at(c);

        for(int f = 0; f < sliceFaces.size(); ++f)
        {
            const TetFace &face = sliceFaces.at(f);
            const int adjComp = facesAdjComp.at(f);

            if(adjComp == compID)
                continue;

            if(slicingFacesQuery.find(face) == slicingFacesQuery.end())
                hittingFaces.push_back(face);
        }
    }

    return hittingFaces;
}

std::unordered_map<int, double>
maxDisplacementForSlicingVerts(const Eigen::MatrixXd &V,
                               const Eigen::MatrixXi &T,
                               const std::vector<TetFace> &slicingFaces,
                               const std::vector<int> &adjComps,
                               const std::unordered_map<int, Eigen::Vector3d> &vertsDispDir,
                               const ComponentsInfo &compInfo,
                               const int compID)
{
    const std::vector<TetFace> &sliceFaces = compInfo.compInterfaceFaces.at(compID);

    // Define the list of all vertices that need to be tests (interface vertices that cannot
    // on the slicing boundary)
    std::unordered_set<int> allOriginVerts;
    for(const auto &face : slicingFaces)
    {
        std::array<int, 3> faceVIDs;
        tetFaceVIDs(T, face, faceVIDs);

        for(int vid : faceVIDs)
        {
            if(compInfo.sideVIDs.count(vid) > 0)
                continue;

            allOriginVerts.insert(vid);
        }
    }

    std::vector<TetFace> hittingFaces = getAllHittingFaces(compInfo, adjComps, slicingFaces, compID);

    Eigen::MatrixXd FV;
    Eigen::MatrixXi FT;
    extractSurfaceFromFilteredFaces(V, T, hittingFaces, FV, FT);

    /*if(reg::RegistrationData::ExportDebugData())
    {
        exportAllTestedVertices(V, allOriginVerts, compID);
        exportAllHittingFaces(V, T, hittingFaces, compID);
        exportHittingMesh(FV, FT, compID);
    }*/

    igl::embree::EmbreeIntersector intersector;
    intersector.init(FV.cast<float>(),
                     FT.cast<int>());

    // Debugging only
    std::unordered_map<int, std::pair<Eigen::Vector3f, Eigen::Vector3f>> hitPoints;
    std::vector<std::pair<Eigen::Vector3f, Eigen::Vector3f>> invalidHits;
    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> posRays;
    std::vector<std::pair<Eigen::Vector3d, Eigen::Vector3d>> negRays;

    std::unordered_map<int, double> vertMaxDists;
    for(int origVID : allOriginVerts)
    {
        const Eigen::Vector3f &v = V.row(origVID).cast<float>();

        auto query = vertsDispDir.find(origVID);
        if(query == vertsDispDir.end())
            throw std::runtime_error(std::string("Error while computing the maximum displacement ") +
                                                 "of a slicing vertex. Invalid displacement direction.");

        const Eigen::Vector3f &dir = -query->second.cast<float>();

        igl::Hit hitPositive;
        bool hitPositiveRes = intersector.intersectBeam(v, dir, hitPositive);

        igl::Hit hitNegative;
        bool hitNegativeRes = intersector.intersectBeam(v, -dir, hitNegative);

        posRays.push_back({v.cast<double>(),  dir.cast<double>()});
        negRays.push_back({v.cast<double>(), -dir.cast<double>()});

        if(!hitPositiveRes || !hitNegativeRes)
        {
            invalidHits.push_back({v, dir});
            printf("[WARNING] Could not compute the maximum distance of a vertex (wave deformation).\n");

            //throw std::runtime_error("Could not compute the maximum distance of a vertex (wave deformation).");
        }

        bool invalidPositiveHit = hitPositive.t < 1e-5;
        bool invalidNegativeHit = hitNegative.t < 1e-5;

        // TODO: this is tjust a tmeporary fix to ignore isolated faces on the maxplank interface
        Eigen::Vector3f hitPositivePoint = v + dir * hitPositive.t;
        Eigen::Vector3f hitNegativePoint = v - dir * hitNegative.t;

        double minDist = -DBL_MAX;

        if(!invalidPositiveHit)
            minDist = (v - hitPositivePoint).norm();
        if(!invalidNegativeHit)
            minDist = std::min((double) (v - hitNegativePoint).norm(), minDist);

        vertMaxDists.insert({origVID, minDist});

        if(reg::RegistrationData::ExportDebugData())
            hitPoints.insert({origVID, {hitPositivePoint, hitNegativePoint}});
    }

    /*if(reg::RegistrationData::ExportDebugData())
    {
        exportHitPoints(V, hitPoints, compID);
        exportInvalidHits(invalidHits, compID);
        exportAllRays(posRays, negRays, compID);
    }*/

    return vertMaxDists;
}
