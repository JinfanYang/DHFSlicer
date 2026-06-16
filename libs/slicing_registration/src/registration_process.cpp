#include "registration_process.h"
#include "common_types.h"
#include "remesh_slices.h"
#include "tet_face_normal.h"
#include "tet_face_centroid.h"
#include "tet_barycenter.h"
#include "components_info.h"
#include "mesh_from_filtered_faces.h"
#include "slicing_registration.h"
#include "deformation_patches.h"
#include "vertex_tet_adjacency.h"
#include "post_process_remesh.h"
#include "io/readMSH.h"

#include "io/saveVTK.h"
#include "io/saveOBJ.h"
#include "utils/filesystem_utils.h"

#include <igl/readOBJ.h>
#include <igl/barycenter.h>
#include <igl/Hit.h>
#include <igl/embree/EmbreeIntersector.h>
#include <igl/tet_tet_adjacency.h>

#include <unordered_set>
#include <vector>
#include <random>
#include <chrono>

// This is just a temporary hack to fix final slice orientation.
// it can be removed in the future.
#define USE_VCG_ORIENTATION_FIX
#if defined(USE_VCG_ORIENTATION_FIX)
#include <vcg/complex/complex.h>
#include <vcg/complex/algorithms/update/topology.h>
#include <vcg/complex/algorithms/update/normal.h>
#include <vcg/complex/algorithms/bitquad_creation.h>
#include <vcg/complex/algorithms/update/flag.h>
#include <vcg/complex/algorithms/clean.h>
#include <wrap/io_trimesh/import_obj.h>
#include <wrap/io_trimesh/export_obj.h>

class VCGEdge;    // dummy prototype never used
class VCGFace;
class VCGVertex;

struct VCGUsedTypes : public vcg::UsedTypes<vcg::Use<VCGVertex>::AsVertexType,
  vcg::Use<VCGFace>::AsFaceType> {};

class VCGVertex : public vcg::Vertex<VCGUsedTypes, vcg::vertex::Coord3f, vcg::vertex::Normal3f, vcg::vertex::BitFlags> {};
class VCGFace : public vcg::Face<VCGUsedTypes, vcg::face::InfoOcf, vcg::face::FFAdjOcf, vcg::face::VertexRef, vcg::face::BitFlags> {};
class VCGMesh : public vcg::tri::TriMesh<std::vector<VCGVertex>, vcg::face::vector_ocf<VCGFace> > {};

// TODO: this is just a temporary solution
void fixMeshOrientation(const std::string &fn,
                        Eigen::MatrixXd &FV,
                        Eigen::MatrixXi &FT)
{
  io::saveOBJ(fn.c_str(), FV, FT);

  int loadmask;
  VCGMesh mesh;
  if (vcg::tri::io::ImporterOBJ<VCGMesh>::Open(mesh, fn.c_str(), loadmask) != 0)
    throw std::runtime_error("Error while fixing slicing orientation: " + fn);

  mesh.face.EnableFFAdjacency();
  vcg::tri::UpdateTopology<VCGMesh>::FaceFace(mesh);
  vcg::tri::UpdateFlags<VCGMesh>::FaceBorderFromFF(mesh);
  vcg::tri::UpdateNormal<VCGMesh>::PerVertexNormalized(mesh);

  bool oriented;
  bool orientable;
  vcg::tri::Clean<VCGMesh>::OrientCoherentlyMesh(mesh, oriented, orientable);
  vcg::tri::Clean<VCGMesh>::FlipNormalOutside(mesh);

  if (vcg::tri::io::ExporterOBJ<VCGMesh>::Save(mesh, fn.c_str(), loadmask) != 0)
    throw std::runtime_error("Error while fixing slicing orientation: " + fn);

  igl::readOBJ(fn.c_str(), FV, FT);
}
#endif

void exportLabeledMesh(const Eigen::MatrixXd &tetV,
                       const Eigen::MatrixXi &tetT,
                       const std::vector<int> &labels,
                       const std::string &fn)
{
    std::vector<io::VTKProperty> props;
    
    std::vector<double> labelsD(labels.begin(), labels.end());
    props.emplace_back("Labels", 1, labelsD);
    
    io::saveVTK(fn.c_str(), tetV, tetT, props);
}

void exportInitialSlices(const reg::RemeshingData &remeshingData,
                         const Eigen::MatrixXd &tetV,
                         const Eigen::MatrixXi &tetT,
                         const ComponentsInfo  &compsInfo)
{
    for(int c = 0; c < compsInfo.numComponents; ++c)
    {
        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(tetV, tetT, 
                                        compsInfo.compInterfaceFaces.at(c),
                                        FV, FT);

        std::string fn = fs_utils::joinPath(remeshingData.outFolder, "intial_component_" + STR(c) + ".obj");
        io::saveOBJ(fn.c_str(), FV, FT);
    }
}

void exportDeformationPatches(const Eigen::MatrixXd &tetV,
                              const Eigen::MatrixXi &tetT,
                              const std::vector<CompDeformationPatches> &allCompPatches,
                              const std::string &outFolder)
{
    const int numComps = (int) allCompPatches.size();
    
    for(int c = 0; c < numComps; ++c)
    {
        const auto &compPatches = allCompPatches.at(c);
        for(int p = 0; p < compPatches.patches.size(); ++p)
        {
            const auto &faces = compPatches.patches.at(p);
            const int patchAdjComp = compPatches.patchAdjComp.at(p);

            Eigen::MatrixXd FV;
            Eigen::MatrixXi FT;
            extractSurfaceFromFilteredFaces(tetV, tetT, faces, FV, FT);

            std::string fn = fs_utils::joinPath(outFolder, "deform_patch_slice_" + STR(c) + "_adj_to_" + STR(patchAdjComp) + ".obj");
            fn = fs_utils::getUniqueFilename(fn);
            io::saveOBJ(fn.c_str(), FV, FT);
        }
    }
}

// TODO: move it to a separate file
std::vector<int> labelTetMesh(const Eigen::MatrixXd &tetV,
                              const Eigen::MatrixXi &tetT,
                              const Eigen::MatrixXi &adjT2T,
                              const std::vector<Eigen::MatrixXd> &slicesV,
                              const std::vector<Eigen::MatrixXi> &slicesF)
{
    const int numSlices = (int) slicesV.size();

    std::vector<igl::embree::EmbreeIntersector> sliceIntersectors(numSlices);
    for(int i = 0; i < numSlices; ++i)
          sliceIntersectors.at(i).init(slicesV.at(i).cast<float>(),
                                       slicesF.at(i).cast<int>());

    const int numTets = (int) tetT.rows();
    std::vector<int> labels(numTets, -1);

    Eigen::MatrixXd origins;
    igl::barycenter(tetV, tetT, origins);

    Eigen::Vector3f dirs[2] = {Eigen::Vector3f::Random(), Eigen::Vector3f::Random()};
    dirs[0].normalize();
    dirs[1].normalize();

//#pragma omp parallel for
    for(int t = 0; t < numTets; ++t)
    {
        const Eigen::Vector3f bc = origins.row(t).cast<float>();

        std::vector<igl::Hit> hits;
        for(int s = 0; s < numSlices; ++s)
        {
            hits.clear();
            int numRays;
            sliceIntersectors.at(s).intersectRay(bc, dirs[0], hits, numRays);

            // Counting the number of valid hits
            int numValidHits = 0;
            double lastT = -DBL_MAX;
            for(int h = 0; h < hits.size(); ++h)
            {
                const double t = hits.at(h).t;
                if((t - lastT) > 1e-4) // TODO: improve tolerance
                    numValidHits++;

                lastT = hits.at(h).t;
            }

            if(numValidHits % 2 != 0)
            {
                labels.at(t) = s;
                break;
            }
            else
            {
                hits.clear();
                int numRays;
                sliceIntersectors.at(s).intersectRay(bc, dirs[1], hits, numRays);

                // Counting the number of valid hits
                int numValidHits = 0;
                double lastT = -DBL_MAX;
                for(int i = 0; i < hits.size(); ++i)
                {
                    const double t = hits.at(i).t;
                    if((t - lastT) > 1e-4) // TODO: improve tolerance
                        numValidHits++;

                    lastT = hits.at(i).t;
                }

                if(numValidHits % 2 != 0)
                {
                    labels.at(t) = s;
                    break;
                }
            }
        }
    }
    
    // Remove islands
    std::unordered_map<int, int> adjLabels;
    using PairType = decltype(adjLabels)::value_type;
    auto removeIslands = [&numTets, &labels, &adjT2T, &adjLabels]() -> int
    {
        int numFixed = 0;
        for(int t = 0; t < numTets; ++t)
        {
            const int label = labels.at(t);

            adjLabels.clear();
            for(int j = 0; j < 4; ++j)
            {
                const int adjT = adjT2T(t, j);
                if(adjT < 0)
                    continue;

                const int adjLabel = labels.at(adjT);
                if(adjLabels.find(adjLabel) == adjLabels.end())
                    adjLabels.insert({adjLabel, 1});
                else
                    adjLabels[adjLabel]++;
            }

            auto maxElem = std::max_element(adjLabels.begin(), adjLabels.end(), [](const PairType &p1, const PairType &p2)
            {
                return p1.second < p2.second;
            });

            if(maxElem->second >= 3 && maxElem->first != label)
            {
                printf("    relabing tet %d... %d -> %d\n", t, label, *adjLabels.begin());
                labels.at(t) = maxElem->first;
                numFixed++;
            }
        }

        return numFixed;
    };

    do
    {
        int numFixed = removeIslands();
        printf("Removing Islands: %d elements\n", numFixed);
        if(numFixed == 0)
            break;
    } while(true);

    return labels;
}

bool computeTetrahedralMesh(const reg::SlicesInfo &slices,
                            const reg::RemeshingData &remeshingData,
                            Eigen::MatrixXd &tetV,
                            Eigen::MatrixXi &tetT,
                            std::vector<int> &labels)
{
    const std::string inputFN = fs_utils::joinPath(remeshingData.tempFolder, slices.modelName) + ".off";
    const std::string tetMeshFN = inputFN + "_.msh";

    const bool reuseTetMesh = fs_utils::fileExists(tetMeshFN);

    if (!reuseTetMesh && !remeshingData.labelingOnly)
    {
        remeshSlices(slices,
                     remeshingData,
                     inputFN,
                     tetMeshFN,
                     tetV, tetT);
    }
    else
    {
        printf("[INFO] Loading pre-existing tetmesh: %s\n", tetMeshFN.c_str());
        if(!io::readMSH(tetMeshFN, tetV, tetT))
            throw std::runtime_error("Could not load pre-existing tetmesh: " + tetMeshFN);
    }

    Eigen::MatrixXi TT;
    Eigen::MatrixXi TTi;
    igl::tet_tet_adjacency(tetT, TT, TTi);

    labels = labelTetMesh(tetV, tetT, TT, slices.slicesV, slices.slicesT);

    if(remeshingData.exportLabeledMesh || remeshingData.labelingOnly)
    {
        //std::string fn = fs_utils::joinPath(remeshingData.tempFolder, slices.modelName + "_labeled.vtk");
        //exportLabeledMesh(tetV, tetT, labels, fn);

        //printf("Labeled mesh exported to: %s\n", fn.c_str());

        if(remeshingData.labelingOnly)
            exit(0);
    }

    return true;
}

void exportTempSlices(const Eigen::MatrixXd &V,
                      const Eigen::MatrixXi &T,
                      const Eigen::MatrixXi &TT,
                      const ComponentsInfo  &compsInfo,
                      const std::vector<int> &labels,
                      const std::vector<std::string> &slicesName,
                      const std::string &outFolder,
                      const std::string &suffix,
                      bool useRealNames=false)
{
    for(int c = 0; c < compsInfo.numComponents; ++c)
    {
        const auto &faces = compsInfo.compInterfaceFaces.at(c);

        std::vector<bool> flipOrientation(compsInfo.compInterfaceFaces.at(c).size(), false);
        for(int f = 0; f < faces.size(); ++f)
        {
            auto &face = faces.at(f);

            const Eigen::Vector3d n = tetFaceNormal(V, T, face);
            const Eigen::Vector3d c = tetFaceCentroid(V, T, face);
            const Eigen::Vector3d b = tetBarycenter(V, T, face.tetID);

            const Eigen::Vector3d vec = (c - b).normalized();
            if(n.dot(vec) < 0.0)
                flipOrientation.at(f) = true;
        }

        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(V, T, compsInfo.compInterfaceFaces.at(c), flipOrientation, FV, FT);

        std::string name;
        if(useRealNames)
            name = slicesName.at(c);
        else
            name = "slice_" + STR(c);

        std::string fn = fs_utils::joinPath(outFolder, name + "_" + suffix + "_.obj");

        io::saveOBJ(fn.c_str(), FV, FT);
    }
}

void exportSlices(const Eigen::MatrixXd &V,
                  const Eigen::MatrixXi &T,
                  const Eigen::MatrixXi &TT,
                  const ComponentsInfo  &compsInfo,
                  const std::vector<int> &labels,
                  const std::vector<std::string> &slicesName,
                  const std::string &outFolder,
                  const std::string &suffix,
                  bool useRealNames=false)
{
    std::default_random_engine generator;
    std::uniform_real_distribution<double> distribution(0.0, 1.0);

    const Eigen::Vector3d slicingFaceColor(0.7, 0.7, 0.7);

    for(int c = 0; c < compsInfo.numComponents; ++c)
    {
        const auto &faces = compsInfo.compInterfaceFaces.at(c);

        std::vector<bool> flipOrientation(compsInfo.compInterfaceFaces.at(c).size(), false);
        for(int f = 0; f < faces.size(); ++f)
        {
            auto &face = faces.at(f);

            const Eigen::Vector3d n = tetFaceNormal(V, T, face);
            const Eigen::Vector3d c = tetFaceCentroid(V, T, face);
            const Eigen::Vector3d b = tetBarycenter(V, T, face.tetID);

            const Eigen::Vector3d vec = (c - b).normalized();
            if(n.dot(vec) < 0.0)
                flipOrientation.at(f) = true;
        }

        std::vector<bool> isSlicingFace(faces.size());
        for(int f = 0; f < faces.size(); ++f)
        {
            auto &face = faces.at(f);
            const int adjT = TT(face.tetID, face.faceID);
            const int adjLabel = adjT >= 0 ? labels.at(adjT) : -1;

            isSlicingFace.at(f) = adjLabel >= 0;
        }

        Eigen::MatrixXd FV;
        Eigen::MatrixXi FT;
        extractSurfaceFromFilteredFaces(V, T, compsInfo.compInterfaceFaces.at(c), flipOrientation, FV, FT);

        std::string name;
        if(useRealNames)
            name = slicesName.at(c);
        else
            name = "slice_" + STR(c);

        std::string fn = fs_utils::joinPath(outFolder, name + "_" + suffix + "_.obj");

#if defined(USE_VCG_ORIENTATION_FIX)
//        fixMeshOrientation(fn, FV, FT);
#endif
        {
            Eigen::Vector3d slideColor(distribution(generator), distribution(generator), distribution(generator));

            std::vector<io::OBJMaterial> materials;
            materials.push_back(slicingFaceColor);
            materials.push_back(slideColor);

            std::vector<int> facesMaterialID(faces.size());
            for(int f = 0; f < faces.size(); ++f)
                facesMaterialID.at(f) = isSlicingFace.at(f) ? 0 : 1;

            io::saveOBJ(fn.c_str(), FV, FT, materials, facesMaterialID);
        }
    }
}

bool reg::performRegistration(const reg::SlicesInfo &slices,
                              const reg::RemeshingData &remeshingData,
                              const reg::RegistrationData &registrationData)
{
	Eigen::MatrixXd  tetV;
    Eigen::MatrixXi  tetT;
    std::vector<int> labels;
    computeTetrahedralMesh(slices, remeshingData, tetV, tetT, labels);

	std::cout << "Starting Registration\n";
	auto begin = std::chrono::high_resolution_clock::now();

    ComponentsInfo compsInfo = computeComponentsInfo(tetV, tetT, labels);
    //exportInitialSlices(remeshingData, tetV, tetT, compsInfo);

    Eigen::MatrixXi TT;
    Eigen::MatrixXi TTi;
    igl::tet_tet_adjacency(tetT, TT, TTi);

    std::vector<std::vector<int>> adjV2T;
    vertexTetAdjacency((int) tetV.rows(), tetT, adjV2T);

    std::vector<CompDeformationPatches> allCompsPatches;
    allCompsPatches = computeDeformationPatches(tetT, tetV, adjV2T,
                                                compsInfo, slices.slicesIterID,
                                                registrationData.ExportDebugData());

    //if(registrationData.ExportDebugData())
    //    exportTempSlices(tetV, tetT, TT, compsInfo, labels, slices.slicesName, registrationData.TempFolder(), "before_fix");

    printf("Fixing Vertices on interfaces... ");
    projectSlicingVerticesOntoPlanes(tetV, tetT, compsInfo, allCompsPatches, slices.slicesD, slices.slicesIterID);
    printf("done.\n");

   //if(registrationData.ExportDebugData())
   //     exportTempSlices(tetV, tetT, TT, compsInfo, labels, slices.slicesName, registrationData.TempFolder(), "after_fix");

    Eigen::MatrixXd wavedV;
    registerSlicingInterfaces(tetV, tetT,
                              labels,
                              slices,
                              compsInfo,
                              registrationData.safetyConeAngle,
                              registrationData.waveLength,
                              registrationData.smoothRegionMult,
                              wavedV);

	auto end = std::chrono::high_resolution_clock::now();
	std::cout << "Registration: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << " ms" << std::endl;

    exportSlices(wavedV, tetT, TT, compsInfo, labels, slices.slicesName, registrationData.outFolder, "waved", true);
    return true;
}