#include "deformation.h"
#include "debug_utils/saveOBJ.h" 
#include <registration/utils/filesystem_utils.h>
#include <chrono>


struct AccessibilityTestInfo
{
	double thickness;
	double ray_offset_high_accuracy;
	double ray_offset_low_accuracy;;
	double degree_epsilon;
	double area_tolerance;
	double n_samples_per_area_unit;
};


std::vector<AccessibilityType> checkTrianglesAccessibility(
	const Eigen::MatrixXd & V,
	const Eigen::MatrixXi & F,
	const Eigen::Vector3d & slice_dir,
	const AccessibilityTestInfo &testInfo,
	const bool useHighAccuracy,
	const int iteration)
{
	std::unordered_map<ACCESSIBLE, AccessibilityType> mapToAccessibilityType = {
		{POSITIVE, AccessibilityType::POSITIVE_DIR},
		{NEGATIVE, AccessibilityType::NEGATIVE_DIR},
		{BOTH    , AccessibilityType::BOTH_DIRS},
		{NEITHER , AccessibilityType::NEITHER},
	};

	Eigen::MatrixXd tV = const_cast<Eigen::MatrixXd&>(V);
	Eigen::MatrixXi tF = const_cast<Eigen::MatrixXi&>(F);
	Eigen::Vector3d tDir = const_cast<Eigen::Vector3d&>(slice_dir);

  const double ray_offset = useHighAccuracy ? testInfo.ray_offset_high_accuracy
                                            : testInfo.ray_offset_low_accuracy;

	std::vector<ACCESSIBLE> F_accessibility;
	occlusion_test(
		tDir, tV, tF,
		testInfo.thickness, 
		ray_offset,
		testInfo.degree_epsilon, 
		testInfo.area_tolerance,
		testInfo.n_samples_per_area_unit,
		F_accessibility);

	std::vector<AccessibilityType> outAccessibility(F_accessibility.size());
#pragma omp parallel for
	for (int i = 0; i < F.rows(); ++i)
		outAccessibility.at(i) = mapToAccessibilityType[F_accessibility.at(i)];

	return outAccessibility;
}


void deform(
	const Eigen::Vector3d & slice_dir,
	const Eigen::MatrixXd & V,
	const Eigen::MatrixXi & F,
	const std::vector<bool> & is_cutting_face,
	const double thickness,
	const double ray_offset_high_accuracy,
	const double ray_offset_low_accuracy,
	const double degree_epsilon,
	const double area_tolerance,
	const double n_samples_per_area_unit,
	const std::string outFolder,
	const std::string modelName)
{
	std::cout << "Starting Deformation\n";
	auto begin = std::chrono::high_resolution_clock::now();	

	// vertex-vertex adjacency list
	// i-th row contains the adjacent vertices of i-th vertex
	std::vector<std::vector<int>> adjV2V;
	igl::adjacency_list(F, adjV2V);

	// vertex-trianlge adjacency list
	//    - i-th row contains the adjacent triangles of i-th vertex
	// only use VFA
	std::vector<std::vector<int>> adjV2F;
	std::vector<std::vector<int>> adjV2Fi;
	igl::vertex_triangle_adjacency(V, F, adjV2F, adjV2Fi);

	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi adjF2F;
	Eigen::MatrixXi adjF2Fi;
	igl::triangle_triangle_adjacency(F, adjF2F, adjF2Fi);


	std::unordered_set<int> fixed_vertices;
	for (int t = 0; t < F.rows(); t++)
	{
		if (is_cutting_face.at(t))
		{
			for (int i = 0; i < 3; i++)
			{
				fixed_vertices.insert(F(t, 0));
				fixed_vertices.insert(F(t, 1));
				fixed_vertices.insert(F(t, 2));
			}
		}
	}

	// Call the deformation function
	std::string sliceOutFolder = fs_utils::joinPath(outFolder, modelName);
	fs_utils::createFolder(sliceOutFolder);

	std::string tempFolder = fs_utils::joinPath(sliceOutFolder, "debugging");
	fs_utils::createFolder(tempFolder);
	
	AccessibilityTestInfo testInfo;
	testInfo.thickness = thickness;
	testInfo.ray_offset_high_accuracy = ray_offset_high_accuracy;
	testInfo.ray_offset_low_accuracy  = ray_offset_low_accuracy;
	testInfo.degree_epsilon = degree_epsilon;
	testInfo.area_tolerance = area_tolerance;
	testInfo.n_samples_per_area_unit = n_samples_per_area_unit;


	auto accessibilityAssessment = [&testInfo](const Eigen::MatrixXd &V,
	                    										   const Eigen::MatrixXi &F,
	                    										   const Eigen::Vector3d &dir,
																   const bool useHighAccuracy,
	                    										   const int iteration) -> std::vector<AccessibilityType>
	{
		return checkTrianglesAccessibility(V, F, dir, testInfo, useHighAccuracy, iteration);
	};

	// Deform
	

	Eigen::MatrixXd newV = forceMileability(
		V, F,
		adjV2V, adjV2F, adjF2F,
		fixed_vertices,
		accessibilityAssessment,
		slice_dir,
		50,
		sliceOutFolder.c_str(),
		modelName.c_str(),
		tempFolder.c_str());

	auto end = std::chrono::high_resolution_clock::now();
	std::cout << "Deformation: " << std::chrono::duration_cast<std::chrono::milliseconds>(end - begin).count() << " ms" << std::endl;

	std::string finalFN = fs_utils::joinPath(outFolder, modelName + ".obj");

	std::vector<OBJMaterial> materials;
	materials.emplace_back(1.0, 0.0, 0.0);
	materials.emplace_back(1.0, 1.0, 0.0);

	std::vector<int> facesToMat(F.rows());
	for (int i = 0; i < F.rows(); ++i)
		facesToMat.at(i) = is_cutting_face.at(i) ? 0 : 1;
	
	saveOBJ(finalFN.c_str(), newV, F, materials, facesToMat);
}