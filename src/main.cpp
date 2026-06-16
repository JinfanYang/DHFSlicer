#include <igl/avg_edge_length.h>
#include <igl/doublearea.h>
#include <igl/readOBJ.h>
#include <igl/writeOBJ.h>
#include <igl/readSTL.h>
#include <igl/copyleft/cgal/convex_hull.h>
#include <igl/volume.h>
#include <igl/readMESH.h>
#include <igl/triangle/triangulate.h>
#include <igl/triangle/cdt.h>
#include <igl/is_edge_manifold.h>
#include <igl/copyleft/cgal/convex_hull.h>
#include <igl/edge_topology.h>

#include <Eigen/Core>
#include <iostream>
#include <fstream>
#include <vector>
#include <queue>
#include <unordered_map>
#include <typeinfo>
#include <Windows.h>

#include "definition.h"
#include "helper.h"
#include "export.h"
#include "slicing.h"
#include "occlusion_test.h"
#include "labeling.h"
#include "packing.h"
#include "cutting.h"

#include "registration.h"
#include "deformation.h"

#include "simulation.h"
#include "voxelization.h"
#include "evaluate.h"
#include "gurobi_env.h"
#include "optimal_slicing.h"

#include <registration/utils/filesystem_utils.h>


#include "dhf_eric.h"

#include "sample_points.h"


bool print_debug_info = true;

// Flags
bool milling_sim = false;  // milling simulation

bool postprocess = false;  // post process after simulation of Autodesk

bool eval = false;  // evaluation of milled model and original model

bool pack = false;  // packing the sliced parts

bool decompose = false;  // decomposition

bool slicing = false;  // slicing
 
bool registration_enabled = false;  // registration

bool deformation = false;  // deformation

bool single_dir = false;  // ablation studies
int single_dir_idx = -1;
int single_dir_slice_count = -1;

bool naive_slicing = false;  // ablation studies
int naive_slicing_dir_idx = -1;

bool smarter_slicing = false;
int smarter_slicing_dir_idx = -1;

bool measure = false;

bool compute_angle = false;

bool is_normalized = true;

bool compose = false;
bool simple_compose = false;
bool remove_orthogonal = false;
bool remove_more = false;

bool check_area = false;

bool sampling_points = false;

bool is_bad_data = false;

bool get_rotation = false;

//AXIS slice_axis = X;


int N_DIRECTIONS = 51;
//int N_DIRECTIONS = 98;

int N_TRANSLATIONS = 6;

int N_SAMPLES = 0;  // # sample points for getting the closest points between original and milled models
int sample_per_face = 5;


// Packing
double CANVAS_LENGTH= 100000.0;
double CANVAS_WIDTH = 100000.0;

double spacing = 0.0;


double accuracy = 0.005;  // determine the voxel size when voxelizing the occluded part: voxel size = accuracy * bb_diagonal

double thickness = -1.0;  // thickness of each slice
 
double percentage = 0.1;  // determine the thickness of each slice when not specified: thickness = percentage * bb_diagonal

double thin_threshold = 0.01;  // multiply with bb_diagonal

double area_threshold_percentage = 0.00025;  // multiply with total surface area

//double model_size = 150.0;  // the maximum of the output model
double model_size = 2.0;  // the maximum of the output model

double small_block_percentage = 0.01;  // determine if the block is too small: block_diagonal < small_block_percentage * bb_diagonal


//const int MAX_LEVEL = 10;  // the level of trying different directions


std::string basedir;
std::string modelname;

Eigen::MatrixXd V_model;
Eigen::MatrixXi F_model;

double avg_f_area;
double avg_edge_len;

double angle_threshold = M_PI / 12.0;
double local_maxima_angle_threshold = 2.0 * angle_threshold;

double scale_factor = 1.0;

int flag = 0;


namespace registrationVars
{
	double wave_length        = 1.0 / 25.0;  // Percentage of the thickness
	double satefy_cone_angle  = 75.0;        // In degrees to make it easier to the users.
	double smooth_region_mult = 6.0;         // Smooth region size as a multiple of the wave length (model unit)
	bool   exportDebugData    = true;        // Export debugging files
};

namespace deformationVars
{
	const double ray_offset_high_accuracy_perc = 0.8; // Active set definition
	const double ray_offset_low_accuracy_perc  = 1.1; // Convergence criterion
};

int main(int argc, char *argv[])
{
	srand(NULL);

	unsigned long start_time = timeGetTime();

	try
	{
		// Initializing Gurobi environment
		GurobiEnv::GetEnv();
	}
	catch(const std::runtime_error &error)
	{
		printf("[ERROR]: %s\n", error.what());
		exit(1);
	}

	// Handle options
	for (int i = 1; i < argc; i++)
	{
		//if (strcmp(argv[i], "-direction") == 0 && (i + 1) < argc)
		//{
		//	switch (atoi(argv[i + 1]))
		//	{
		//	case 1: slice_axis = X; break;
		//	case 2: slice_axis = Y; break;
		//	case 3: slice_axis = Z; break;
		//	}
		//	i++;
		//}
		if (strcmp(argv[i], "-accuracy") == 0 && (i + 1) < argc)  // accuracy for voxelization: voxel size = accuracy * bb_diagonal
		{
			accuracy = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-thickness") == 0 && (i + 1) < argc) // absolute thickness for each slice
		{
			thickness = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-percentage") == 0 && (i + 1) < argc) // relative thickness for each slice - percentage * bb_diagonal
		{
			percentage = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-thin") == 0 && (i + 1) < argc)  // thin threshold 
		{
			thin_threshold = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-area_percentage") == 0 && (i + 1) < argc)
		{
			area_threshold_percentage = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-small_block") == 0 && (i + 1) < argc)
		{
			small_block_percentage = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-size") == 0 && (i + 1) < argc)
		{
			model_size = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-no_normalize") == 0)
		{
			is_normalized = false;
		}
		else if (strcmp(argv[i], "-decompose") == 0)
		{
			decompose = true;
		}
		else if (strcmp(argv[i], "-slicing") == 0)
		{
			slicing = true;
		}
		else if (strcmp(argv[i], "-registration") == 0)
		{
			registration_enabled = true;
		}
		else if (strcmp(argv[i], "-deform") == 0)
		{
			deformation = true;
		}
		else if (strcmp(argv[i], "-packing") == 0)
		{
			pack = true;
		}
		else if (strcmp(argv[i], "-length") == 0 && (i + 1) < argc)
		{
			CANVAS_LENGTH = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-width") == 0 && (i + 1) < argc)
		{
			CANVAS_WIDTH = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-spacing") == 0 && (i + 1) < argc)
		{
			spacing = atof(argv[i + 1]);
			i++;
		}
		//else if (strcmp(argv[i], "-measure") == 0 && (i + 1) < argc)
		//{
		//	measure = true;
		//	flag = atoi(argv[i + 1]);
		//	i++;
		//}
		else if (strcmp(argv[i], "-measure") == 0)
		{
			measure = true;
		}
		else if (strcmp(argv[i], "-angle") == 0)
		{
			compute_angle = true;
		}
		else if (strcmp(argv[i], "-single_dir") == 0 && (i + 2) < argc)
		{
			single_dir = true;
			single_dir_idx = atoi(argv[i + 1]);
			single_dir_slice_count = atoi(argv[i + 2]);
			i += 2;
		}
		else if (strcmp(argv[i], "-naive_slicing") == 0 && (i + 1) < argc)
		{
			naive_slicing = true;
			naive_slicing_dir_idx = atoi(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-smarter_slicing") == 0 && (i + 1) < argc)
		{
			smarter_slicing = true;
			smarter_slicing_dir_idx = atoi(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-wave_len") == 0 && (i + 1) < argc && (i + 1) < argc)
		{
			registrationVars::wave_length = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-cone_angle") == 0 && (i + 1) < argc && (i + 1) < argc)
		{
			registrationVars::satefy_cone_angle = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-smooth_region") == 0 && (i + 1) < argc && (i + 1) < argc)
		{
			registrationVars::smooth_region_mult = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-disable_reg_debug") == 0)
		{
			registrationVars::exportDebugData = false;
		}
		else if (strcmp(argv[i], "-disable_debug") == 0)
		{
			print_debug_info = false;
		}
		else if (strcmp(argv[i], "-scale_factor") == 0)
		{
			scale_factor = atof(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-n_dir") == 0)
		{
			N_DIRECTIONS = atoi(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-n_sample") == 0)
		{
			sample_per_face = atoi(argv[i + 1]);
			i++;
		}
		else if (strcmp(argv[i], "-compose") == 0)
		{
			compose = true;
		}
		else if (strcmp(argv[i], "-simple_compose") == 0)
		{
			simple_compose = true;
		}
		else if (strcmp(argv[i], "-remove_orthogonal") == 0)
		{
			remove_orthogonal = true;
		}
		else if (strcmp(argv[i], "-remove_more") == 0)
		{
			remove_more = true;
		}
		else if (strcmp(argv[i], "-check_area") == 0)
		{
			check_area = true;
		}
		else if (strcmp(argv[i], "-sample_points") == 0)
		{
			sampling_points = true;
		}
		else if (strcmp(argv[i], "-bad_data") == 0)
		{
			is_bad_data = true;
		}
		else if (strcmp(argv[i], "-get_rotation") == 0)
		{
			get_rotation = true;
		}
		//else if (strcmp(argv[i], "-milling_sim") == 0) // simulate milling process by boolean operation
		//{
		//	milling_sim = true;
		//	slicing = false;
		//}
		//else if (strcmp(argv[i], "-postprocess") == 0) // post process for milled slices from Fusion
		//{
		//	postprocess = true;
		//	slicing = false;
		//}
		//else if (strcmp(argv[i], "-eval") == 0)  // evaluation of difference between milled and original model
		//{
		//	eval = true;
		//	slicing = false;
		//	if ((i + 1) < argc)
		//	{
		//		if (argv[i + 1][0] != '-')
		//		{
		//			n_samples = atoi(argv[i + 1]);
		//			i++;
		//		}
		//	}
		//}
	}


	FILE *f = fopen(argv[1], "r");
	if (f == NULL)
	{
		//std::cout << "Input file is missing!" << std::endl;
		exit(1);
	}
	else
	{
		fclose(f);


		// Create rotation files
		if (get_rotation)
		{
			// Read directions
			std::string dir_file(argv[1]);

			std::size_t idx = dir_file.find_last_of("_");
			std::string prefix = dir_file.substr(0, idx);
			printf("prefix %s\n", prefix.c_str());

			std::vector<int> selected_dirs_idx;
			std::vector<Eigen::Vector3d> selected_dirs;

			std::fstream f(dir_file);
			std::string line;
			while (std::getline(f, line))
			{
				std::stringstream s(line);
				std::string segment;
				std::vector<std::string> seglist;

				while (std::getline(s, segment, ' '))
				{
					seglist.push_back(segment);
				}

				std::string dir_str_raw = seglist.at(1);
				idx = dir_str_raw.find(":");
				std::string dir_str = dir_str_raw.substr(0, idx);
				int dir = std::stoi(dir_str);
				selected_dirs_idx.push_back(dir);

				Eigen::Vector3d selected_dir;
				for (int i = 2; i < seglist.size(); i++)
				{
					double value = std::stod(seglist.at(i));
					selected_dir[i - 2] = value;
				}

				selected_dirs.push_back(selected_dir);
			}


			// Get rotation matrix
			std::vector<Eigen::Matrix3d> selected_rotations;
			selected_rotations.resize(selected_dirs.size());

			for (int i = 0; i < selected_dirs.size(); i++)
			{
				Eigen::Vector3d dir = selected_dirs.at(i);
				Eigen::Vector3d z(0.0, 0.0, 1.0);

				Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

				double dot_product = dir.dot(z);
				if (dot_product != 1.0 && dot_product != -1.0)
				{
					Eigen::Vector3d u = dir.cross(z);
					u.normalize();
					double theta = acos(dir.dot(z));
					get_rotation_m(u, theta, rotation);
				}

				selected_rotations.at(i) = rotation;
			}

			std::string rotationfile = prefix + "_rotations.txt";
			FILE *rot_f = fopen(rotationfile.c_str(), "w");

			for (int i = 0; i < selected_dirs.size(); i++)
			{
				Eigen::Matrix3d rot = selected_rotations.at(i);
				fprintf(rot_f, "dir %d rotation:\n", selected_dirs_idx.at(i));
				fprintf(rot_f, "%f %f %f\n", rot(0, 0), rot(0, 1), rot(0, 2));
				fprintf(rot_f, "%f %f %f\n", rot(1, 0), rot(1, 1), rot(1, 2));
				fprintf(rot_f, "%f %f %f\n", rot(2, 0), rot(2, 1), rot(2, 2));
			}
			fclose(rot_f);

			return 0;
		}


		std::string file(argv[1]);
		std::string exetension;

		make_basefilename(file, basedir, modelname, exetension);

		if (exetension == "obj")
		{
			igl::readOBJ(file, V_model, F_model);
		}
		else if (exetension == "stl")
		{
			Eigen::MatrixXd N_model;
			igl::readSTL(file, V_model, F_model, N_model);
		}

		// Get bounding box
		Eigen::Vector3d model_bb_min = V_model.colwise().minCoeff();
		Eigen::Vector3d model_bb_max = V_model.colwise().maxCoeff();
		double model_bb_diagonal = (model_bb_max - model_bb_min).norm();

		//printf("\nInput file: %s\n\n", file.c_str());
		//printf("bb_min: (%f, %f, %f)\n", model_bb_min.x(), model_bb_min.y(), model_bb_min.z());
		//printf("bb_max: (%f, %f, %f)\n", model_bb_max.x(), model_bb_max.y(), model_bb_max.z());
		//printf("bb_diagonal: %f\n\n", model_bb_diagonal);

		//double x = model_bb_max.x() - model_bb_min.x();
		//double y = model_bb_max.y() - model_bb_min.y();
		//double area = x * y;
		//printf("%s: x: %f; y: %f; area: %f \n", modelname.c_str(), x, y, area);
		//exit(0);
		
		if (is_normalized)
		{
			// Translate the min corner of the model to (0, 0, 0)
			//	Scale the model to be inside cube [(0, 0, 0), (box_size, box_size, box_size)]
			//printf("Transforming model to be inside cube (0, 0, 0) - (%.2f, %.2f, %.2f)\n\n", model_size, model_size, model_size);
			//scale_factor = normalize_model(model_size, V_model, model_bb_min, model_bb_max, is_normalized);
			//printf("scale_factor: %f\n", scale_factor);


			printf("Transforming model to be inside cube (%.2f, %.2f, %.2f)\n\n", model_size, model_size, model_size);
			normalize_model_center(model_size, V_model, model_bb_min, model_bb_max);


			//Eigen::MatrixXd scaled_V = (1.0 / 75.0) * V_model;
			//Eigen::Vector3d bb_max = scaled_V.colwise().maxCoeff();
			//Eigen::Vector3d center = bb_max / 2.0;
			//Eigen::MatrixXd center_V = scaled_V.rowwise() - center.transpose();
			

			std::string normalized_model_file = basedir + "/" + modelname + "_normalized.obj";
			igl::writeOBJ(normalized_model_file, V_model, F_model);

			
			// Align with Eric's code
			//Eigen::MatrixXd aligned_V = V_model / 1.1;
			//
			//std::string normalized_model_file2 = basedir + "/" + modelname + "_normalized_scaled_down.obj";
			//igl::writeOBJ(normalized_model_file2, aligned_V, F_model);


			// current bounding box
			model_bb_min = V_model.colwise().minCoeff();
			model_bb_max = V_model.colwise().maxCoeff();
			model_bb_diagonal = (model_bb_max - model_bb_min).norm();
			printf("current bb_min: (%f, %f, %f)\n", model_bb_min.x(), model_bb_min.y(), model_bb_min.z());
			printf("current bb_max: (%f, %f, %f)\n", model_bb_max.x(), model_bb_max.y(), model_bb_max.z());
			printf("current bb_diagonal: %f\n\n", model_bb_diagonal);
		}


		//// Translate model bb_min corner to (0, 0, 0)
		//Eigen::MatrixXd new_V = V_model.rowwise() - model_bb_min.transpose();
		//// Scale model by 
		//V_model = scale_factor * new_V;

		//// current bounding box
		//model_bb_min = V_model.colwise().minCoeff();
		//model_bb_max = V_model.colwise().maxCoeff();
		//model_bb_diagonal = (model_bb_max - model_bb_min).norm();
		//printf("current bb_min: (%f, %f, %f)\n", model_bb_min.x(), model_bb_min.y(), model_bb_min.z());
		//printf("current bb_max: (%f, %f, %f)\n", model_bb_max.x(), model_bb_max.y(), model_bb_max.z());
		//printf("current bb_diagonal: %f\n\n", model_bb_diagonal);


		Eigen::VectorXd areas;
		igl::doublearea(V_model, F_model, areas);
		double total_surface_area = 0.0;
		for (int i = 0; i < areas.rows(); i++)
			total_surface_area += (0.5 * areas[i]);

		const double input_surface_area = total_surface_area;
		avg_f_area = input_surface_area / F_model.rows();
		printf("Input model total surface area: %f\n", input_surface_area);
		printf("Average face area: %f\n\n", avg_f_area);

		const double area_tolerance = area_threshold_percentage * input_surface_area;
		printf("Ignore area percentage (* total surface area): %.3f%%\n", area_threshold_percentage * 100.0);
		printf("Ignore area: %f\n\n", area_tolerance);

		/// NOT USED LATER
		const double area_epsilon = 0.0;
		//const double area_epsilon = avg_f_area / 50.0; // tolerance for determining intersection via projection
		//printf("Projected faces intersects with each other if the intersection area is bigger than: %f\n\n", area_epsilon);

		avg_edge_len = igl::avg_edge_length(V_model, F_model);
		printf("Average edge length: %f\n\n", avg_edge_len);

		// Sample points for face occlusion test
		if (N_SAMPLES == 0)
			N_SAMPLES = sample_per_face * F_model.rows();
		
		const double n_samples_per_area_unit = N_SAMPLES / input_surface_area;
		//printf("#samples per face: %d\n", sample_per_face);
		//printf("#sampled points: %d\n", N_SAMPLES);
		//printf("#samples per area unit: %f\n\n", n_samples_per_area_unit);


		/// ===========================================================================
		/// Uniformly sample directions
		/// and initailize the direction info objects
		std::vector<Eigen::Vector3d> slicing_dirs;
		
		sample_directions(N_DIRECTIONS, slicing_dirs);
		//sample_directions2(N_DIRECTIONS, slicing_dirs);

		
		/// Add 3 major axis
		Eigen::Vector3d x_axis(1.0, 0.0, 0.0);
		Eigen::Vector3d y_axis(0.0, 1.0, 0.0);
		//Eigen::Vector3d z_axis(0.0, 0.0, 1.0);  // included already [dir 49: (0, 0, -1)]
		slicing_dirs.push_back(x_axis);
		slicing_dirs.push_back(y_axis);
		//slicing_dirs.push_back(z_axis);

		N_DIRECTIONS = slicing_dirs.size();
		printf("Sample %d directions!\n\n", N_DIRECTIONS);
	
		/// ===========================================================================
		/// Set up 
		const double voxel_size = model_bb_diagonal * accuracy;
		printf("Accuracy: %.3f%%\n", accuracy * 100);
		printf("Voxel size (bb_diagonal * accuracy): %f\n\n", voxel_size);

		// Offset the ray out of surface a little
		const double ray_offset = voxel_size;
		printf("Ray offset: %f\n\n", ray_offset);
		
		// Thickness of the ray
		if (thickness == -1.0)
		{
			// Using the default percentage=0.1
			thickness = model_bb_diagonal * percentage;
			//printf("Percentage: %.2f%%\n", percentage * 100);
			//printf("Thickness (bb_diagonal * percentage): %f\n\n", thickness);
		}
		else
		{
			//printf("Thickness: %f\n\n", thickness);
		}

		/// NOT USED FOR ERIC'S PROJECT
		// Determine if some parts are too thin
		const double thin_epsilon = model_bb_diagonal * thin_threshold;
		//printf("Thin percentage: %.2f%%\n", thin_threshold * 100);
		//printf("Thin tolerance: %f\n\n", thin_epsilon);

		const double small_block_diagonal_threshold = small_block_percentage * model_bb_diagonal;
		//printf("Small block percentage: %.2f%%\n", small_block_percentage * 100);
		//printf("Small block diagonal threshold: %f\n\n", small_block_diagonal_threshold);


		/// NOT USED LATER
		const double degree_radian_epsilon = 0.0;
		//double degree_epsilon = 3.0;  // tolerance for determining if the ray is orthogonal to surface - 3 degrees
		//double degree_radian_epsilon = (3.0 * M_PI) / 180.0;
		//std::cout << "\nConsider ray is orthogonal to surface within: " << degree_epsilon << " degree" << std::endl;
		

		std::vector<int> selected_dirs;
		std::vector<Eigen::MatrixXd> selected_slice_Vs;
		std::vector<Eigen::MatrixXi> selected_slice_Fs;
		std::vector<std::vector<bool>> selected_slice_cutting_faces;
		std::vector<bool> selected_slice_need_deformation;
		
		
		//**********************************************************************
		
		/*
		// Rotate

		int dir_idx = 26;
		Eigen::Vector3d dir = slicing_dirs.at(dir_idx);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}

		Eigen::MatrixXd V_rotated = (rotation * V_model.transpose()).transpose();

		std::string rotatefile = basedir + "/" + modelname + "_dir_" + std::to_string(dir_idx) + "_aligned.obj";
		igl::writeOBJ(rotatefile, V_rotated, F_model);

		std::cout << dir << std::endl;
		std::cout << rotation << std::endl;
		
		return 0;
		*/

		/*
		// Get rotation matrix
		Eigen::Matrix3d rotation;

		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		Eigen::Vector3d dir = slicing_dirs.at(28);
		//Eigen::Vector3d dir(0.705680, -0.257713, 0.660000);
		//Eigen::Vector3d dir(-0.725243, -0.299370, 0.620000);
		//double dot_product = dir.dot(pole);
		double dot_product = pole.dot(dir);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			//Eigen::Vector3d u = dir.cross(pole);
			Eigen::Vector3d u = pole.cross(dir);
			u.normalize();
			//double theta = acos(dir.dot(pole));
			double theta = acos(pole.dot(dir));
			get_rotation_m(u, theta, rotation);
		}


		// Rotate the model
		Eigen::MatrixXd rotated_V = (rotation * V_model.transpose()).transpose();

		std::string output_file = "D:/research/DHF_magic/output_dhf_new_greedy/abc/00000065_767e4372b5f94a88a7a17d90_trimesh_006/065_new/00000065_767e4372b5f94a88a7a17d90_trimesh_006_level_2_dir_28_rotated.obj";
		igl::writeOBJ(output_file, rotated_V, F_model);


		return 0;
		*/
		
		//**********************************************************************



		/// ====================================================================
		/// Decompose model into double height-filed blocks
		/// ====================================================================
		if (decompose)
		{

			printf("\nStart decomposing ======================================\n\n");

			// Creating folders
			std::string block_folder = fs_utils::joinPath(basedir, "blocks_new_greedy_new3");
			std::string block_debug_folder = fs_utils::joinPath(basedir, "blocks_new_greedy_new3_debug");
			fs_utils::createFolder(block_folder);
			fs_utils::createFolder(block_debug_folder);

			std::vector<std::string> block_file_names;

			// Store the accessiblity of each face
			std::vector<ACCESSIBLE> F_accessibility;

			// Treat each connected components seperatly
			std::vector<Eigen::MatrixXd> components_V;
			std::vector<Eigen::MatrixXi> components_F;
			components_V.push_back(V_model);
			components_F.push_back(F_model);


			std::vector<std::vector<bool>> previous_cutting_faces;
			std::vector<bool> a_prev_cutting_faces(F_model.rows(), false);
			previous_cutting_faces.push_back(a_prev_cutting_faces);


			// Debug part of the models
			/*
			std::string input_file = "D:\\research\\slicingfab\\rebuttal_debug\\vaselion2\\59_vaseLion_0_1_left.obj";
			Eigen::MatrixXd V_part;
			Eigen::MatrixXi F_part;
			std::vector<bool> a_prev_cutting_faces;
			std::string mtu = "yellow";
			read_obj_file_with_mtu3(input_file, V_part, F_part, a_prev_cutting_faces, mtu);
			components_V.push_back(V_part);
			components_F.push_back(F_part);
			previous_cutting_faces.push_back(a_prev_cutting_faces);
			*/


			// Create stock geometry
			Eigen::MatrixXd V_stock;
			Eigen::MatrixXi F_stock;
			create_default_slice_geometry(V_stock, F_stock);
			



			//Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
			//Eigen::Vector3d slice_dir = slicing_dirs.at(14);
			//
			//Eigen::Vector3d pole(0.0, 0.0, 1.0);
			//// If the slicing dir is not parallel to pole
			//double dot_product = slice_dir.dot(pole);
			//if (dot_product != 1.0 && dot_product != -1.0)
			//{
			//	Eigen::Vector3d u = slice_dir.cross(pole);
			//	u.normalize();
			//	double theta = acos(slice_dir.dot(pole));
			//	get_rotation_m(u, theta, rotation);
			//}
			//
			//Eigen::MatrixXd new_arrow = V_model * rotation;
			//std::string outname = basedir + "/arrow_14.obj";
			//igl::writeOBJ(outname, new_arrow, F_model);
			//
			//
			//rotation = Eigen::Matrix3d::Identity();
			//slice_dir = slicing_dirs.at(26);
			//
			//// If the slicing dir is not parallel to pole
			//dot_product = slice_dir.dot(pole);
			//if (dot_product != 1.0 && dot_product != -1.0)
			//{
			//	Eigen::Vector3d u = slice_dir.cross(pole);
			//	u.normalize();
			//	double theta = acos(slice_dir.dot(pole));
			//	get_rotation_m(u, theta, rotation);
			//}
			//
			//new_arrow = V_model * rotation;
			//outname = basedir + "/arrow_26.obj";
			//igl::writeOBJ(outname, new_arrow, F_model);


			/// ===========================================================================
			/// Decomposition process

			int decompo_level = 0;

			while (components_V.size() > 0)
			{
				std::vector<Eigen::MatrixXd> new_components_V;
				std::vector<Eigen::MatrixXi> new_components_F;
				std::vector<std::vector<bool>> new_components_cutting_faces;

				int total_voxels = 0;

				for (int m_c_idx = 0; m_c_idx < components_V.size(); m_c_idx++)
				{
					//printf("Decomposition level: %d, Model component: %d ==============================> \n", decompo_level, m_c_idx);

					Eigen::MatrixXd V = components_V.at(m_c_idx);
					Eigen::MatrixXi F = components_F.at(m_c_idx);

					Eigen::VectorXi C;
					igl::facet_components(F, C);
					int n_components = C.maxCoeff() + 1;

					printf("#components: %d\n", n_components);

					Eigen::VectorXd F_areas;

					// Calculating area for termination
					double current_surface_area = 0.0;
					igl::doublearea(V, F, F_areas);
					
					std::vector<bool> & is_cutting_face = previous_cutting_faces.at(m_c_idx);

					//std::vector<bool> is_cutting_face;
					//int dir_idx;
					//std::string material = "yellow";
					//std::string file = modelname + ".obj";
					//read_obj_file_with_mtu2(file, basedir, dir_idx, V, F, is_cutting_face, material);
					

					for (int f = 0; f < F.rows(); f++)
					{
						if (!is_cutting_face.at(f))
							current_surface_area += (0.5 * F_areas[f]);
					}
					//printf("  Model component surface area: %f\n\n", current_surface_area);


					// Simple graph cut
					printf("Selecting directions ==============================> \n", decompo_level, m_c_idx);

					//decompoeDHF3(
					//	slicing_dirs,
					//	V, F, F_areas, 
					//	ray_offset, n_samples_per_area_unit, area_tolerance, 
					//	model_size,
					//	decompo_level, m_c_idx, 
					//	block_folder, block_debug_folder, modelname);

					unsigned long very_start_time = timeGetTime();

					greedy_selecting(
						slicing_dirs,
						V, F, F_areas,
						ray_offset, n_samples_per_area_unit, area_tolerance, model_size,
						block_folder, block_debug_folder, modelname);

					unsigned long very_end_time = timeGetTime();
					unsigned long deltaTicks = very_end_time - very_start_time;
					printf("\nTIME: %d\n", deltaTicks);

					return 0;


					/*
					double angle_diff = std::abs(70.0 - 90.0);  // 20 degree
					double angle_diff_radian = angle_diff / (180.0 / M_PI);
					double cost = 1.0;
					if (angle_diff <= 20.0)
					{
						cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
					}
					printf("angle diff: %f, angle diff radian: %f, cost: %f\n", angle_diff, angle_diff_radian, cost);

					angle_diff = std::abs(80.0 - 90.0);  // 10 degree
					angle_diff_radian = angle_diff / (180.0 / M_PI);
					cost = 1.0;
					if (angle_diff <= 20.0)
					{
						cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
					}
					printf("angle diff: %f, angle diff radian: %f, cost: %f\n", angle_diff, angle_diff_radian, cost);

					angle_diff = std::abs(50.0 - 90.0);  // 40 degree
					angle_diff_radian = angle_diff / (180.0 / M_PI);
					cost = 1.0;
					if (angle_diff <= 20.0)
					{
						cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
					}
					printf("angle diff: %f, angle diff radian: %f, cost: %f\n", angle_diff, angle_diff_radian, cost);

					angle_diff = std::abs(90.0 - 90.0);  // 0 degree
					angle_diff_radian = angle_diff / (180.0 / M_PI);
					cost = 1.0;
					if (angle_diff <= 20.0)
					{
						cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
					}
					printf("angle diff: %f, angle diff radian: %f, cost: %f\n", angle_diff, angle_diff_radian, cost);

					angle_diff = std::abs(85.0 - 90.0);  // 5 degree
					angle_diff_radian = angle_diff / (180.0 / M_PI);
					cost = 1.0;
					if (angle_diff <= 20.0)
					{
						cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
					}
					printf("angle diff: %f, angle diff radian: %f, cost: %f\n", angle_diff, angle_diff_radian, cost);
					*/


					printf("\n# directions: %d\n", N_DIRECTIONS);

					std::string sampled_points_obj_file = basedir + "/" + modelname + "_points_1M.obj";
					std::string sampled_points_idx_file = basedir + "/" + modelname + "_points_1M_idx.txt";

					double current_ray_offset = 0.1 * ray_offset;
					printf("\ncurrent ray offest: %f\n", current_ray_offset);
					
					//double range_threshold = 0.0001 * model_bb_diagonal;
					double range_threshold = avg_edge_len * 0.5;
					printf("\naverage edge length: %f\n", avg_edge_len);
					printf("bb diagonal: %f\n", model_bb_diagonal);
					printf("range threshold: %f (0.5 * avg_edge_len)\n\n", range_threshold);


					//unsigned long very_start_time = timeGetTime();

					greedy_selecting_by_points(
						slicing_dirs,
						V, F, F_areas,
						sampled_points_obj_file,
						sampled_points_idx_file,
						current_ray_offset, range_threshold,
						block_folder, block_debug_folder, modelname);

					//unsigned long very_end_time = timeGetTime();
					//unsigned long deltaTicks = very_end_time - very_start_time;
					//printf("\nTIME: %d\n", deltaTicks);

					return 0;


					// To prevent the small leftovers
					if (current_surface_area > input_surface_area * 0.0001)
					{
						/// ===========================================================================
						/// OCCLUSION TEST
						printf("  Occlusion test for entire model for all directions ----------->\n");

						// F_accessibility: #face x #directions
						Eigen::MatrixXi F_accessibility;
						Eigen::MatrixXd hit_pos_distance;
						Eigen::MatrixXd hit_neg_distance;

						double occlusion_test_thickness = thickness;
						printf("    Thickness used for occlusion test: %f\n", occlusion_test_thickness);

						occlusion_test_model(
							slicing_dirs, 
							V, F, F_areas,
							ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
							F_accessibility, hit_pos_distance, hit_neg_distance);						
						printf("  Finish occlusion test!\n\n");


						/* OUTPUT MODELS ALIGNED WITH DIRECTION*/
						//if (print_debug_info)
						//{
						//	std::cout << "\nOutputing models with accessibility..." << std::endl;
						//	for (int i = 0; i < slicing_dirs.size(); i++)
						//	{
						//		Eigen::VectorXi accessibility = F_accessibility.col(i);
						//
						//		std::string outname, outname_dir_pos, outname_dir_neg;
						//		Eigen::MatrixXd points_pos, points_neg;
						//		Eigen::MatrixXi edges_pos, edges_neg;
						//
						//		/*OUTPUT MODELS WITH ORIGINAL ORIENTATION */
						//		//outname = modelname + "_original_orientation";
						//		//simple_export_to_OBJ2(i, basedir, outname, V, F, accessibility);
						//		//
						//		//outname_dir_pos = basedir + "/" + modelname + "_original_orientation_" + std::to_string(i) + "_dir_pos.obj";
						//		//outname_dir_neg = basedir + "/" + modelname + "_original_orientation_" + std::to_string(i) + "_dir_neg.obj";
						//		//
						//		//points_pos.resize(F.rows() * 2, 3); points_neg.resize(F.rows() * 2, 3);
						//		//edges_pos.resize(F.rows(), 2); edges_neg.resize(F.rows(), 2);
						//		//for (int f = 0; f < F.rows(); f++)
						//		//{
						//		//	if (accessibility(f) == 2)
						//		//	{
						//		//		Eigen::Vector3d centroid;
						//		//		get_tri_centroid(f, V, F, centroid);
						//		//
						//		//		Eigen::Vector3d start_pos = centroid + ray_offset * N_faces.row(f).transpose();
						//		//
						//		//		Eigen::Vector3d pos_point = start_pos + hit_pos_distance(f, i) * slicing_dirs.at(i);
						//		//		Eigen::Vector3d neg_point = start_pos - hit_neg_distance(f, i) * slicing_dirs.at(i);
						//		//
						//		//		points_pos.row(2 * f) = start_pos;
						//		//		points_pos.row(2 * f + 1) = pos_point;
						//		//
						//		//		points_neg.row(2 * f) = start_pos;
						//		//		points_neg.row(2 * f + 1) = neg_point;
						//		//
						//		//		edges_pos.row(f) = Eigen::RowVector2i(2 * f, 2 * f + 1);
						//		//		edges_neg.row(f) = Eigen::RowVector2i(2 * f, 2 * f + 1);
						//		//	}
						//		//}
						//		//export_line(outname_dir_pos, points_pos, edges_pos);
						//		//export_line(outname_dir_neg, points_neg, edges_neg);
						//
						//
						//		// Rotate the model so that y-axis is the current direction
						//		Eigen::Vector3d direction = slicing_dirs.at(i);
						//		Eigen::Vector3d pole(0.0, -1.0, 0.0);
						//		Eigen::Vector3d u = pole.cross(direction);
						//		u.normalize();
						//		double theta = acos(pole.dot(direction));
						//
						//		Eigen::Matrix3d rot;
						//		if (direction == pole)
						//			rot = Eigen::Matrix3d::Identity();
						//		else if (direction == -pole)
						//		{
						//			rot = Eigen::Matrix3d::Identity();
						//			rot(1, 1) = -1.0;
						//			rot(2, 2) = -1.0;
						//		}
						//		else
						//			get_rotation_m(u, theta, rot);
						//
						//		// Rotate the slice 
						//		Eigen::MatrixXd rotated_V = V * rot;
						//
						//		// Move to origin
						//		Eigen::Vector3d slice_bb_min = rotated_V.colwise().minCoeff();
						//		rotated_V = rotated_V.rowwise() - Eigen::RowVector3d(0.0, slice_bb_min.y(), 0.0);
						//		outname = std::to_string(decompo_level) + "_" + modelname + "_" + std::to_string(m_c_idx);
						//		//simple_export_to_OBJ2(i, basedir, outname, rotated_V, F, accessibility);
						//
						//		//Eigen::MatrixXd N_faces;
						//		//igl::per_face_normals(rotated_V, F, N_faces);
						//		//
						//		//outname_dir_pos = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(i) + "_dir_pos.obj";
						//		//outname_dir_neg = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(i) + "_dir_neg.obj";
						//		//
						//		//points_pos.resize(F.rows() * 2, 3); points_neg.resize(F.rows() * 2, 3);
						//		//edges_pos.resize(F.rows(), 2); edges_neg.resize(F.rows(), 2);
						//		//
						//		//for (int f = 0; f < F.rows(); f++)
						//		//{
						//		//	//if (accessibility(f) == 2)
						//		//	//{
						//		//	Eigen::Vector3d centroid;
						//		//	get_tri_centroid(f, rotated_V, F, centroid);
						//		//
						//		//	Eigen::Vector3d start_pos = centroid + ray_offset * N_faces.row(f).transpose();
						//		//
						//		//	Eigen::Vector3d pos_point = start_pos + hit_pos_distance(f, i) * pole;
						//		//	Eigen::Vector3d neg_point = start_pos - hit_neg_distance(f, i) * pole;
						//		//
						//		//	points_pos.row(2 * f) = start_pos;
						//		//	points_pos.row(2 * f + 1) = pos_point;
						//		//
						//		//	points_neg.row(2 * f) = start_pos;
						//		//	points_neg.row(2 * f + 1) = neg_point;
						//		//
						//		//	edges_pos.row(f) = Eigen::RowVector2i(2 * f, 2 * f + 1);
						//		//	edges_neg.row(f) = Eigen::RowVector2i(2 * f, 2 * f + 1);
						//		//	//}
						//		//}
						//		//export_line(outname_dir_pos, points_pos, edges_pos);
						//		//export_line(outname_dir_neg, points_neg, edges_neg);
						//	}
						//}


						/// ===========================================================================
						/// FINDING HITTING POSITIONS
						printf("  Get hitting positions for all directions ----------->\n");
						std::vector<Eigen::Matrix3d> dir_rotations(slicing_dirs.size());
						std::vector<Eigen::Vector3d> dir_trans_nears(slicing_dirs.size());
						std::vector<Eigen::Vector3d> dir_trans_fars(slicing_dirs.size());
						std::vector<Eigen::Vector3d> dir_near_hit_pos(slicing_dirs.size());
						std::vector<Eigen::Vector3d> dir_far_hit_pos(slicing_dirs.size());

						bool is_part_tiny = false;
						std::vector<int> thin_directions;
						for (int d_i = 0; d_i < slicing_dirs.size(); d_i++)
						{
							Eigen::Vector3d dir = slicing_dirs.at(d_i);
							Eigen::VectorXi accessibility = F_accessibility.col(d_i);

							Eigen::Matrix3d rot;
							Eigen::Vector3d trans_near;
							Eigen::Vector3d trans_far;
							Eigen::Vector3d near_hit_pos;
							Eigen::Vector3d far_hit_pos;
							get_transformation(thickness, model_size, dir, V, F, V_stock, F_stock, rot, trans_near, trans_far, near_hit_pos, far_hit_pos);

							double distance = (far_hit_pos - near_hit_pos).dot(dir);
							if (std::abs(distance) < (0.1 * thickness))
							{
								is_part_tiny = true;
								thin_directions.push_back(d_i);
							}

							dir_rotations.at(d_i) = rot;
							dir_trans_nears.at(d_i) = trans_near;
							dir_trans_fars.at(d_i) = trans_far;
							dir_near_hit_pos.at(d_i) = near_hit_pos;
							dir_far_hit_pos.at(d_i) = far_hit_pos;
						}
						printf("  Finish getting hitting positions!\n\n");

						if (!is_part_tiny)
						{
							/// ===========================================================================
							/// COMPUTING COST PER DIRECTION BEFORE GROWING THIN REGIONS
							printf("  Compute cost per direction before growing thin regions ----------->\n");
							
							std::vector<std::pair<int, double>> ranked_dirs_cost;

							std::vector<std::vector<std::pair<double, double>>> dirs_blocked_interval;
							std::vector<std::vector<double>> dirs_blocked_interval_weighted_area;
							std::vector<std::vector<int>> dirs_blocked_interval_faces;

							std::vector<std::vector<std::pair<double, double>>> dirs_exposed_interval;
							std::vector<std::vector<double>> dirs_exposed_interval_weighted_area;
							std::vector<std::vector<int>> dirs_exposed_interval_faces;

							std::vector<std::vector<int>> dirs_dropped_blocked_faces;

							//std::vector<int> dirs_small_yellow_regions;
							//std::vector<int> dirs_small_grey_regions;

							bool is_rounding = false;

							std::vector<int> face_num_non_accessible_dirs;
							double avg_dir_count = get_num_dir_face(
								F_accessibility, 
								slicing_dirs, 
								face_num_non_accessible_dirs,
								V, F,
								block_debug_folder, modelname);


							// chosen direction is completely accessible from some directions
							std::string modelname_dir = modelname + "_dir";
							int chosen_dir = get_cost_dirs(
								V, F, F_areas, F_accessibility,
								slicing_dirs,
								thickness,
								area_tolerance,
								is_cutting_face,
								avg_dir_count,
								face_num_non_accessible_dirs,
								dir_near_hit_pos,
								dir_far_hit_pos,
								ranked_dirs_cost,
								dirs_blocked_interval,
								dirs_blocked_interval_weighted_area,
								dirs_blocked_interval_faces,
								dirs_exposed_interval,
								dirs_exposed_interval_weighted_area,
								dirs_exposed_interval_faces,
								dirs_dropped_blocked_faces,
								is_rounding,
								decompo_level, m_c_idx, 
								block_debug_folder, modelname_dir);
							printf("  Finish computing cost per dir before growing!\n\n");


							/// =============================================
							/// Compute cost per stripe
							///
							//std::vector<COST_INFO> ranked_dirs_stripes_cost;
							//
							//std::vector<std::vector<std::pair<double, double>>> dirs_blocked_stripes;
							//std::vector<std::vector<double>> dirs_blocked_stripes_weighted_area;
							//std::vector<std::vector<int>> dirs_blocked_stripes_faces;
							//
							//std::vector<std::vector<std::pair<double, double>>> dirs_exposed_stripes;
							//std::vector<std::vector<double>> dirs_exposed_stripes_weighted_area;
							//std::vector<std::vector<int>> dirs_exposed_stripes_faces;
							//
							//std::vector<std::vector<int>> dirs_dropped_blocked_faces_stripes;
							//
							//std::string modelname_stripes = modelname + "_stripes";
							//int chosen_dir_stripes = get_cost_stripes(
							//	V, F, F_areas, F_accessibility,
							//	slicing_dirs,
							//	thickness,
							//	area_tolerance,
							//	is_cutting_face,
							//	avg_dir_count,
							//	face_num_non_accessible_dirs,
							//	dir_near_hit_pos,
							//	dir_far_hit_pos,
							//	ranked_dirs_stripes_cost,
							//	dirs_blocked_stripes,
							//	dirs_blocked_stripes_weighted_area,
							//	dirs_blocked_stripes_faces,
							//	dirs_exposed_stripes,
							//	dirs_exposed_stripes_weighted_area,
							//	dirs_exposed_stripes_faces,
							//	dirs_dropped_blocked_faces_stripes,
							//	decompo_level, m_c_idx,
							//	block_debug_folder, modelname_stripes);
							//printf("  Finish computing cost per stripe before growing!\n\n");


							// If the part is not occluded, finish
							if (chosen_dir > -1)
							{
								// Export the block obj file
								std::string outname = std::to_string(decompo_level) + "_" +
													  modelname + "_" + 
													  std::to_string(m_c_idx) + "_" +
													  std::to_string(chosen_dir) + "_block.obj";

								block_file_names.push_back(outname);

								outname = block_folder + "/" + outname;
								std::string mtuname = modelname + "_block.mtl";
								std::string mtufile = basedir + "/" + mtuname;

								std::vector<int> colored_tris;
								for (int f = 0; f < is_cutting_face.size(); f++)
									if (is_cutting_face.at(f))
										colored_tris.push_back(f);

								export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);

								selected_dirs.push_back(chosen_dir);
								selected_slice_Vs.push_back(V);
								selected_slice_Fs.push_back(F);
								selected_slice_cutting_faces.push_back(is_cutting_face);
								selected_slice_need_deformation.push_back(false);
							}
							else if (chosen_dir == -1)
							{
								/// ===========================================================================
								/// Expand the yellow regions to avoid skinny slices

								/*
								bool is_grow_remainder = true;

								printf("  Compute cost per direction after growing thin regions ----------->\n");
								get_cost_dirs_grown(
									thin_epsilon, thickness, total_surface_area,
									V, F, F_areas, F_accessibility,
									slicing_dirs,
									is_cutting_face,
									avg_dir_count, face_num_non_accessible_dirs,
									dir_near_hit_pos,
									dir_far_hit_pos,
									ranked_dirs_cost,
									dirs_blocked_interval,
									dirs_blocked_interval_weighted_area,
									dirs_blocked_interval_faces,
									dirs_exposed_interval,
									dirs_exposed_interval_weighted_area,
									dirs_exposed_interval_faces,
									dirs_dropped_blocked_faces,
									is_grow_remainder,
									decompo_level, m_c_idx, 
									block_debug_folder, modelname_dir);
								printf("  Finish computing cost after growing!\n\n");
								*/


								/// =============================================
								/// Compute grown cost per stripe
								///
								//printf("  Compute cost per stripe per direction after growing thin regions ----------->\n");
								//get_cost_stripes_grown(
								//	thin_epsilon, thickness, total_surface_area,
								//	V, F, F_areas, F_accessibility,
								//	slicing_dirs,
								//	is_cutting_face,
								//	avg_dir_count, face_num_non_accessible_dirs,
								//	dir_near_hit_pos,
								//	dir_far_hit_pos,
								//	ranked_dirs_stripes_cost,
								//	dirs_blocked_stripes,
								//	dirs_blocked_stripes_weighted_area,
								//	dirs_blocked_stripes_faces,
								//	dirs_exposed_stripes,
								//	dirs_exposed_stripes_weighted_area,
								//	dirs_exposed_stripes_faces,
								//	dirs_dropped_blocked_faces_stripes,
								//	is_grow_remainder,
								//	decompo_level, m_c_idx,
								//	block_debug_folder, modelname_stripes);
								//printf("  Finish computing cost after growing!\n\n");



								std::vector<int> faces_inaccessible_all_directions;
								double all_blocked_area = get_overlapping_inaccessible_faces(
									decompo_level,
									V, F, F_areas, dirs_blocked_interval_faces,
									faces_inaccessible_all_directions,
									is_cutting_face,
									block_debug_folder, modelname);


								/// ===========================================================================
								/// LABELING
								printf("  Labeling ----------->\n");
								
								std::vector<int> slicing_dirs_gc_idx;
								std::vector<int> faces_labeled_dir;
								std::string outname_dir = modelname + "_GC_dir_" + std::to_string(decompo_level) + "_" + std::to_string(m_c_idx);
								labeling2(
									V, F, F_accessibility,
									slicing_dirs,
									is_cutting_face,
									ranked_dirs_cost,
									dirs_blocked_interval_faces,
									block_debug_folder, outname_dir,
									slicing_dirs_gc_idx,
									faces_labeled_dir);

								/// =============================================
								/// Labeling by cost per stripe
								///
								//std::vector<int> slicing_dirs_gc_idx_stripes;
								//std::vector<int> faces_labeled_stripe;
								//std::string outname_stripe = modelname + "_GC_stripe_" + std::to_string(decompo_level) + "_" + std::to_string(m_c_idx);
								//labeling3_stripes(
								//	V, F, F_accessibility,
								//	slicing_dirs,
								//	is_cutting_face,
								//	ranked_dirs_stripes_cost,
								//	dirs_blocked_stripes_faces,
								//	dirs_exposed_stripes_faces,
								//	block_debug_folder, outname_stripe,
								//	slicing_dirs_gc_idx_stripes,
								//	faces_labeled_stripe);

								printf("  Finish labeling!\n\n");


								N_DIRECTIONS = slicing_dirs_gc_idx.size();
								printf("  #Directions after GC per dir: %d\n", N_DIRECTIONS);
								for (int i = 0; i < N_DIRECTIONS; i++)
								{
									printf("%d ", slicing_dirs_gc_idx.at(i));
								}
								printf("\n\n");


								/// =============================================
								/// Print GC result of cost per stripe
								///
								//N_DIRECTIONS = slicing_dirs_gc_idx_stripes.size();
								//printf("  #Directions after GC: %d\n", N_DIRECTIONS);
								//for (int i = 0; i < N_DIRECTIONS; i++)
								//{
								//	int label_idx = slicing_dirs_gc_idx_stripes.at(i);
								//	int dir_idx = ranked_dirs_stripes_cost.at(label_idx).dir_idx;
								//	int interval_idx = ranked_dirs_stripes_cost.at(label_idx).interval_idx;
								//	int interval_type = ranked_dirs_stripes_cost.at(label_idx).interval_type;
								//
								//	printf("\tidx %d: dir %d - interval %d - type %d\n", 
								//			label_idx,
								//			ranked_dirs_stripes_cost.at(label_idx).dir_idx, 
								//			ranked_dirs_stripes_cost.at(label_idx).interval_idx,
								//			ranked_dirs_stripes_cost.at(label_idx).interval_type);
								//
								//	std::string outname = block_debug_folder + "/" + std::to_string(decompo_level) + "_" + modelname_stripes + "_" + std::to_string(m_c_idx) + "_" + std::to_string(ranked_dirs_stripes_cost.at(label_idx).dir_idx) + "_" + std::to_string(ranked_dirs_stripes_cost.at(label_idx).interval_idx) + "_stripe.obj";
								//	std::string mtufilename = block_debug_folder + "/" + modelname + "_stripe.mtl";
								//	std::string mtuname = modelname + "_stripe.mtl";
								//
								//	std::vector<int> f_in_interval;
								//	if (interval_type = 0)
								//		f_in_interval = dirs_blocked_stripes_faces.at(dir_idx);
								//	else
								//		f_in_interval = dirs_exposed_stripes_faces.at(dir_idx);
								//	
								//	int idx = interval_idx / 2;
								//	std::vector<int> colored_tris;
								//	for (int k = 0; k < F.rows(); k++)
								//		if (f_in_interval.at(k) == idx)
								//			colored_tris.push_back(k);
								//	
								//	export_with_colored_tri(outname, mtuname, mtufilename, V, F, colored_tris);
								//}
								//printf("\n\n");


								/// Compute cost
								//compute_cost_dirs(
								//	V, F, F_accessibility,
								//	faces_labeled_dir,
								//	ranked_dirs_cost,
								//	ranked_dirs_stripes_cost,
								//	is_cutting_face,
								//	dirs_blocked_interval_faces,
								//	dirs_exposed_interval_faces);
								//
								//compute_cost_stripes(
								//	V, F, F_accessibility,
								//	faces_labeled_stripe,
								//	ranked_dirs_cost,
								//	ranked_dirs_stripes_cost,
								//	is_cutting_face,
								//	dirs_blocked_stripes_faces,
								//	dirs_exposed_stripes_faces);



								/// ===========================================================================
								/// CUTTING
								/// find the direction to cut
								/// - find the biggest overlapping regions
								printf("  Find best overlapping regions ----------->\n");
								
								std::vector<std::vector<double>> dirs_overlap_areas;
								std::vector<std::vector<std::vector<int>>> dirs_overlap_triangles;
								find_overlapping_regions(
									V, F, F_areas, F_accessibility,
									slicing_dirs,
									dir_near_hit_pos,
									slicing_dirs_gc_idx,
									is_cutting_face,
									faces_labeled_dir,
									dirs_blocked_interval_faces,
									dirs_exposed_interval,
									dirs_overlap_areas,
									dirs_overlap_triangles,
									decompo_level, m_c_idx, 
									block_debug_folder, modelname);

								printf("\n");
								for (int i = 0; i < slicing_dirs_gc_idx.size(); i++)
								{
									double total_overlap_areas = 0.0;
									for (int j = 0; j < dirs_overlap_areas.at(i).size(); j++)
										total_overlap_areas += dirs_overlap_areas.at(i).at(j);

									printf("dir_idx: %d => overlap area: %f\n", slicing_dirs_gc_idx.at(i), total_overlap_areas);
								}

								/// Stripe costs
								//std::vector<double> stripes_overlap_areas;
								//std::vector<std::vector<int>> stripes_overlap_triangles;
								//find_overlapping_regions_stripes(
								//	V, F, F_areas,
								//	ranked_dirs_stripes_cost,
								//	slicing_dirs_gc_idx_stripes,
								//	is_cutting_face,
								//	face_num_non_accessible_dirs,
								//	avg_dir_count,
								//	faces_labeled_stripe,
								//	stripes_overlap_areas,
								//	stripes_overlap_triangles,
								//	decompo_level, m_c_idx,
								//	block_debug_folder, modelname);
								//
								//printf("\n");
								//for (int i = 0; i < slicing_dirs_gc_idx_stripes.size(); i++)
								//{
								//	int dir_idxx = ranked_dirs_stripes_cost.at(slicing_dirs_gc_idx_stripes.at(i)).dir_idx;
								//	printf("label_idx: %d - dir_idx: %d => overlap area: %f\n", slicing_dirs_gc_idx_stripes.at(i), dir_idxx, stripes_overlap_areas.at(i));
								//}

								printf("  Finish finding best overlapping regions!\n\n");



								printf("  Cut best overlapping regions ----------->\n");
								Eigen::MatrixXd left_V;
								Eigen::MatrixXi left_F;
								std::vector<bool> left_cutting_faces;

								int greatest_overlapping_dir;
								bool is_cut = false;

								is_cut = cut_greatest_overlapping_dirs(thickness, V, F, V_stock, F_stock, F_accessibility,
									slicing_dirs_gc_idx,
									dirs_overlap_areas,
									dirs_overlap_triangles,
									dirs_exposed_interval,
									dirs_exposed_interval_weighted_area,
									dirs_exposed_interval_faces,
									slicing_dirs, dir_near_hit_pos, dir_far_hit_pos, dir_rotations, 
									is_cutting_face,
									left_V, left_F, left_cutting_faces,
									selected_dirs,
									selected_slice_Vs,
									selected_slice_Fs,
									selected_slice_cutting_faces,
									greatest_overlapping_dir,
									input_surface_area,
									small_block_diagonal_threshold,
									block_folder, modelname, 
									decompo_level, m_c_idx,
									block_file_names);


								/// Cut by GC of stripe costs
								//is_cut = cut_greatest_overlapping_stripes(thickness, V, F, V_stock, F_stock,
								//	slicing_dirs_gc_idx_stripes,
								//	ranked_dirs_stripes_cost,
								//	stripes_overlap_areas,
								//	stripes_overlap_triangles,
								//	dirs_exposed_stripes,
								//	dirs_exposed_stripes_weighted_area,
								//	dirs_exposed_stripes_faces,
								//	slicing_dirs, dir_near_hit_pos, dir_far_hit_pos, dir_rotations,
								//	is_cutting_face,
								//	left_V, left_F, left_cutting_faces,
								//	selected_dirs,
								//	selected_slice_Vs,
								//	selected_slice_Fs,
								//	selected_slice_cutting_faces,
								//	greatest_overlapping_dir,
								//	input_surface_area,
								//	small_block_diagonal_threshold,
								//	block_folder, modelname,
								//	decompo_level, m_c_idx,
								//	block_file_names);

								
								/*Greedy Approach*/
								//bool is_cut = greedy_cut(
								//	thickness, V, F, F_areas,
								//	V_stock, F_stock, F_accessibility,
								//	dirs_exposed_interval,
								//	slicing_dirs, dir_near_hit_pos, dir_far_hit_pos,
								//	dir_rotations, is_cutting_face,
								//	left_V,
								//	left_F,
								//	left_cutting_faces,
								//	selected_dirs,
								//	selected_slice_Vs,
								//	selected_slice_Fs,
								//	selected_slice_cutting_faces,
								//	total_surface_area,
								//	small_block_diagonal_threshold,
								//	basedir,
								//	modelname,
								//	decompo_level,
								//	m_c_idx,
								//	block_file_names);


								if (is_cut)
								{
									printf("    Valid Cut!\n");

									selected_slice_need_deformation.push_back(false);

									std::vector<Eigen::MatrixXd> temp_components_V;
									std::vector<Eigen::MatrixXi> temp_components_F;
									std::vector<std::vector<bool>> temp_components_cutting_faces;

									int new_n_components = divide_connected_components2(left_V, left_F, left_cutting_faces,
										temp_components_V,
										temp_components_F,
										temp_components_cutting_faces);

									printf("    Left model has %d connected components\n\n", new_n_components);

									for (int i = 0; i < new_n_components; i++)
									{
										new_components_V.push_back(temp_components_V.at(i));
										new_components_F.push_back(temp_components_F.at(i));
										new_components_cutting_faces.push_back(temp_components_cutting_faces.at(i));
									}
								}
								else
								{
									//if (all_blocked_area > 0.05 * total_surface_area || 
									//	all_blocked_area > 0.25 * current_surface_area)
									if (all_blocked_area > 2.0 * area_tolerance)
									{
										printf("    Add exposure cut!\n\n");

										std::vector<Eigen::MatrixXd> temp_components_V;
										std::vector<Eigen::MatrixXi> temp_components_F;
										std::vector<std::vector<bool>> temp_components_cutting_faces;

										// exposure cuts
										get_exposure_cut(
											V, F, V_stock, F_stock,
											faces_inaccessible_all_directions,
											slicing_dirs,
											dir_near_hit_pos,
											dir_far_hit_pos,
											dir_rotations,
											ray_offset,
											thickness,
											n_samples_per_area_unit,
											total_surface_area,
											is_cutting_face,
											temp_components_V,
											temp_components_F,
											temp_components_cutting_faces,
											decompo_level,
											m_c_idx,
											block_debug_folder,
											modelname);


										printf("    Left model has %d connected components\n\n", temp_components_V.size());

										for (int i = 0; i < temp_components_V.size(); i++)
										{
											new_components_V.push_back(temp_components_V.at(i));
											new_components_F.push_back(temp_components_F.at(i));
											new_components_cutting_faces.push_back(temp_components_cutting_faces.at(i));

											std::string outname = block_folder + "/" +
												std::to_string(decompo_level) + "_" +
												modelname + "_" +
												std::to_string(m_c_idx) + "_expose_cut_" + std::to_string(i) + ".obj";
											std::string mtuname = modelname + "_expose_cut.mtl";
											std::string mtufile = block_folder + "/" + mtuname;

											std::vector<int> colored_tris;
											for (int f = 0; f < temp_components_F.at(i).rows(); f++)
												if (temp_components_cutting_faces.at(i).at(f))
													colored_tris.push_back(f);

											export_with_colored_tri(outname, mtuname, mtufile, temp_components_V.at(i), temp_components_F.at(i), colored_tris);
										}
									}
									else
									{
									
										printf("    Blocked area is smaller than (2 * area tolerance)! Not worth a exposure cut!");

										// Export the slice obj file
										std::string outname = std::to_string(decompo_level) + "_" +
											modelname + "_" + std::to_string(m_c_idx) + "_" +
											std::to_string(greatest_overlapping_dir) + "_block.obj";
										block_file_names.push_back(outname);

										outname = block_folder + "/" + outname;
										std::string mtuname = modelname + "_block.mtl";
										std::string mtufile = block_folder + "/" + mtuname;

										std::vector<int> colored_tris;
										for (int f = 0; f < F.rows(); f++)
											if (is_cutting_face.at(f))
												colored_tris.push_back(f);

										export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);

										selected_dirs.push_back(greatest_overlapping_dir);
										selected_slice_Vs.push_back(V);
										selected_slice_Fs.push_back(F);
										selected_slice_cutting_faces.push_back(is_cutting_face);
										selected_slice_need_deformation.push_back(true);
									
									}
									
								}
							
								printf("  Finish cutting!\n\n");
							}
						}
						else
						{
							printf("  Current part is too thin for some directions!\n");
							printf("\tThose directions are: ");
							for (int h = 0; h < thin_directions.size(); h++)
								printf("%d ", thin_directions.at(h));
							printf("\n\n");

							// Export the slice obj file
							std::string outname = block_folder +"/" + std::to_string(decompo_level) + "_" +
								modelname + "_" + std::to_string(m_c_idx) + "_thin_block.obj";
							std::string mtuname = modelname + "_block.mtl";
							std::string mtufile = block_folder + "/" + mtuname;

							std::vector<int> colored_tris;
							for (int f = 0; f < F.rows(); f++)
								if (is_cutting_face.at(f))
									colored_tris.push_back(f);

							export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);

							double last_dir = selected_dirs.at(selected_dirs.size() - 1);
							selected_dirs.push_back(last_dir);
							selected_slice_Vs.push_back(V);
							selected_slice_Fs.push_back(F);
							selected_slice_cutting_faces.push_back(is_cutting_face);
							selected_slice_need_deformation.push_back(true);
						}



						/*LABELING ONLY BY DISTANCE*/
						///// ===========================================================================
						///// Ranking based on how far it can go without encountering blocked part
						////std::cout << "\nRanking by distance..." << std::endl;
						//std::vector<int> ranked_near;
						//std::vector<int> ranked_far;
						//
						//rank_labels_by_dis(V, F, areas, F_accessibility,
						//				   slicing_dirs, thickness, surface_area, 
						//				   is_cutting_face, dir_near_hit_pos, dir_far_hit_pos, ranked_near, ranked_far);
						//
						///// ===========================================================================
						///// Labeling process
						////std::cout << "\nLabeling..." << std::endl;
						//std::vector<int> slicing_dirs_gc_idx;
						//std::vector<int> ranked_near;
						//std::vector<int> ranked_far;
						//std::string outname = modelname + "_GC_" + std::to_string(slice_level) + "_" + std::to_string(m_c_idx);
						//labeling(V, F, F_accessibility, 
						//		 slicing_dirs,
						//		 ranked_near, ranked_far,
						//		 basedir, outname, slicing_dirs_gc_idx);



						/*BRUTE-FORCE*/
						//// Initialize vector to store information about each direction
						//std::vector<DIR_INFO> dir_infos;
						//dir_infos.resize(N_DIRECTIONS);
						//
						//for (int d = 0; d < N_DIRECTIONS; d++)
						//{
						//	DIR_INFO a_dir_info;
						//	a_dir_info.dir_idx = untested_dir.at(d);
						//
						//	a_dir_info.max_area_t_idx = -1;
						//	a_dir_info.min_voxel_t_idx = -1;
						//
						//	a_dir_info.rotation = dir_rotations.at(untested_dir.at(d));
						//	a_dir_info.translation_near = dir_trans_nears.at(untested_dir.at(d));
						//	a_dir_info.translation_far = dir_trans_fars.at(untested_dir.at(d));
						//
						//	a_dir_info.t_2_slice_infos.clear();
						//	a_dir_info.t_2_slice_infos.resize(N_TRANSLATIONS);
						//
						//	a_dir_info.t_2_voxels.clear();
						//	a_dir_info.t_2_voxels.resize(N_TRANSLATIONS, -1);
						//
						//	a_dir_info.t_2_continuous_area.clear();
						//	a_dir_info.t_2_continuous_area.resize(N_TRANSLATIONS, 0.0);
						//
						//	a_dir_info.t_2_continuous_slices.clear();
						//	a_dir_info.t_2_continuous_slices.resize(N_TRANSLATIONS);
						//
						//	a_dir_info.t_2_partially_slices.clear();
						//	a_dir_info.t_2_partially_slices.resize(N_TRANSLATIONS);
						//
						//	dir_infos.at(d) = a_dir_info;
						//}
						//
						///// ===========================================================================
						///// Iterate over different directions
						//for (int d = 0; d < N_DIRECTIONS; d++)
						//{
						//	DIR_INFO &current_dir_info = dir_infos.at(d);
						//
						//	int current_dir_idx = current_dir_info.dir_idx;
						//	Eigen::Vector3d slicing_dir = slicing_dirs.at(current_dir_idx);
						//
						//	slice_model(slice_level, m_c_idx, 
						//				current_dir_info, slicing_dir, 
						//				V, F, is_cutting_face, V_stock, F_stock,
						//				thickness, voxel_size, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit,
						//				basedir, modelname);
						//}
						//
						//// ==========================================
						//// Remove the continuous slices
						//int max_area_d_idx = -1;
						//int min_voxels_d_idx = -1;
						//
						//double covered_area = 0.0;
						//int left_voxel = 100000;
						//
						//std::vector<int> zero_voxel_dirs;
						//
						//// After testing all directions
						////std::cout << std::endl;
						//std::cout << "Slice Level: " << slice_level << std::endl;
						//std::cout << "Model component: " << m_c_idx << std::endl;
						//for (int d = 0; d < dir_infos.size(); d++)
						//{
						//	int dir_idx = dir_infos.at(d).dir_idx;
						//	int max_area_t_idx = dir_infos.at(d).max_area_t_idx;
						//	int min_voxels_t_idx = dir_infos.at(d).min_voxel_t_idx;
						//
						//	printf("idx: %d\n\tmax_area_t: %d; #slice: %d; #voxel: %d; area: %f\n\tmin_voxels_t: %d; #slice: %d; #voxel: %d; area: %f\n",
						//		dir_idx,
						//		max_area_t_idx,
						//		dir_infos.at(d).t_2_slice_infos.at(max_area_t_idx).size(),
						//		dir_infos.at(d).t_2_voxels.at(max_area_t_idx),
						//		dir_infos.at(d).t_2_continuous_area.at(max_area_t_idx),
						//		min_voxels_t_idx,
						//		dir_infos.at(d).t_2_slice_infos.at(min_voxels_t_idx).size(),
						//		dir_infos.at(d).t_2_voxels.at(min_voxels_t_idx),
						//		dir_infos.at(d).t_2_continuous_area.at(min_voxels_t_idx));
						//
						//	if (dir_infos.at(d).t_2_voxels.at(min_voxels_t_idx) < left_voxel)
						//	{
						//		left_voxel = dir_infos.at(d).t_2_voxels.at(min_voxels_t_idx);
						//		min_voxels_d_idx = d;
						//
						//		if (left_voxel == 0)
						//			zero_voxel_dirs.push_back(d);
						//	}
						//	if (covered_area < dir_infos.at(d).t_2_continuous_area.at(max_area_t_idx))
						//	{
						//		covered_area = dir_infos.at(d).t_2_continuous_area.at(max_area_t_idx);
						//		max_area_d_idx = d;
						//	}
						//}
						//
						//if (slice_level == (MAX_LEVEL - 1) || left_voxel <= 10)
						//{
						//	if (slice_level == (MAX_LEVEL - 1))
						//		std::cout << "\nFinal level! Choose direction that has least voxels!" << std::endl;
						//	else if (left_voxel <= 10)
						//		std::cout << "\nOnly less 10 voxels left! Complete process!" << std::endl;
						//	std::cout << "# voxels: " << left_voxel << std::endl;
						//	std::cout << std::endl;
						//
						//	// If there are multiple directions that have 0 voxel
						//	// choose the one with fewer slices
						//	int fewer_files_d = -1;
						//	int fewer_files = 100000;
						//	if (zero_voxel_dirs.size() > 1)
						//	{
						//		for (int z_d = 0; z_d < zero_voxel_dirs.size(); z_d++)
						//		{
						//			int z_s_d = zero_voxel_dirs.at(z_d);
						//
						//			DIR_INFO zero_dir_info = dir_infos.at(z_s_d);
						//			int zero_t_idx = zero_dir_info.min_voxel_t_idx;
						//
						//			int n_zero_slices = zero_dir_info.t_2_slice_infos.at(zero_t_idx).size();
						//			int n_files = 0;
						//			for (int z_s = 0; z_s < n_zero_slices; z_s++)
						//			{
						//				n_files += zero_dir_info.t_2_slice_infos.at(zero_t_idx).at(z_s).num_compo;
						//			}
						//
						//			if (n_files < fewer_files)
						//			{
						//				fewer_files = n_files;
						//				fewer_files_d = z_s_d;
						//			}
						//		}
						//	}
						//
						//	DIR_INFO &best_dir_info = dir_infos.at(min_voxels_d_idx);
						//	if (fewer_files_d != -1)
						//		best_dir_info = dir_infos.at(fewer_files_d);
						//
						//	std::vector<SLICE_INFO> &best_slice_info = best_dir_info.t_2_slice_infos.at(best_dir_info.min_voxel_t_idx);
						//	for (int s = 0; s < best_slice_info.size(); s++)
						//	{
						//		for (int c = 0; c < best_slice_info.at(s).num_compo; c++)
						//		{
						//			std::tuple<int, int, int, int, int, int> info = std::make_tuple(
						//				slice_level,
						//				m_c_idx,
						//				best_dir_info.dir_idx,
						//				best_dir_info.min_voxel_t_idx, 
						//				s, 
						//				c);
						//			final_slices.push_back(info);
						//		}
						//	}
						//
						//	total_voxels += best_dir_info.t_2_voxels.at(best_dir_info.min_voxel_t_idx);
						//
						//	// Output slices
						//	if (!print_debug_info)
						//	{
						//		Eigen::Vector3d slicing_dir = slicing_dirs.at(best_dir_info.dir_idx);
						//		slice_model_t(slice_level, m_c_idx, best_dir_info.dir_idx, best_dir_info.min_voxel_t_idx, best_slice_info.size(),
						//			best_dir_info,
						//			slicing_dirs.at(best_dir_info.dir_idx),
						//			V, F, is_cutting_face,
						//			V_stock, F_stock,
						//			thickness, voxel_size, ray_offset, degree_epsilon, area_epsilon, n_samples_per_area_unit,
						//			basedir, modelname);
						//	}
						//
						//}
						//else if ((surface_area - covered_area) < total_surface_area * 0.005)
						//{
						//	std::cout << "\nCover most surface area! Complete process!" << std::endl;
						//
						//	std::vector<SLICE_INFO> &best_slice_info = dir_infos.at(max_area_d_idx).t_2_slice_infos.at(dir_infos.at(max_area_d_idx).max_area_t_idx);
						//	for (int s = 0; s < best_slice_info.size(); s++)
						//	{
						//		for (int c = 0; c < best_slice_info.at(s).num_compo; c++)
						//		{
						//			std::tuple<int, int, int, int, int, int> info = std::make_tuple(slice_level,
						//																			m_c_idx,
						//																			dir_infos.at(max_area_d_idx).dir_idx,
						//																			dir_infos.at(max_area_d_idx).min_voxel_t_idx, s, c);
						//			final_slices.push_back(info);
						//		}
						//	}
						//	total_voxels += dir_infos.at(max_area_d_idx).t_2_voxels.at(dir_infos.at(max_area_d_idx).max_area_t_idx);
						//
						//	// Output slices
						//	if (!print_debug_info)
						//	{
						//		Eigen::Vector3d slicing_dir = slicing_dirs.at(dir_infos.at(max_area_d_idx).dir_idx);
						//		slice_model_t(slice_level, m_c_idx, dir_infos.at(max_area_d_idx).dir_idx, dir_infos.at(max_area_d_idx).max_area_t_idx, best_slice_info.size(),
						//			dir_infos.at(max_area_d_idx),
						//			slicing_dirs.at(dir_infos.at(max_area_d_idx).dir_idx),
						//			V, F, is_cutting_face, 
						//			V_stock, F_stock,
						//			thickness, voxel_size, ray_offset, degree_epsilon, area_epsilon, n_samples_per_area_unit,
						//			basedir, modelname);
						//	}
						//}
						//else
						//{
						//	std::cout << "\nChoose direction that could cover most surface area!" << std::endl;
						//	std::cout << "surface area: " << surface_area << std::endl;
						//	std::cout << "covered area: " << covered_area << std::endl;
						//
						//	DIR_INFO &best_dir_info = dir_infos.at(max_area_d_idx);
						//
						//	int best_dir_idx = best_dir_info.dir_idx;
						//	int best_dir_t_idx = best_dir_info.max_area_t_idx;
						//
						//	int best_dir_num_slices = best_dir_info.t_2_slice_infos.at(best_dir_t_idx).size();
						//	int best_dir_num_voxels = best_dir_info.t_2_voxels.at(best_dir_t_idx);
						//
						//	Eigen::Vector3d best_dir = slicing_dirs.at(best_dir_idx);
						//
						//	std::cout << std::endl;
						//	std::cout << "Best direction that covers most surface area:" << std::endl;
						//	printf("m_c_idx: %d; dir_idx: %d; best_t: %d; #slice: %d; #voxel: %d; area: %f\n",
						//		m_c_idx,
						//		best_dir_idx,
						//		best_dir_t_idx,
						//		best_dir_num_slices,
						//		best_dir_num_voxels,
						//		best_dir_info.t_2_continuous_area.at(best_dir_t_idx));
						//	std::cout << std::endl;
						//
						//	// Output slices
						//	if (!print_debug_info)
						//	{
						//		slice_model_t(slice_level, m_c_idx, best_dir_idx, best_dir_t_idx, best_dir_num_slices,
						//					  best_dir_info, best_dir,
						//					  V, F, is_cutting_face,
						//					  V_stock, F_stock,
						//					  thickness, voxel_size, ray_offset, degree_epsilon, area_epsilon, n_samples_per_area_unit,
						//					  basedir, modelname);
						//	}
						//
						//	// Remove continuous slices
						//	std::cout << "\nRemoving continuous occlusion-free slices..." << std::endl;
						//	Eigen::MatrixXd left_V;
						//	Eigen::MatrixXi left_F;
						//	std::vector<bool> left_cutting_faces;
						//	remove_continuous_slices(slice_level, m_c_idx,
						//							 best_dir_info, best_dir,
						//							 V, F, is_cutting_face,
						//							 V_stock, F_stock,
						//							 thickness, basedir, modelname,
						//							 left_V, left_F, left_cutting_faces, final_slices);
						//
						//	std::string left_file = basedir + "/" +
						//							std::to_string(slice_level) + "_" +
						//							modelname + "_" + std::to_string(m_c_idx) + "_" +
						//							std::to_string(best_dir_info.dir_idx) + "_" +
						//							std::to_string(best_dir_t_idx) + "_left.obj";
						//	std::string left_file_mtu = basedir + "/" +
						//								std::to_string(slice_level) + "_" +
						//								modelname + "_" + std::to_string(m_c_idx) + "_" +
						//								std::to_string(best_dir_info.dir_idx) + "_" +
						//								std::to_string(best_dir_t_idx) + "_left.mtl";
						//	
						//	std::vector<int> color_cutting_faces;
						//	for (int f = 0; f < left_F.rows(); f++)
						//		if (left_cutting_faces.at(f))
						//			color_cutting_faces.push_back(f);
						//	export_with_colored_tri(left_file, left_file_mtu, left_V, left_F, color_cutting_faces);
						//	std::cout << "  Export left model to " << left_file << std::endl;
						//	std::cout << std::endl;
						//
						//	total_voxels += best_dir_info.t_2_voxels.at(best_dir_t_idx);
						//
						//	std::vector<Eigen::MatrixXd> temp_components_V;
						//	std::vector<Eigen::MatrixXi> temp_components_F;
						//
						//	int new_n_components = divide_connected_components2(left_V, left_F, left_cutting_faces, 
						//														new_components_V, new_components_F, new_components_cutting_faces);
						//
						//	for (int k = 0; k < new_n_components; k++)
						//	{
						//		// Store current best slicing direction to used 
						//		std::vector<int> use_ds;
						//		for (int h = 0; h < used_dirs.at(m_c_idx).size(); h++)
						//			use_ds.push_back(used_dirs.at(m_c_idx).at(h));
						//		use_ds.push_back(best_dir_info.dir_idx);
						//
						//		new_used_dirs.push_back(use_ds);	
						//	}
						//}

					}
					else
					{
						// left uncovered surface area is already very small
						// handle boolean operation issue - creating parts that only have one or two triangles
						printf("Slice levle %d: component %d has too small surface area to slice! Skip!\n\n", decompo_level, m_c_idx);

						// Export the slice obj file
						std::string outname = block_debug_folder + "/" + std::to_string(decompo_level) + "_" +
							modelname + "_" + std::to_string(m_c_idx) + "_wrong_input.obj";
						igl::writeOBJ(outname, V, F);
					}
				}


				components_V = new_components_V;
				components_F = new_components_F;

				previous_cutting_faces.clear();
				previous_cutting_faces = new_components_cutting_faces;

				decompo_level++;

				//final_voxel_count = total_voxels;
			}
			//std::cout << "Final #voxel: " << final_voxel_count << std::endl;
			
			// Record block info
			std::string final_filename = block_folder + "/" + modelname + "_block_info.txt";
			FILE *final_file = fopen(final_filename.c_str(), "w");
			for (int i = 0; i < block_file_names.size(); i++)
			{
				fprintf(final_file, "%s\n", block_file_names.at(i).c_str());
			}
			fclose(final_file);
		}



		std::vector<std::vector<Eigen::MatrixXd>> slices_V_near;
		std::vector<std::vector<Eigen::MatrixXi>> slices_F_near;
		std::vector<std::vector<std::vector<bool>>> slices_cutting_face_near;

		std::vector<std::vector<Eigen::MatrixXd>> slices_V_far;
		std::vector<std::vector<Eigen::MatrixXi>> slices_F_far;
		std::vector<std::vector<std::vector<bool>>> slices_cutting_face_far;

		std::vector<std::vector<Eigen::MatrixXd>> slices_V_optimal;
		std::vector<std::vector<Eigen::MatrixXi>> slices_F_optimal;
		std::vector<std::vector<std::vector<bool>>> slices_cutting_face_optimal;



		/// ====================================================================
		/// Slice the decomposed big blocks
		/// ====================================================================
		if (slicing)
		{
			printf("Start slicing ======================================\n\n");

			// Creating folders
			std::string block_folder = fs_utils::joinPath(basedir, "blocks");
			//std::string block_folder = fs_utils::joinPath(basedir, "1_decomposition");
			std::string slice_folder = fs_utils::joinPath(basedir, "slices_above_1.5");
			std::string slice_debug_folder = fs_utils::joinPath(basedir, "slices_debug_above_1.5");
			fs_utils::createFolder(slice_folder);
			fs_utils::createFolder(slice_debug_folder);

			// Read in objs if starting from slicing directly
			if (selected_dirs.size() == 0)
			{
				std::string block_info = block_folder + "/" + modelname + "_block_info.txt";

				// Read in slice geometries and rotate to z-axis
				std::vector<std::string> filenames;
				read_slice_info_file(block_info, filenames);

				selected_dirs.resize(filenames.size());
				selected_slice_Vs.resize(filenames.size());
				selected_slice_Fs.resize(filenames.size());
				selected_slice_cutting_faces.resize(filenames.size());

				for (int i = 0; i < filenames.size(); i++)
				{
					int dir_idx;
					Eigen::MatrixXd V;
					Eigen::MatrixXi F;
					std::vector<bool> is_cutting_face;
					std::string material = "yellow";
					read_obj_file_with_mtu2(filenames.at(i), block_folder, dir_idx, V, F, is_cutting_face, material);
					selected_dirs.at(i) = dir_idx;
					selected_slice_Vs.at(i) = V;
					selected_slice_Fs.at(i) = F;
					selected_slice_cutting_faces.at(i) = is_cutting_face;

					std::string outname = slice_debug_folder + "/" + filenames.at(i);
					std::string mtuname = modelname + "_block_" + std::to_string(i) + ".mtl";
					std::string mtufile = slice_debug_folder + "/" + mtuname;

					export_with_color(outname, mtuname, mtufile, V, F, is_cutting_face);
				}
			}

			slices_V_near.resize(selected_dirs.size());
			slices_F_near.resize(selected_dirs.size());
			slices_cutting_face_near.resize(selected_dirs.size());

			std::vector<std::string> slice_file_names_near;

			slices_V_far.resize(selected_dirs.size());
			slices_F_far.resize(selected_dirs.size());
			slices_cutting_face_far.resize(selected_dirs.size());

			std::vector<std::string> slice_file_names_far;

			slices_V_optimal.resize(selected_dirs.size());
			slices_F_optimal.resize(selected_dirs.size());
			slices_cutting_face_optimal.resize(selected_dirs.size());

			std::vector<std::string> slice_file_names_optimal;

			Eigen::MatrixXd V_stock;
			Eigen::MatrixXi F_stock;

			std::string outname;
			for (int block_idx = 0; block_idx < selected_dirs.size(); block_idx++)
			{
				printf("\nSlice block: %d ======================> \n\n", block_idx);

				int selected_dir = selected_dirs.at(block_idx);
				Eigen::Vector3d slice_dir = slicing_dirs.at(selected_dir);
				Eigen::MatrixXd V_block = selected_slice_Vs.at(block_idx);
				Eigen::MatrixXi F_block = selected_slice_Fs.at(block_idx);
				std::vector<bool> cutting_face = selected_slice_cutting_faces.at(block_idx);

				Eigen::VectorXd F_block_areas;
				igl::doublearea(V_block, F_block, F_block_areas);

				create_default_slice_geometry(V_stock, F_stock);

				// Slicing
				Eigen::Matrix3d rot;
				Eigen::Vector3d trans_near;
				Eigen::Vector3d trans_far;
				Eigen::Vector3d near_hit_pos;
				Eigen::Vector3d far_hit_pos;
				get_transformation(thickness, model_size, slice_dir, V_block, F_block, V_stock, F_stock, rot, trans_near, trans_far, near_hit_pos, far_hit_pos);
				double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);

				// If the block is already within thickness, no need to cut
				//if (path_dis <= thickness)
				if (std::abs(thickness - path_dis) < 10e-6 || path_dis < thickness)
				{	
					//slices_V_near.at(block_idx).push_back(V_block);
					//slices_F_near.at(block_idx).push_back(F_block);
					//slices_cutting_face_near.at(block_idx).push_back(cutting_face);

					//slices_V_far.at(block_idx).push_back(V_block);
					//slices_F_far.at(block_idx).push_back(F_block);
					//slices_cutting_face_far.at(block_idx).push_back(cutting_face);

					slices_V_optimal.at(block_idx).push_back(V_block);
					slices_F_optimal.at(block_idx).push_back(F_block);
					slices_cutting_face_optimal.at(block_idx).push_back(cutting_face);
				}
				else 
				{
					// Get topological relationship
					std::vector<std::vector<int>> adjVV;
					igl::adjacency_list(F_block, adjVV);

					Eigen::MatrixXi adjFF, adjFFi;
					igl::triangle_triangle_adjacency(F_block, adjFF, adjFFi);

					std::vector<std::vector<int>> adjVF;
					std::vector<std::vector<int>> adjVI;
					igl::vertex_triangle_adjacency(V_block.rows(), F_block, adjVF, adjVI);


					std::vector<std::pair<double, double>> slice_interval;


					/// Even slicing for buddha2
					/*
					int num_slice = std::ceil(path_dis / thickness);
					double slice_thick = path_dis / num_slice;
					for (int i = 0; i < num_slice; i++)
					{
						double start, end;
						if (i == 0)
							start = 0.0;
						else
							start = i * slice_thick;

						if (i == num_slice - 1)
							end = path_dis;
						else
							end = start + slice_thick;

						std::pair<double, double> a_pair(start, end);
						slice_interval.push_back(a_pair);
					}
					bool find_good_cuts = true;
					*/

					
					bool find_good_cuts = find_cuts(
						thickness, 
						thin_epsilon,
						total_surface_area,
						V_block, F_block, 
						V_stock, F_stock,
						adjVV, adjFF, adjVF, adjVI,
						cutting_face, 
						slice_dir, near_hit_pos, far_hit_pos, rot,
						selected_dir, block_idx, slice_interval,
						slice_debug_folder, modelname);


					if (find_good_cuts)
					{
						std::vector<Eigen::MatrixXd> vs;
						std::vector<Eigen::MatrixXi> fs;
						std::vector<std::vector<bool>> sub_cutting_faces;
						std::vector<int> slice_num_components;

						std::string new_modelname = modelname + "_opt";
						slice_by_interval(
							V_block, F_block,
							V_stock, F_stock,
							rot, near_hit_pos,
							slice_dir,
							slice_interval,
							cutting_face,
							vs, fs, sub_cutting_faces, slice_num_components,
							block_idx, selected_dir,
							slice_folder, modelname);

						slices_V_optimal.at(block_idx) = vs;
						slices_F_optimal.at(block_idx) = fs;
						slices_cutting_face_optimal.at(block_idx) = sub_cutting_faces;

					}
					else
					{
						printf("\nCannot find good cuts with linear solver! Use original algorithm!\n");

						double quotients = path_dis / thickness;
						double remainder = path_dis - (thickness * std::floor(quotients));

						int num_slice = std::ceil(quotients);

						std::vector<std::pair<double, double>> slice_intervals_near;
						std::vector<std::pair<double, double>> slice_intervals_far;

						// Initialize slices - evenly space the slices
						for (int s = 0; s < num_slice; s++)
						{
							double start = thickness * s;
							double end = thickness * (s + 1);
							if (end > path_dis)
								end = path_dis;

							//if (remainder < thin_epsilon && s == num_slice - 2)
							if (remainder < 0.25 * thickness && s == num_slice - 2)
								end = (path_dis - start) * 0.5 + start;

							//if (remainder < thin_epsilon && s == num_slice - 1)
							if (remainder < 0.25 * thickness && s == num_slice - 1)
							{
								double prev_start = slice_intervals_near.at(slice_intervals_near.size() - 1).first;
								double prev_end = (path_dis - prev_start) * 0.5 + prev_start;

								start = prev_end;
							}

							std::pair<double, double> a_slice(start, end);
							slice_intervals_near.push_back(a_slice);
							slice_intervals_far.push_back(a_slice);
						}


						/// =====================================================================
						/// From near side
						///
						std::string new_modelname = modelname + "_near";
						heuristic_slicing(
							thin_epsilon, thickness, 
							slice_dir, 
							slice_intervals_near, 
							near_hit_pos, 
							V_block, F_block, F_block_areas, 
							cutting_face, 
							slice_debug_folder, new_modelname);
							
						std::vector<Eigen::MatrixXd> vs;
						std::vector<Eigen::MatrixXi> fs;
						std::vector<std::vector<bool>> sub_cutting_faces;
						std::vector<int> slice_components;
						
						slice_by_interval(
								V_block, F_block,
								V_stock, F_stock,
								rot, near_hit_pos,
								slice_dir,
								slice_intervals_near,
								cutting_face,
								vs, fs, sub_cutting_faces, slice_components,
								block_idx, selected_dir,
								slice_folder, new_modelname);

						slices_V_near.at(block_idx) = vs;
						slices_F_near.at(block_idx) = fs;
						slices_cutting_face_near.at(block_idx) = sub_cutting_faces;

						
						/// =====================================================================
						/// From far side
						///
						new_modelname = modelname + "_far";
						Eigen::Vector3d slice_dir_reverse = -1.0 * slice_dir;

						heuristic_slicing(
							thin_epsilon, thickness,
							slice_dir_reverse, 
							slice_intervals_far, 
							far_hit_pos, 
							V_block, F_block, F_block_areas, cutting_face, 
							slice_debug_folder, new_modelname);

						vs.clear();
						fs.clear();
						sub_cutting_faces.clear();
						slice_components.clear();

						slice_by_interval(
							V_block, F_block,
							V_stock, F_stock,
							rot,
							far_hit_pos,
							slice_dir_reverse,
							slice_intervals_far,
							cutting_face,
							vs, fs, sub_cutting_faces, slice_components,
							block_idx, selected_dir,
							slice_folder, new_modelname);

						slices_V_far.at(block_idx) = vs;
						slices_F_far.at(block_idx) = fs;
						slices_cutting_face_far.at(block_idx) = sub_cutting_faces;
					}
				}
			}


			// Export with/without occlusion test for each slice
			for (int block_idx = 0; block_idx < selected_dirs.size(); block_idx++)
			{
				std::vector<Eigen::MatrixXd> vs_near = slices_V_near.at(block_idx);
				std::vector<Eigen::MatrixXi> fs_near = slices_F_near.at(block_idx);

				Eigen::Vector3d slice_dir = slicing_dirs.at(selected_dirs.at(block_idx));

				for (int i = 0; i < vs_near.size(); i++)
				{
					Eigen::MatrixXd v = vs_near.at(i);
					Eigen::MatrixXi f = fs_near.at(i);
					std::vector<bool> is_cutting_face = slices_cutting_face_near.at(block_idx).at(i);

					std::vector<ACCESSIBLE> accessibility_one_voxel_size;
					std::vector<ACCESSIBLE> accessibility_half_voxel_size;
					std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

					double one_ray_offset = 1 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

					double half_ray_offset = 0.5 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

					double quater_ray_offset = 0.25 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

					outname = std::to_string(block_idx) + "_" +
						modelname + "_" +
						std::to_string(selected_dirs.at(block_idx)) + "_slice_near_" +
						std::to_string(i) + ".obj";
					slice_file_names_near.push_back(outname);

					outname = slice_folder + "/" + outname;
					std::string mtuname = std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(selected_dirs.at(block_idx)) + "_slice_near_" + std::to_string(i) + ".mtl";
					std::string mtufilename = slice_folder + "/" + mtuname;

					// Export with accessibility
					export_with_different_accessibility(outname, mtuname, mtufilename, v, f, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
					//export_with_color(outname, mtuname, mtufilename, v, f, is_cutting_face);
				}


				std::vector<Eigen::MatrixXd> vs_far = slices_V_far.at(block_idx);
				std::vector<Eigen::MatrixXi> fs_far = slices_F_far.at(block_idx);

				Eigen::Vector3d slice_dir_reverse = -1.0 * slicing_dirs.at(selected_dirs.at(block_idx));

				for (int i = 0; i < vs_far.size(); i++)
				{
					Eigen::MatrixXd v = vs_far.at(i);
					Eigen::MatrixXi f = fs_far.at(i);
					std::vector<bool> is_cutting_face = slices_cutting_face_far.at(block_idx).at(i);

					std::vector<ACCESSIBLE> accessibility_one_voxel_size;
					std::vector<ACCESSIBLE> accessibility_half_voxel_size;
					std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

					double one_ray_offset = 1 * ray_offset;
					occlusion_test(slice_dir_reverse, v, f, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

					double half_ray_offset = 0.5 * ray_offset;
					occlusion_test(slice_dir_reverse, v, f, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

					double quater_ray_offset = 0.25 * ray_offset;
					occlusion_test(slice_dir_reverse, v, f, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

					outname = std::to_string(block_idx) + "_" +
						modelname + "_" +
						std::to_string(selected_dirs.at(block_idx)) + "_slice_far_" +
						std::to_string(i) + ".obj";
					slice_file_names_far.push_back(outname);

					outname = slice_folder + "/" + outname;
					std::string mtuname = std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(selected_dirs.at(block_idx)) + "_slice_far_" + std::to_string(i) + ".mtl";
					std::string mtufilename = slice_folder + "/" + mtuname;

					// Export with accessibility
					export_with_different_accessibility(outname, mtuname, mtufilename, v, f, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
					//export_with_color(outname, mtuname, mtufilename, v, f, is_cutting_face);
				}


				std::vector<Eigen::MatrixXd> vs_opt = slices_V_optimal.at(block_idx);
				std::vector<Eigen::MatrixXi> fs_opt = slices_F_optimal.at(block_idx);

				for (int i = 0; i < vs_opt.size(); i++)
				{
					Eigen::MatrixXd v = vs_opt.at(i);
					Eigen::MatrixXi f = fs_opt.at(i);
					std::vector<bool> is_cutting_face = slices_cutting_face_optimal.at(block_idx).at(i);

					std::vector<ACCESSIBLE> accessibility_one_voxel_size;
					std::vector<ACCESSIBLE> accessibility_half_voxel_size;
					std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

					double one_ray_offset = 1 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

					double half_ray_offset = 0.5 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

					double quater_ray_offset = 0.25 * ray_offset;
					occlusion_test(slice_dir, v, f, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

					outname = std::to_string(block_idx) + "_" +
						modelname + "_" +
						std::to_string(selected_dirs.at(block_idx)) + "_slice_opt_" +
						std::to_string(i) + ".obj";
					slice_file_names_optimal.push_back(outname);

					outname = slice_folder + "/" + outname;
					std::string mtuname = std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(selected_dirs.at(block_idx)) + "_slice_opt_" + std::to_string(i) + ".mtl";
					std::string mtufilename = slice_folder + "/" + mtuname;

					// Export with accessibility
					export_with_different_accessibility(outname, mtuname, mtufilename, v, f, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
					//export_with_color(outname, mtuname, mtufilename, v, f, is_cutting_face);
				}
			}

			//// Rotate slices
			//std::string slice_folder = fs_utils::joinPath(basedir, "2_slices");
			//std::string slice_info_file = slice_folder + "/input_slice_opt_info.txt";
			//
			//std::vector<std::string> filenames;
			//read_slice_info_file(slice_info_file, filenames);
			//
			//std::string rotated_folder = fs_utils::joinPath(basedir, "rotated_slices");
			//fs_utils::createFolder(rotated_folder);
			//
			//std::vector<Eigen::MatrixXd> rotated_slices_V;
			//std::vector<Eigen::MatrixXi> rotated_slices_F;
			//std::vector<std::vector<bool>> slice_cutting_faces;
			//
			//read_slices(filenames, slice_folder, slicing_dirs, rotated_slices_V, rotated_slices_F, slice_cutting_faces, true);
			//
			//for (int s = 0; s < filenames.size(); s++)
			//{
			//	std::string slice_file_name = rotated_folder + "/" + filenames.at(s);
			//
			//	std::string slice_name = filenames.at(s).substr(0, filenames.at(s).size() - 4);
			//	printf("%s\n", slice_name.c_str());
			//
			//	Eigen::MatrixXd s_V = rotated_slices_V.at(s);
			//	Eigen::MatrixXi s_F = rotated_slices_F.at(s);
			//	std::vector<bool> is_cutting_face = slice_cutting_faces.at(s);
			//
			//	// Move the slice to z-plane
			//	Eigen::RowVector3d slice_bb_min = s_V.colwise().minCoeff();
			//	s_V = s_V.rowwise() - slice_bb_min;
			//
			//	// Save
			//	std::string mtuname = slice_name + ".mtl";
			//	std::string mtufilename = rotated_folder + "/" + slice_name + ".mtl";
			//	export_with_color(slice_file_name, mtuname, mtufilename, s_V, s_F, is_cutting_face);
			//}


			// Record slice info
			if (slice_file_names_near.size() > 0)
			{
				std::string final_filename_near = slice_folder + "/" + modelname + "_slice_near_info.txt";
				FILE *final_file_near = fopen(final_filename_near.c_str(), "w");
				for (int i = 0; i < slice_file_names_near.size(); i++)
				{
					fprintf(final_file_near, "%s\n", slice_file_names_near.at(i).c_str());
				}
				fclose(final_file_near);
			}

			if (slice_file_names_far.size() > 0)
			{
				std::string final_filename_far = slice_folder + "/" + modelname + "_slice_far_info.txt";
				FILE *final_file_far = fopen(final_filename_far.c_str(), "w");
				for (int i = 0; i < slice_file_names_far.size(); i++)
				{
					fprintf(final_file_far, "%s\n", slice_file_names_far.at(i).c_str());
				}
				fclose(final_file_far);
			}

			std::string final_filename_opt = slice_folder + "/" + modelname + "_slice_opt_info.txt";
			FILE *final_file_optimal = fopen(final_filename_opt.c_str(), "w");
			for (int i = 0; i < slice_file_names_optimal.size(); i++)
			{
				fprintf(final_file_optimal, "%s\n", slice_file_names_optimal.at(i).c_str());
			}
			fclose(final_file_optimal);
		}

		
		std::vector<std::vector<Eigen::MatrixXd>> slices_V;
		std::vector<std::vector<Eigen::MatrixXi>> slices_F;
		std::vector<std::vector<std::vector<bool>>> slices_cutting_face;

		// Default: using optimal slices
		slices_V = slices_V_optimal;
		slices_F = slices_F_optimal;
		slices_cutting_face = slices_cutting_face_optimal;



		/// ====================================================================
		/// Slicing Registration
		/// ====================================================================
		if (registration_enabled)
		{
			printf("\nStart registration ======================================\n");
			printf("    Smooth region: %f\n\n\n\n", registrationVars::smooth_region_mult);

			std::string slice_folder = fs_utils::joinPath(basedir, "slices");
			std::string registration_folder = fs_utils::joinPath(basedir, "registration");
			fs_utils::createFolder(registration_folder);

			std::vector<std::string> read_slice_filenames;
			if (slices_V.size() == 0)
			{
				std::string final_slices_info = slice_folder + "/" + modelname + "_slice_info.txt";
				read_slice_info_file(final_slices_info, read_slice_filenames);

				std::string material = "gray";
				read_slices2(slice_folder, read_slice_filenames, slices_V, slices_F, slices_cutting_face, selected_dirs, material);
			}
			try
			{
				RegistrationParams params(slices_V, slices_F,
					slices_cutting_face,
					selected_dirs,
					slicing_dirs);

				params.thickness = thickness;
				params.modelName = modelname;
				params.waveLength = registrationVars::wave_length;
				params.safetyConeAngle = registrationVars::satefy_cone_angle;
				params.smoothRegionMult = registrationVars::smooth_region_mult;				
				params.labelingOnly = false;
				params.exportLabeledMesh = true;
				params.exportDebugData = true;
				//params.outFolder = basedir;
				params.outFolder = registration_folder;
				//params.tempFolderName = "registration";
				//params.exeFolder = "../libs/slicing_registration/remeshing_tool";
				params.exportDebugData = false;
				params.exeFolder = "D:\\research\\slicingfab\\code_registration\\slicing-fab\\code\\build\\Release";

				slicingRegistration(params);
				printf("Registration process finished.\n");
			}
			catch (const std::runtime_error &error)
			{
				printf("[REGISTRATION ERROR]: %s\n", error.what());
				exit(1);
			}
		}



		/// ====================================================================
		/// Occluded part deformation
		/// ====================================================================
		if (deformation)
		{
			//std::cout << "\nDeforming ==========================================\n" << std::endl;

			std::vector<Eigen::MatrixXd> V_slices_deform;
			std::vector<Eigen::MatrixXi> F_slices_deform;
			std::vector<std::string> deformation_filenames;

			std::string slice_folder = fs_utils::joinPath(basedir, "slices");
			std::string final_slices_info = slice_folder + "/" + modelname + "_slice_waved_info.txt";
			read_slice_info_file(final_slices_info, deformation_filenames);

			std::string material = "material_0";
			read_slices2(basedir, deformation_filenames, slices_V, slices_F, slices_cutting_face, selected_dirs, material);


			std::string deformation_out_folder = fs_utils::joinPath(basedir, "deformation");
			fs_utils::createFolder(deformation_out_folder);

			const double ray_offset_high_accuracy = ray_offset * deformationVars::ray_offset_high_accuracy_perc;
			const double ray_offset_low_accuracy  = ray_offset * deformationVars::ray_offset_low_accuracy_perc;

			const int numSlices = deformation_filenames.size();
			int sliceI = 0;

			for (int block_idx = 0; block_idx < selected_dirs.size(); block_idx++)
			{
				// Deform
				Eigen::Vector3d slice_dir = slicing_dirs.at(selected_dirs.at(block_idx));
				std::vector<Eigen::MatrixXd> Vs = slices_V.at(block_idx);
				std::vector<Eigen::MatrixXi> Fs = slices_F.at(block_idx);
				std::vector<std::vector<bool>> cutting_faces = slices_cutting_face.at(block_idx);

				for (int i = 0; i < Vs.size(); i++)
				{
					// TODO: there is a bug somewhere which makes the code to produce slices
					// with no faces. Ignoring it for now.
					if(Fs.at(i).rows() == 0)
						continue;

					std::string slice_name = std::to_string(block_idx) + "_" + modelname + "_" +
                                   std::to_string(selected_dirs.at(block_idx)) + "_slice_" +
                                   std::to_string(i);

					printf("Deforming Slice %d out of %d - %s\n", sliceI++, numSlices, slice_name.c_str());
					deform(
						slice_dir,
						Vs.at(i), Fs.at(i), cutting_faces.at(i),
						thickness, ray_offset_high_accuracy, ray_offset_low_accuracy,
						degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, deformation_out_folder, slice_name);
					printf("\n");
				}
			}
		}



		/// ====================================================================
		/// Packing 
		/// ====================================================================
		if (pack)
		{
			/// Rotate slices to z-plane ======================================================
			//std::string slice_folder = fs_utils::joinPath(basedir, "slices");
			//std::string slice_info_file = slice_folder + "/" + modelname + "_slice_opt_info.txt";
			//
			//std::vector<std::string> filenames;
			//read_slice_info_file(slice_info_file, filenames);
			//
			//std::string rotated_folder = fs_utils::joinPath(basedir, "rotated_slices");
			//fs_utils::createFolder(rotated_folder);
			//
			//std::vector<Eigen::MatrixXd> rotated_slices_V;
			//std::vector<Eigen::MatrixXi> rotated_slices_F;
			//std::vector<std::vector<bool>> slice_cutting_faces;
			//
			//read_slices(filenames, slice_folder, slicing_dirs, rotated_slices_V, rotated_slices_F, slice_cutting_faces, true);
			//
			//for (int s = 0; s < filenames.size(); s++)
			//{
			//	std::string slice_file_name = rotated_folder + "/" + filenames.at(s);
			//
			//	std::string slice_name = filenames.at(s).substr(0, filenames.at(s).size() - 4);
			//	printf("%s\n", slice_name.c_str());
			//
			//	Eigen::MatrixXd s_V = rotated_slices_V.at(s);
			//	Eigen::MatrixXi s_F = rotated_slices_F.at(s);
			//	std::vector<bool> is_cutting_face = slice_cutting_faces.at(s);
			//
			//	// Move the slice to z-plane
			//	Eigen::RowVector3d slice_bb_min = s_V.colwise().minCoeff();
			//	s_V = s_V.rowwise() - slice_bb_min;
			//
			//	// Save
			//	std::string mtuname = slice_name + ".mtl";
			//	std::string mtufilename = rotated_folder + "/" + slice_name + ".mtl";
			//	export_with_color(slice_file_name, mtuname, mtufilename, s_V, s_F, is_cutting_face);
			//}
			//
			//exit(0);


			/// Quick fix for boolean operation
			//std::string hole_model = "D:\\research\\slicingfab\\rebuttal\\registration\\bumpy\\packed_debug_new\\bumpy_silhouette_expand_hole_0_12.obj";
			//std::string hole = "D:\\research\\slicingfab\\rebuttal\\registration\\bumpy\\packed_debug_new\\bumpy_silhouette_expand_0_8_3d.obj";
			//
			//Eigen::MatrixXd hole_model_V;
			//Eigen::MatrixXi hole_model_F;
			//
			//Eigen::MatrixXd hole_V;
			//Eigen::MatrixXi hole_F;
			//
			//igl::readOBJ(hole_model, hole_model_V, hole_model_F);
			//igl::readOBJ(hole, hole_V, hole_F);
			//
			//// Get the hole
			//Eigen::MatrixXd silhouette_hole_V;
			//Eigen::MatrixXi silhouette_hole_F;
			//igl::copyleft::cgal::mesh_boolean(hole_model_V, hole_model_F, hole_V, hole_F, igl::MESH_BOOLEAN_TYPE_MINUS, silhouette_hole_V, silhouette_hole_F);
			//
			//std::string new_hole = "D:\\research\\slicingfab\\rebuttal\\registration\\bumpy\\packed_debug_new\\bumpy_silhouette_expand_hole_0_12.obj";
			//igl::writeOBJ(new_hole, silhouette_hole_V, silhouette_hole_F);
			//
			//exit(0);



			// default: spacing = 0.0
			double space_between_slices = spacing;
			double groove_space = 0.0;
			double stock_space = 0.0;
			double support_surface_margin = 0.0;


			
			//double space_between_slices = model_bb_diagonal * 0.07;  // for rendering
			//double space_between_slices = model_bb_diagonal * 0.05;  // for measurement
			//double groove_space = model_bb_diagonal * 0.03;
			//double stock_space = model_bb_diagonal * 0.03;
			//double support_surface_margin = groove_space * 1.1;
			

			//double space_between_slices = 16.0;
			//double groove_space = 7.0; // space around each slice
			//double stock_space = 10.0; // margin of the stock
			//double support_surface_margin = 8.0; // margin of the membrane


			//double space_between_slices = 25.0;
			//double groove_space = 10.0; // space around each slice
			//double stock_space = 15.0; // margin of the stock
			//double support_surface_margin = 12.0; // margin of the membrane


			printf("spacing: %f\n", space_between_slices);
			printf("groove space: %f\n", groove_space);
			printf("support surface: %f\n", support_surface_margin);


			double membrane_thickness = 0.4;

			
			// If having registration
			//const double wave_height = registrationVars::wave_length * thickness;
			const double wave_height = 0.0;


			// Read in packed slices
			std::vector<std::string> filenames;
			//std::string final_slices_info = basedir + "/input_final_info.txt";
			std::string final_slices_info = basedir + "/rotated_slices/"+ modelname +"_slice_opt_info.txt";
			read_slice_info_file(final_slices_info, filenames);

			std::string repacked_folder = fs_utils::joinPath(basedir, "packed_new");
			std::string repacked_debug_folder = fs_utils::joinPath(basedir, "packed_debug_new");
			fs_utils::createFolder(repacked_folder);
			fs_utils::createFolder(repacked_debug_folder);
			

			std::vector<Eigen::MatrixXd> slices_V(filenames.size());
			std::vector<Eigen::MatrixXi> slices_F(filenames.size());
			std::vector<std::vector<bool>> slices_cutting_faces(filenames.size());

			for (int s = 0; s < filenames.size(); s++)
			{
				std::string slice_file_name = basedir + "/rotated_slices/" + filenames.at(s) + "_aligned.obj";
				//std::string slice_file_name = basedir + "/rotated_slices/" + filenames.at(s);
				//std::string slice_file_name = basedir + "/" + filenames.at(s) + "_aligned.obj";
				//std::string slice_file_name = basedir + "/" + filenames.at(s);
				Eigen::MatrixXd s_V;
				Eigen::MatrixXi s_F;
				std::vector<bool> s_cutting_face(s_F.rows(), false);

				//igl::readOBJ(slice_file_name, s_V, s_F);
				

				/// If need to encode the color, uncomment below
				std::string mtl = "gray";
				read_obj_file_with_mtu3(slice_file_name, s_V, s_F, s_cutting_face, mtl);


				/// Scale
				//Eigen::MatrixXd scaled_V;
				//Eigen::RowVector3d slice_bb_min = s_V.colwise().minCoeff();
				//s_V = s_V.rowwise() - slice_bb_min;
				//
				//Eigen::Matrix3d scale_M = Eigen::Matrix3d::Identity();
				//scale_M(0, 0) = scale_factor; 
				//scale_M(1, 1) = scale_factor; 
				//scale_M(2, 2) = scale_factor;					
				//
				//scaled_V = s_V * scale_M;
				//
				//slices_V.at(s) = scaled_V;
				//slices_F.at(s) = s_F;
				//slices_cutting_faces.at(s) = s_cutting_face;

				slices_V.at(s) = s_V;
				slices_F.at(s) = s_F;
				slices_cutting_faces.at(s) = s_cutting_face;
			}


			int n_slices = slices_V.size();
			std::vector<int> slices;
			slices.resize(n_slices);
			for (int s = 0; s < n_slices; s++)
				slices.at(s) = s;


			/// ===================================================================
			/// Packing
			std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> packed_slices;
			packing(slices, slices_V, slices_F, space_between_slices, CANVAS_LENGTH, CANVAS_WIDTH, packed_slices);
			
			std::vector<std::vector<Eigen::MatrixXd>> repacked_slices_V;
			std::vector<std::vector<Eigen::MatrixXi>> repacked_slices_F;
			std::vector<std::vector<std::vector<bool>>> repacked_slices_cutting_face;
			std::vector<std::vector<std::string>> repacked_slices_filenames;
			
			// Move the slices to packed location
			get_packed_mesh(packed_slices, slices_V, slices_F, slices_cutting_faces, filenames, repacked_slices_V, repacked_slices_F, repacked_slices_cutting_face, repacked_slices_filenames);
			export_packed_mesh(repacked_slices_V, repacked_slices_F, repacked_folder, modelname);
			export_packed_mesh_separately(repacked_slices_V, repacked_slices_F, repacked_slices_cutting_face, repacked_slices_filenames, repacked_folder, modelname);

			exit(0);

			std::vector<Eigen::MatrixXd> repacked_slices_v_vec;
			std::vector<Eigen::MatrixXi> repacked_slices_f_vec;
			std::vector<std::vector<bool>> repacked_cutting_faces;
			for (int i = 0; i < repacked_slices_V.size(); i++)
			{
				for (int m = 0; m < repacked_slices_V.at(i).size(); m++)
				{
					Eigen::MatrixXd V = repacked_slices_V.at(i).at(m);
					Eigen::MatrixXi F = repacked_slices_F.at(i).at(m);
					std::vector<bool> s_cutting_face = repacked_slices_cutting_face.at(i).at(m);
					repacked_slices_v_vec.push_back(V);
					repacked_slices_f_vec.push_back(F);
					repacked_cutting_faces.push_back(s_cutting_face);
				}
			}


			/// =============================================================================
			/// Already packed, only need to create membrane and scaffold
			/// For muntoni 18 & 19, it doesn't need membrane, please comment out that part
			/// =============================================================================
			Eigen::Vector3d view_vector(0.0, 0.0, -1.0);
			
			Eigen::Vector3d min_corner, max_corner;
			get_packed_bb(repacked_slices_v_vec, min_corner, max_corner);
			min_corner = min_corner - Eigen::Vector3d(stock_space, stock_space, 0.0);
			max_corner = max_corner + Eigen::Vector3d(stock_space, stock_space, 0.0);
			min_corner(2) = 0.0;
			max_corner(2) = thickness;
			
			Eigen::MatrixXd stock_V;
			Eigen::MatrixXi stock_F;
			create_box_geometry(min_corner, max_corner, stock_V, stock_F);


			// For creating base box for muntoni's data
			Eigen::Vector3d base_min_corner, base_max_corner;
			base_min_corner = min_corner;
			base_min_corner(2) = -1.0;
			base_max_corner = max_corner;
			base_max_corner(2) = 0.0;
			Eigen::MatrixXd base_V;
			Eigen::MatrixXi base_F;
			create_box_geometry(base_min_corner, base_max_corner, base_V, base_F);
			
			std::string base_file = repacked_folder + "/" + modelname + "_base.obj";
			igl::writeOBJ(base_file, base_V, base_F);

			
			std::vector<std::string> non_manifold;
			

			/// ========================================================================================
			/// Silhouette version - ours
			
			for (int s = 0; s < repacked_slices_v_vec.size(); s++)
			{
				Eigen::MatrixXd V = repacked_slices_v_vec.at(s);
				Eigen::MatrixXi F = repacked_slices_f_vec.at(s);
				std::vector<bool> s_cutting_face = repacked_cutting_faces.at(s);
			
				bool is_valid = igl::is_edge_manifold(F);
				bool is_empty = false;
				if (V.rows() == 0 || F.rows() == 0)
					is_empty = true;
				
				if (is_valid && !is_empty)
				{
					// Get waterline
					double waterline_offset = ray_offset;
					std::vector<ACCESSIBLE> F_accessibility;
					occlusion_test(view_vector, V, F, thickness, waterline_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, F_accessibility);
					printf("V rows: %d\n", V.rows());
					printf("F rows: %d\n", F.rows());
					printf("F_access: %d\n", F_accessibility.size());
			
					std::string mtuname = modelname + "_packed";
					std::string outname = modelname + "_pack_" + std::to_string(0) + "_" + std::to_string(s) + "_original";
					simple_export_to_OBJ(repacked_debug_folder, mtuname, outname, V, F, F_accessibility);
			
					std::vector<ACCESSIBLE> new_F_accessibility;
					//get_waterline(V, F, F_accessibility, new_F_accessibility, basedir, modelname, i, s);
					std::vector<int> ordered_vertices;
					ordered_vertices = get_waterline_gc(V, F, F_accessibility, new_F_accessibility, repacked_debug_folder, modelname, 0, s);
			
					if (ordered_vertices.size() == 0)
						continue;
			
					outname = modelname + "_pack_" + std::to_string(0) + "_" + std::to_string(s);
					//simple_export_to_OBJ(repacked_debug_folder, mtuname, outname, V, F, new_F_accessibility);
			
					std::vector<Eigen::Vector3d> smoothed_vertices;
					smooth_waterline(V, F, ordered_vertices, smoothed_vertices, repacked_debug_folder, modelname, 0, s);
			
					std::vector<Eigen::Vector3d> projected_coordinates;
					Eigen::MatrixXd triangulated_waterline_V;
					Eigen::MatrixXi triangulated_waterline_F;
					project_to_plane(view_vector, smoothed_vertices, projected_coordinates, triangulated_waterline_V, triangulated_waterline_F, repacked_debug_folder, modelname, 0, s);
			
					// Get the expanded 
					Eigen::MatrixXd waterline_V(projected_coordinates.size(), 2);
					Eigen::MatrixXi waterline_edge(projected_coordinates.size(), 2);
					for (int i = 0; i < projected_coordinates.size(); i++)
					{
						waterline_V(i, 0) = projected_coordinates.at(i).x();
						waterline_V(i, 1) = projected_coordinates.at(i).y();
			
						Eigen::Vector2i edge;
						if (i == projected_coordinates.size() - 1)
							edge = Eigen::Vector2i(i, 0);
						else
							edge = Eigen::Vector2i(i, i + 1);
						waterline_edge.row(i) = edge;
					}
			
					Eigen::MatrixXd silhouette_V;
					Eigen::MatrixXi silhouette_edges;
					Eigen::MatrixXd Hole;
					get_silhouette(
						view_vector, V, F, repacked_debug_folder, modelname, 0, s, Hole,
						waterline_V, waterline_edge,
						silhouette_V, silhouette_edges, stock_V, stock_F);
			
					//get_base_face(V, F, repacked_debug_folder, modelname, 0, s, silhouette_V, silhouette_edges);
					//
					//Eigen::MatrixXd Hole;
					//get_silhouette2(view_vector, V, F, repacked_debug_folder, modelname, 0, s, Hole, silhouette_V, silhouette_edges);
			
					// Get the expanded silhouette hole
					Eigen::MatrixXd silhouette_hole_V;
					Eigen::MatrixXi silhouette_hole_F;

					Eigen::MatrixXd silhouette_hole_V_3D;
					Eigen::MatrixXi silhouette_hole_F_3D;
			
					get_expand_silhouette_hole(groove_space, thickness, repacked_debug_folder, modelname, 0, s, stock_V, stock_F, silhouette_V, silhouette_edges, silhouette_hole_V, silhouette_hole_F, silhouette_hole_V_3D, silhouette_hole_F_3D);
					//get_expand_silhouette_hole(groove_space, thickness, basedir, modelname, i, s, stock_V, stock_F, waterline_V, waterline_edge, silhouette_hole_V, silhouette_hole_F);
			
					stock_V = silhouette_hole_V;
					stock_F = silhouette_hole_F;
			
			
					/// ===================================================
					/// Get the membrane
					Eigen::MatrixXd V_tri;
					Eigen::MatrixXi F_tri;
					Hole.resize(1, 2);
			
					Eigen::Vector3d all_centroid = Eigen::Vector3d::Zero();
					int count = 0;
					for (int f = 0; f < F.rows(); f++)
					{
						Eigen::Vector3d f_centroid;
						get_tri_centroid(f, V, F, f_centroid);
						Eigen::Vector3d v_projected;
						project_point_along_dir(view_vector, f_centroid, v_projected);
			
						all_centroid += f_centroid;
						count++;
					}
					Hole(0, 0) = all_centroid.x() / count;
					Hole(0, 1) = all_centroid.y() / count;

					//if (s == 7)
					//{
					//	Hole(0, 0) = 212; Hole(0, 1) = 299.39;
					//}
			
					Eigen::MatrixXd waterline_vertices(projected_coordinates.size(), 2);
					Eigen::MatrixXi waterline_edges(projected_coordinates.size(), 2);
					for (int i = 0; i < projected_coordinates.size(); i++)
					{
						Eigen::Vector2d vert(projected_coordinates.at(i).x(), projected_coordinates.at(i).y());
						waterline_vertices.row(i) = vert;
			
						Eigen::Vector2i a_edge;
						if (i == projected_coordinates.size() - 1)
							a_edge = Eigen::Vector2i(i, 0);
						else
							a_edge = Eigen::Vector2i(i, i + 1);
						waterline_edges.row(i) = a_edge;
					}
					//triangulate_silhouette(support_surface_margin, basedir, modelname, i, s, Hole, silhouette_V, silhouette_edges, V_tri, F_tri);
					triangulate_silhouette(V, F, support_surface_margin, repacked_debug_folder, modelname, 0, s, Hole, waterline_vertices, waterline_edges, V_tri, F_tri);
					
					// Laplacian find the z coords for the silhouettes
					Eigen::MatrixXd new_V;
					//find_surface(basedir, modelname, i, s, silhouette_V, silhouette_edges, V_tri, F_tri, V, F, new_V);
					find_surface(repacked_debug_folder, modelname, 0, s, waterline_vertices, waterline_edges, smoothed_vertices, V_tri, F_tri, V, F, new_V);
			
					Eigen::MatrixXd membrane_V;
					Eigen::MatrixXi membrane_F;
					get_membrane(V, F, s_cutting_face, thickness, membrane_thickness, wave_height, new_V, F_tri, membrane_V, membrane_F, repacked_folder, modelname, 0, s);
					//get_membrane(V, F, s_cutting_face, thickness, membrane_thickness, wave_height, new_V, F_tri, membrane_V, membrane_F, basedir, modelname, i, s);
				}
				else
				{
					non_manifold.push_back(filenames.at(s));
				}
			}
			
			exit(0);



			/// ========================================================================================
			/// Convex hull version - muntoni OR parallel (if it fails on silhouette method)
			
			for (int s = 0; s < repacked_slices_v_vec.size(); s++)
			{
				Eigen::MatrixXd V = repacked_slices_v_vec.at(s);
				Eigen::MatrixXi F = repacked_slices_f_vec.at(s);
				std::vector<bool> s_cutting_face = repacked_cutting_faces.at(s);
				
				///Get convex hull
				Eigen::MatrixXd V_2D(V.rows(), 3);
				for (int i = 0; i < V.rows(); i++)
				{
					V_2D(i, 0) = V(i, 0);
					V_2D(i, 1) = V(i, 1);
					V_2D(i, 2) = 0.0;
				}

				Eigen::MatrixXd convex_hull_V;
				Eigen::MatrixXi convex_hull_F;
				igl::copyleft::cgal::convex_hull(V_2D, convex_hull_V, convex_hull_F);

				//std::string convex_hull_name = repacked_debug_folder + "/" + modelname + "_convex_hull_" + std::to_string(s) + ".obj";
				//igl::writeOBJ(convex_hull_name, convex_hull_V, convex_hull_F);


				Eigen::MatrixXd convex_hull_V_2d(convex_hull_V.rows(), 2);
				for (int i = 0; i < convex_hull_V.rows(); i++)
				{
					convex_hull_V_2d(i, 0) = convex_hull_V(i, 0);
					convex_hull_V_2d(i, 1) = convex_hull_V(i, 1);
				}


				// Get the boundary loops
				std::vector<std::vector<int>> boundary_loops;
				igl::boundary_loop(convex_hull_F, boundary_loops);
				std::vector<Eigen::VectorXi> boundary_edges_vec;

				std::vector<int> boundaries = boundary_loops[0];
				for (int i = 0; i < boundaries.size(); i++)
				{
					int v0_idx, v1_idx;
					if (i == boundaries.size() - 1)
					{
						v0_idx = boundaries.at(i);
						v1_idx = boundaries.at(0);
					}
					else
					{
						v0_idx = boundaries.at(i);
						v1_idx = boundaries.at(i + 1);
					}
					Eigen::Vector2i boundary(v0_idx, v1_idx);
					boundary_edges_vec.push_back(boundary);
				}
				Eigen::MatrixXi convex_hull_edge(boundary_edges_vec.size(), 2);
				for (int i = 0; i < boundary_edges_vec.size(); i++)
				{
					convex_hull_edge.row(i) = boundary_edges_vec.at(i);
				}


				Eigen::MatrixXd H;
				H.resize(1, 2);
				H << 0, 0;

				// Triangulate 2D contour
				Eigen::MatrixXd V_tri;
				Eigen::MatrixXi F_tri;
				igl::triangle::triangulate(convex_hull_V_2d, convex_hull_edge, H, "a1.5q", V_tri, F_tri);

				Eigen::MatrixXd V_tri_3d;
				V_tri_3d.resize(V_tri.rows(), 3);
				for (int i = 0; i < V_tri.rows(); i++)
				{
					V_tri_3d(i, 0) = V_tri(i, 0);
					V_tri_3d(i, 1) = V_tri(i, 1);
					V_tri_3d(i, 2) = 0.0;
				}
				//std::string outname = repacked_debug_folder + "/" + modelname + "_convex_triangulate_" + std::to_string(s) + ".obj";
				//igl::writeOBJ(outname, V_tri_3d, F_tri);


				// Get the clean boundary
				// eliminate intersection edges etc.
				boundary_loops.clear();
				igl::boundary_loop(F_tri, boundary_loops);

				int max_v = 0;
				int boundary_idx = -1;
				for (int i = 0; i < boundary_loops.size(); i++)
				{
					if (max_v < boundary_loops.at(i).size())
					{
						max_v = boundary_loops.at(i).size();
						boundary_idx = i;
					}
				}

				Eigen::MatrixXd silhouette_V;
				Eigen::MatrixXi silhouette_edges;

				std::map<int, int> v_idx_map;
				std::vector<Eigen::VectorXd> silhouette_V_vec;
				std::vector<Eigen::VectorXi> silhouette_edges_vec;

				boundaries.clear();
				boundaries = boundary_loops[boundary_idx];
				for (int i = 0; i < boundaries.size(); i++)
				{
					int v0_idx, v1_idx;
					int new_v0_idx, new_v1_idx;

					if (i == boundaries.size() - 1)
					{
						v0_idx = boundaries.at(i);
						v1_idx = boundaries.at(0);
					}
					else
					{
						v0_idx = boundaries.at(i);
						v1_idx = boundaries.at(i + 1);
					}

					if (v_idx_map.find(v0_idx) == v_idx_map.end())
					{
						new_v0_idx = v_idx_map.size();
						v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
						silhouette_V_vec.push_back(V_tri.row(v0_idx));
					}
					else
						new_v0_idx = v_idx_map.at(v0_idx);

					if (v_idx_map.find(v1_idx) == v_idx_map.end())
					{
						new_v1_idx = v_idx_map.size();
						v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
						silhouette_V_vec.push_back(V_tri.row(v1_idx));
					}
					else
						new_v1_idx = v_idx_map.at(v1_idx);

					Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
					silhouette_edges_vec.push_back(silhouette_edge);
				}


				//Eigen::MatrixXd pre_silhouette_V;
				//convert_to_Eigen(silhouette_V_vec, pre_silhouette_V);
				//cleanup_edges(pre_silhouette_V, silhouette_V, silhouette_edges);

				convert_to_Eigen(silhouette_V_vec, silhouette_V);
				convert_to_Eigen(silhouette_edges_vec, silhouette_edges);

				if (print_debug_info)
				{
					std::string outname = repacked_debug_folder + "/" + modelname + "_silhouette_" + std::to_string(s) + ".obj";
					export_line(outname, silhouette_V, silhouette_edges);
				}

				// Get the expanded silhouette hole
				Eigen::MatrixXd silhouette_hole_V;
				Eigen::MatrixXi silhouette_hole_F;

				Eigen::MatrixXd expand_silhouette_V_3d;
				Eigen::MatrixXi expand_silhouette_F_3d;

				get_expand_silhouette_hole(groove_space, thickness, repacked_debug_folder, modelname, 0, s, stock_V, stock_F, silhouette_V, silhouette_edges, silhouette_hole_V, silhouette_hole_F, expand_silhouette_V_3d, expand_silhouette_F_3d);

				stock_V = silhouette_hole_V;
				stock_F = silhouette_hole_F;


				// Generate membrane in the middle
				Eigen::Vector3d a_slice_bb_min = V.colwise().minCoeff();
				Eigen::Vector3d a_slice_bb_max = V.colwise().maxCoeff();
				double middle_z = (a_slice_bb_max.z() - a_slice_bb_min.z()) * 0.5;

				Eigen::Vector2d silhouette_hole_bb_min = expand_silhouette_V_3d.colwise().minCoeff();
				Eigen::Vector2d silhouette_hole_bb_max = expand_silhouette_V_3d.colwise().maxCoeff();

				Eigen::Vector3d membrane_bb_min;
				Eigen::Vector3d membrane_bb_max;
				membrane_bb_min(0) = silhouette_hole_bb_min.x() - 1.0;
				membrane_bb_min(1) = silhouette_hole_bb_min.y() - 1.0;
				membrane_bb_min(2) = middle_z - membrane_thickness * 0.5;

				membrane_bb_max(0) = silhouette_hole_bb_max.x() + 1.0;
				membrane_bb_max(1) = silhouette_hole_bb_max.y() + 1.0;
				membrane_bb_max(2) = middle_z + membrane_thickness * 0.5;

				Eigen::MatrixXd membrane_V1, membrane_V2, membrane_V3;
				Eigen::MatrixXi membrane_F1, membrane_F2, membrane_F3;
				create_box_geometry(membrane_bb_min, membrane_bb_max, membrane_V1, membrane_F1);

				std::string outname = repacked_folder + "/" + modelname + "_membrane_thick_" + std::to_string(0) + "_" + std::to_string(s) + "_middle.obj";
				igl::writeOBJ(outname, membrane_V1, membrane_F1);

				membrane_bb_min(2) = a_slice_bb_min.z();
				membrane_bb_max(2) = a_slice_bb_min.z() + membrane_thickness;
				create_box_geometry(membrane_bb_min, membrane_bb_max, membrane_V2, membrane_F2);

				outname = repacked_folder + "/" + modelname + "_membrane_thick_" + std::to_string(0) + "_" + std::to_string(s) + "_bottom.obj";
				igl::writeOBJ(outname, membrane_V2, membrane_F2);

				membrane_bb_min(2) = a_slice_bb_max.z() - membrane_thickness;
				membrane_bb_max(2) = a_slice_bb_max.z();
				create_box_geometry(membrane_bb_min, membrane_bb_max, membrane_V3, membrane_F3);

				outname = repacked_folder + "/" + modelname + "_membrane_thick_" + std::to_string(0) + "_" + std::to_string(s) + "_top.obj";
				igl::writeOBJ(outname, membrane_V3, membrane_F3);
			}
			

			printf("Non-manifold blocks:\n  ");
			for (int i = 0; i < non_manifold.size(); i++)
			{
				printf("%s \n", non_manifold.at(i).c_str());
			}



			/// ================================================================
			/// Rotate, pack, generate membrane and scaffold
			/// ================================================================
			//std::cout << "\nStart packing ======================================" << std::endl;
			//
			//std::vector<Eigen::MatrixXd> rotated_slices_V;
			//std::vector<Eigen::MatrixXi> rotated_slices_F;
			//std::vector<std::vector<bool>> slice_cutting_faces;
			//std::vector<std::string> filenames;
			//
			////std::string deformation_folder = fs_utils::joinPath(basedir, "deformation");
			//std::string packed_folder1 = fs_utils::joinPath(basedir, "packed");
			//std::string repacked_folder = fs_utils::joinPath(basedir, "repacked");
			////fs_utils::createFolder(repacked_folder);
			//
			////// Creating temp folders
			//std::string repack_folder = fs_utils::joinPath(basedir, "repacked2");
			//std::string repack_debug_folder = fs_utils::joinPath(basedir, "repacked2_debug");
			//fs_utils::createFolder(repack_folder);
			//fs_utils::createFolder(repack_debug_folder);
			//
			//if (!registration_enabled)
			//{
			//	//std::string final_slices_info = deformation_folder + "/" + modelname + "_final_info.txt";
			//	std::string final_slices_info = basedir + "/" + modelname + "_final_info.txt";
			//	read_slice_info_file(final_slices_info, filenames);
			//}
			//else 
			//{
			//	for (int block_idx = 0; block_idx < selected_dirs.size(); block_idx++)
			//	{
			//		for (int s = 0; s < slices_V.at(block_idx).size(); s++)
			//		{
			//			std::string slice_name = std::to_string(block_idx) + "_" +
			//				modelname + "_" +
			//				std::to_string(selected_dirs.at(block_idx)) + "_slice_" +
			//				std::to_string(s) + "_waved_.obj";
			//									 
			//			filenames.push_back(slice_name);
			//		}
			//	}
			//}
			////for (int i = 0; i < filenames.size(); i++)
			////{
			////	printf("\n %s\n;", filenames.at(i));
			////}
			//
			//// Read in slice geometries and rotate to z-axis
			////read_slices(filenames, deformation_folder, slicing_dirs, rotated_slices_V, rotated_slices_F, slice_cutting_faces, true);
			//read_slices(filenames, packed_folder1, slicing_dirs, rotated_slices_V, rotated_slices_F, slice_cutting_faces, false);
			//
			//rotated_slices_V.resize(filenames.size());
			//rotated_slices_F.resize(filenames.size());
			//slice_cutting_faces.resize(filenames.size());
			//std::cout << "Total slices: " << std::to_string(filenames.size()) << std::endl;
			//
			//for (int s = 0; s < filenames.size(); s++)
			//{
			//	std::string block_file_name = repacked_folder + "/" + filenames.at(s);
			//	Eigen::MatrixXd s_V;
			//	Eigen::MatrixXi s_F;
			//	igl::readOBJ(block_file_name, s_V, s_F);
			//
			//	// Move the slice to z-plane
			//	Eigen::RowVector3d slice_bb_min = s_V.colwise().minCoeff();
			//	s_V = s_V.rowwise() - slice_bb_min;
			//
			//	rotated_slices_V.at(s) = s_V;
			//	rotated_slices_F.at(s) = s_F;
			//}
			//
			//// Scale the slice to fit into desired thickness
			//Eigen::Matrix3d scale_M = Eigen::Matrix3d::Identity();
			////double ratio = desired_thick / thickness;
			////scale_M(0, 0) = ratio; scale_M(1, 1) = ratio; scale_M(2, 2) = ratio;			
			//
			//double ratio = scale_factor;
			//printf("\nratio: %f\n", ratio);
			//
			//scale_M(0, 0) = ratio; scale_M(1, 1) = ratio; scale_M(2, 2) = ratio;
			////thickness *= ratio;
			//
			//std::vector<Eigen::MatrixXd> scaled_slices_V(rotated_slices_V.size());
			//std::vector<Eigen::MatrixXi> scaled_slices_F(rotated_slices_F.size());
			//for (int i = 0; i < rotated_slices_V.size(); i++)
			//{
			//	Eigen::MatrixXd scaled_v = rotated_slices_V.at(i) * scale_M;
			//	scaled_slices_V.at(i) = scaled_v;
			//	scaled_slices_F.at(i) = rotated_slices_F.at(i);
			//	
			//	//std::string slice_name = repack_debug_folder + "/" + filenames.at(i);
			//	//igl::writeOBJ(slice_name, scaled_slices_V.at(i), scaled_slices_F.at(i));
			//}
			//
			//int n_slices = rotated_slices_V.size();
			//std::vector<int> slices;
			//slices.resize(n_slices);
			//for (int s = 0; s < n_slices; s++)
			//	slices.at(s) = s;
			//
			//// Packing
			//std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> packed_slices;
			//packing(slices, scaled_slices_V, scaled_slices_F, space_between_slices, CANVAS_LENGTH, CANVAS_WIDTH, packed_slices);
			//
			//std::vector<std::vector<Eigen::MatrixXd>> packed_slices_V;
			//std::vector<std::vector<Eigen::MatrixXi>> packed_slices_F;
			//std::vector<std::vector<std::vector<bool>>> packed_slices_cutting_face;
			//std::vector<std::vector<std::string>> packed_slices_filenames;
			//
			//// Move the slices to packed location
			//get_packed_mesh(packed_slices, scaled_slices_V, scaled_slices_F, slice_cutting_faces, filenames, packed_slices_V, packed_slices_F, packed_slices_cutting_face, packed_slices_filenames);
			//export_packed_mesh(packed_slices_V, packed_slices_F, repack_folder, modelname);
			//export_packed_mesh_separately(packed_slices_V, packed_slices_F, packed_slices_cutting_face, packed_slices_filenames, repack_folder, modelname);
			//
			//for (int i = 0; i < packed_slices_V.size(); i++)
			//{
			//	std::vector<Eigen::MatrixXd> one_packed_slices_V = packed_slices_V.at(i);
			//	std::vector<Eigen::MatrixXi> one_packed_slices_F = packed_slices_F.at(i);
			//	std::vector<std::vector<bool>> one_packed_slices_cutting_face = packed_slices_cutting_face.at(i);
			//
			//	Eigen::Vector3d min_corner, max_corner;
			//	get_packed_bb(one_packed_slices_V, min_corner, max_corner);
			//	min_corner = min_corner - Eigen::Vector3d(stock_space, stock_space, 0.0);
			//	max_corner = max_corner + Eigen::Vector3d(stock_space, stock_space, 0.0);
			//	//min_corner = Eigen::Vector3d(-stock_space - space_between_slices * 0.5, -stock_space - space_between_slices * 0.5, 0.0);
			//	//max_corner = Eigen::Vector3d(CANVAS_WIDTH + stock_space - space_between_slices * 0.5, CANVAS_HEIGHT + stock_space - space_between_slices * 0.5, 0.0);
			//	min_corner(2) = 0.0;
			//	//max_corner(2) = desired_thick + thick_space;
			//	max_corner(2) = thickness;
			//
			//	Eigen::MatrixXd stock_V;
			//	Eigen::MatrixXi stock_F;
			//	create_box_geometry(min_corner, max_corner, stock_V, stock_F);
			//
			//	std::vector<Eigen::MatrixXd> connectors_V;
			//	std::vector<Eigen::MatrixXi> connectors_F;
			//
			//	Eigen::Vector3d view_vector(0.0, 0.0, -1.0);
			//
			//	for (int s = 0; s < one_packed_slices_V.size(); s++)
			//	{
			//		Eigen::MatrixXd V = one_packed_slices_V.at(s);
			//		Eigen::MatrixXi F = one_packed_slices_F.at(s);
			//		std::vector<bool> s_cutting_face = one_packed_slices_cutting_face.at(s);
			//
			//		// Get waterline
			//		double waterline_offset = ray_offset;
			//		std::vector<ACCESSIBLE> F_accessibility;
			//		occlusion_test(view_vector, V, F, thickness, waterline_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, F_accessibility);
			//
			//		std::string mtuname = modelname + "_packed";
			//		std::string outname = modelname + "_pack_" + std::to_string(i) + "_" + std::to_string(s) + "_original";
			//		simple_export_to_OBJ(repack_debug_folder, mtuname, outname, V, F, F_accessibility);
			//
			//		std::vector<ACCESSIBLE> new_F_accessibility;
			//		//get_waterline(V, F, F_accessibility, new_F_accessibility, basedir, modelname, i, s);
			//		std::vector<int> ordered_vertices;
			//		ordered_vertices = get_waterline_gc(V, F, F_accessibility, new_F_accessibility, repack_debug_folder, modelname, i, s);
			//
			//		outname = modelname + "_pack_" + std::to_string(i) + "_" + std::to_string(s);
			//		simple_export_to_OBJ(repack_debug_folder, mtuname, outname, V, F, new_F_accessibility);
			//
			//		std::vector<Eigen::Vector3d> smoothed_vertices;
			//		smooth_waterline(V, F, ordered_vertices, smoothed_vertices, repack_debug_folder, modelname, i, s);
			//
			//		std::vector<Eigen::Vector3d> projected_coordinates;
			//		Eigen::MatrixXd triangulated_waterline_V;
			//		Eigen::MatrixXi triangulated_waterline_F;
			//		project_to_plane(view_vector, smoothed_vertices, projected_coordinates, triangulated_waterline_V, triangulated_waterline_F, repack_debug_folder, modelname, i, s);
			//
			//		// Get the expanded 
			//		Eigen::MatrixXd waterline_V(projected_coordinates.size(), 2);
			//		Eigen::MatrixXi waterline_edge(projected_coordinates.size(), 2);
			//		for (int i = 0; i < projected_coordinates.size(); i++)
			//		{
			//			waterline_V(i, 0) = projected_coordinates.at(i).x();
			//			waterline_V(i, 1) = projected_coordinates.at(i).y();
			//
			//			Eigen::Vector2i edge;
			//			if (i == projected_coordinates.size() - 1)
			//				edge = Eigen::Vector2i(i, 0);
			//			else
			//				edge = Eigen::Vector2i(i, i + 1);
			//			waterline_edge.row(i) = edge;
			//		}
			//
			//		Eigen::MatrixXd silhouette_V;
			//		Eigen::MatrixXi silhouette_edges;
			//		Eigen::MatrixXd Hole;
			//		get_silhouette(
			//			view_vector, V, F, repack_debug_folder, modelname, i, s, Hole,
			//			waterline_V, waterline_edge,
			//			silhouette_V, silhouette_edges, stock_V, stock_F);
			//
			//		// Get the expanded silhouette hole
			//		Eigen::MatrixXd silhouette_hole_V;
			//		Eigen::MatrixXi silhouette_hole_F;
			//
			//		get_expand_silhouette_hole(groove_space, thickness, repack_folder, modelname, i, s, stock_V, stock_F, silhouette_V, silhouette_edges, silhouette_hole_V, silhouette_hole_F);
			//		//get_expand_silhouette_hole(groove_space, thickness, basedir, modelname, i, s, stock_V, stock_F, waterline_V, waterline_edge, silhouette_hole_V, silhouette_hole_F);
			//
			//
			//		/*
			//		 * Getting membrane
			//		// Either fitting a surface to silhouette
			//		// Triangulate
			//		Eigen::MatrixXd V_tri;
			//		Eigen::MatrixXi F_tri;
			//		Hole.resize(1, 2);
			//
			//		Eigen::Vector3d all_centroid = Eigen::Vector3d::Zero();
			//		int count = 0;
			//		for (int f = 0; f < F.rows(); f++)
			//		{
			//			if (s_cutting_face.at(f))
			//			{
			//				Eigen::Vector3d f_centroid;
			//				get_tri_centroid(f, V, F, f_centroid);
			//				Eigen::Vector3d v_projected;
			//				project_point_along_dir(view_vector, f_centroid, v_projected);
			//		
			//				all_centroid += f_centroid;
			//				count++;
			//			}
			//		}
			//		Hole(0, 0) = all_centroid.x() / count;
			//		Hole(0, 1) = all_centroid.y() / count;
			//
			//		Eigen::MatrixXd waterline_vertices(projected_coordinates.size(), 2);
			//		Eigen::MatrixXi waterline_edges(projected_coordinates.size(), 2);
			//		for (int i = 0; i < projected_coordinates.size(); i++)
			//		{
			//			Eigen::Vector2d vert(projected_coordinates.at(i).x(), projected_coordinates.at(i).y());
			//			waterline_vertices.row(i) = vert;
			//
			//			Eigen::Vector2i a_edge;
			//			if (i == projected_coordinates.size() - 1)
			//				a_edge = Eigen::Vector2i(i, 0);
			//			else
			//				a_edge = Eigen::Vector2i(i, i + 1);
			//			waterline_edges.row(i) = a_edge;
			//		}
			//		//triangulate_silhouette(support_surface_margin, basedir, modelname, i, s, Hole, silhouette_V, silhouette_edges, V_tri, F_tri);
			//		triangulate_silhouette(V, F, support_surface_margin, repack_debug_folder, modelname, i, s, Hole, waterline_vertices, waterline_edges, V_tri, F_tri);
			//
			//		// Laplacian find the z coords for the silhouettes
			//		Eigen::MatrixXd new_V;
			//		//find_surface(basedir, modelname, i, s, silhouette_V, silhouette_edges, V_tri, F_tri, V, F, new_V);
			//		find_surface(repack_debug_folder, modelname, i, s, waterline_vertices, waterline_edges, smoothed_vertices, V_tri, F_tri, V, F, new_V);
			//
			//		Eigen::MatrixXd membrane_V;
			//		Eigen::MatrixXi membrane_F;
			//		get_membrane(V, F, s_cutting_face, thickness, membrane_thickness, wave_height, new_V, F_tri, membrane_V, membrane_F, repack_folder, modelname, i, s);
			//		//get_membrane(V, F, s_cutting_face, thickness, membrane_thickness, wave_height, new_V, F_tri, membrane_V, membrane_F, basedir, modelname, i, s);
			//		*/
			//
			//		//// Either create some connectors
			//		//create_connector(5.0, 1.0, silhouette_V, silhouette_edges, V, F, connectors_V, connectors_F);
			//		
			//
			//		stock_V = silhouette_hole_V;
			//		stock_F = silhouette_hole_F;
			//	}
			//
			//}



			/// ====================================================================
			/// Add supporting stick
			/// Creating support holes
			//	//std::string outname = modelname + "_connector";
			//	//export_packed_mesh(connectors_V, connectors_F, basedir, outname);
			//	//std::string stick = basedir + "/cylinder.obj";
			//	//Eigen::MatrixXd stick_V;
			//	//Eigen::MatrixXi stick_F;
			//	//igl::readOBJ(stick, stick_V, stick_F);
			//	//
			//	//Eigen::Vector3d stick_bb_min = stick_V.colwise().minCoeff();
			//	//Eigen::Vector3d stick_bb_max = stick_V.colwise().maxCoeff();
			//	//
			//	//Eigen::Vector3d stock_bb_min = stock_V.colwise().minCoeff();
			//	//Eigen::Vector3d stock_bb_max = stock_V.colwise().maxCoeff();
			//	//
			//	//double x_scale = (groove_space * 0.5) / (stick_bb_max.x() - stick_bb_min.x());
			//	//double y_scale = (groove_space * 0.5) / (stick_bb_max.y() - stick_bb_min.y());
			//	//double z_scale = (thickness + 10.0) / (stick_bb_max.z() - stick_bb_min.z());
			//	//
			//	//Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
			//	//scaleM(0, 0) = x_scale;
			//	//scaleM(1, 1) = y_scale;
			//	//scaleM(2, 2) = z_scale;
			//	//stick_V = stick_V * scaleM;
			//	//
			//	//Eigen::MatrixXd new_stick_V = stick_V.rowwise() + Eigen::RowVector3d(stock_bb_min.x() + stock_space * 0.5, stock_bb_min.y() + stock_space * 0.5, (thickness + 10.0) * 0.5);
			//	//
			//	//Eigen::MatrixXd temp_V;
			//	//Eigen::MatrixXi temp_F;
			//	//igl::copyleft::cgal::mesh_boolean(stock_V, stock_F, new_stick_V, stick_F, igl::MeshBooleanType::MESH_BOOLEAN_TYPE_MINUS, temp_V, temp_F);
			//	//
			//	//stock_V = temp_V;
			//	//stock_F = temp_F;
			//	//new_stick_V = stick_V.rowwise() + Eigen::RowVector3d(stock_bb_max.x() - stock_space * 0.5, stock_bb_max.y() - stock_space * 0.5, (thickness + 10.0) * 0.5);
			//	//
			//	//igl::copyleft::cgal::mesh_boolean(stock_V, stock_F, new_stick_V, stick_F, igl::MeshBooleanType::MESH_BOOLEAN_TYPE_MINUS, temp_V, temp_F);
			//	//
			//	//std::string outname = basedir + "/outter_with_holes.obj";
			//	//igl::writeOBJ(outname, temp_V, temp_F);
			//
			//}


			/// ====================================================================
			/// Create connectors
			//// Separate slices that can be milled by single direction and
			//// slices that needed to be milled by double directions
			//std::vector<int> single_milling;
			//std::vector<int> double_milling;
			//
			//std::unordered_map<int, std::vector<int>> candidate_regions;
			//divide_slices(thickness, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, 
			//			  slices_V, slices_F, 
			//			  single_milling, double_milling, candidate_regions);
			//
			//
			//// Pack single milling
			//std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> packed_slices_single;
			//packing(single_milling, slices_V, slices_F, 10.0, CANVAS_WIDTH, CANVAS_HEIGHT, packed_slices_single);
			//
			//std::vector<Eigen::MatrixXd> packed_meshes_V_single;
			//std::vector<Eigen::MatrixXi> packed_meshes_F_single;
			//packed_meshes_V_single.resize(single_milling.size());
			//packed_meshes_F_single.resize(single_milling.size());
			//get_packed_mesh(packed_slices_single, slices_V, slices_F, packed_meshes_V_single, packed_meshes_F_single);
			//
			//std::string outname = modelname + "_single";
			//export_packed_mesh(packed_meshes_V_single, packed_meshes_F_single, basedir, outname);
			//
			//// Pack double milling
			//std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> packed_slices_double;
			//packing(double_milling, slices_V, slices_F, 10.0, CANVAS_WIDTH, CANVAS_HEIGHT, packed_slices_double);
			//
			//std::vector<Eigen::MatrixXd> packed_meshes_V_double;
			//std::vector<Eigen::MatrixXi> packed_meshes_F_double;
			//packed_meshes_V_double.resize(double_milling.size());
			//packed_meshes_F_double.resize(double_milling.size());
			//std::vector<std::vector<int>> candidate_regions_vec;
			//get_packed_mesh_with_candidate_regions(packed_slices_double, slices_V, slices_F, 
			//	candidate_regions, packed_meshes_V_double, packed_meshes_F_double, candidate_regions_vec);
			//
			//outname = modelname + "_double";
			//export_packed_mesh(packed_meshes_V_double, packed_meshes_F_double, basedir, outname);
			//
			//
			//// Create connectors for slices that needed double milling
			//printf("\n\n");
			//std::cout << "Creating connectors ======================================" << std::endl;
			//std::vector<Eigen::MatrixXd> connectors_V;
			//std::vector<Eigen::MatrixXi> connectors_F;
			//create_connectors(packed_meshes_V_double, packed_meshes_F_double, candidate_regions_vec, 
			//	thickness, 4.0, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, 
			//	connectors_V, connectors_F);
			//
			//outname = modelname + "_connector";
			//export_packed_mesh(connectors_V, connectors_F, basedir, outname);
		}



		/// ====================================================================
		/// Ablation Studies
		///		- single direction uniformly
		if (single_dir)
		{
			printf("Slice count: %d\n", single_dir_slice_count);

			Eigen::MatrixXd V_stock;
			Eigen::MatrixXi F_stock;
			create_default_slice_geometry(V_stock, F_stock);

			/// ===========================================================================
			/// FINDING HITTING POSITIONS
			Eigen::Vector3d slice_dir = slicing_dirs.at(single_dir_idx);

			Eigen::Matrix3d rot;
			Eigen::Vector3d trans_near;
			Eigen::Vector3d trans_far;
			Eigen::Vector3d near_hit_pos;
			Eigen::Vector3d far_hit_pos;
			get_transformation(thickness, model_size, slice_dir, V_model, F_model, V_stock, F_stock, rot, trans_near, trans_far, near_hit_pos, far_hit_pos);

			double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);
			printf("Path dis: %f\n", path_dis);

			thickness = path_dis / single_dir_slice_count;
			printf("Slice thickness: %f\n", thickness);

			std::vector<std::pair<double, double>> slice_intervals;
			for (int i = 0; i < single_dir_slice_count; i++)
			{
				double start = thickness * i;
				double end = thickness * (i + 1);

				if (i == single_dir_slice_count - 1)
					end = path_dis;

				std::pair<double, double> interval(start, end);
				slice_intervals.push_back(interval);
			}

			for (int s = 0; s < single_dir_slice_count; s++)
			{
				double start = slice_intervals.at(s).first;
				double end = slice_intervals.at(s).second;

				double slice_thick = end - start;
				double mid_dis = (start + end) * 0.5;

				Eigen::MatrixXd current_stock_V;
				Eigen::Vector3d current_trans;
				Eigen::Matrix3d scale_M = Eigen::Matrix3d::Identity();

				if (s == 0)
				{
					// For first silce, scale a bit for boolean to work properly
					scale_M(2, 2) = slice_thick * 0.5 * 1.1;
					current_stock_V = V_stock * scale_M;
					current_stock_V = current_stock_V * rot;
					current_trans = near_hit_pos + (mid_dis - (slice_thick * 0.5 * 0.1)) * slice_dir;
					current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

					//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
					//igl::writeOBJ(outname, current_stock_V, F_stock);
				}
				else if (s == single_dir_slice_count - 1)
				{
					// For first silce, scale a bit for boolean to work properly
					scale_M(2, 2) = slice_thick * 0.5 * 1.1;
					current_stock_V = V_stock * scale_M;
					current_stock_V = current_stock_V * rot;
					current_trans = near_hit_pos + (mid_dis + (slice_thick * 0.5 * 0.1)) * slice_dir;
					current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

					//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
					//igl::writeOBJ(outname, current_stock_V, F_stock);
				}
				else
				{
					scale_M(2, 2) = slice_thick * 0.5;
					current_stock_V = V_stock * scale_M;
					current_stock_V = current_stock_V * rot;
					current_trans = near_hit_pos + mid_dis * slice_dir;
					current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

					//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
					//igl::writeOBJ(outname, current_stock_V, F_stock);
				}


				std::vector<bool> dummy_prev_cutting_faces(F_model.rows(), false);
				std::vector<SLICE_INFO> dummy_slice_info;

				int intersection_voxels = slice(
					0, 0, single_dir_idx, 0, s,
					slice_dir,
					V_model, F_model, 
					dummy_prev_cutting_faces,
					current_stock_V, F_stock,
					thickness, voxel_size, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit,
					basedir, modelname,
					dummy_slice_info);

				printf("slice #%d,  #voxle: %d\n", s, intersection_voxels);
			}
		}



		/// ====================================================================
		/// Ablation Studies
		///		- naive slicing: slice the maximum thickness
		if (naive_slicing)
		{
			Eigen::Vector3d slice_dir = slicing_dirs.at(naive_slicing_dir_idx);

			Eigen::MatrixXd V_stock;
			Eigen::MatrixXi F_stock;
			create_default_slice_geometry(V_stock, F_stock);

			Eigen::Matrix3d rot;
			Eigen::Vector3d trans_near;
			Eigen::Vector3d trans_far;
			Eigen::Vector3d near_hit_pos;
			Eigen::Vector3d far_hit_pos;
			get_transformation(thickness, model_size, slice_dir, V_model, F_model, V_stock, F_stock, rot, trans_near, trans_far, near_hit_pos, far_hit_pos);

			std::vector<std::pair<double, double>> slice_intervals;
			double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);
			double current_start = 0.0;
			double current_end = current_start + thickness;
			while (current_end < path_dis)
			{
				std::pair<double, double> a_slice(current_start, current_end);
				slice_intervals.push_back(a_slice);

				current_start += thickness;
				current_end += thickness;
				if (current_end > path_dis)
				{
					std::pair<double, double> a_slice(current_start, path_dis);
					slice_intervals.push_back(a_slice);
					break;
				}
			}

			for (int i = 0; i < slice_intervals.size(); i++)
			{
				printf("slice_intervals: %d: (%f, %f)\n", i, slice_intervals.at(i).first, slice_intervals.at(i).second);
			}

			std::vector<Eigen::MatrixXd> vs;
			std::vector<Eigen::MatrixXi> fs;
			std::vector<std::vector<bool>> sub_cutting_faces;
			std::vector<int> slice_components;

			std::vector<bool> cutting_face(F_model.rows(), false);

			std::string new_modelname = modelname + "_naive_near";
			slice_by_interval(
				V_model, F_model,
				V_stock, F_stock,
				rot,
				near_hit_pos,
				slice_dir,
				slice_intervals,
				cutting_face,
				vs, fs, sub_cutting_faces, slice_components,
				0, naive_slicing_dir_idx,
				basedir, new_modelname);

			std::string outname;


			for (int i = 0; i < vs.size(); i++)
			{
				Eigen::MatrixXd v = vs.at(i);
				Eigen::MatrixXi f = fs.at(i);
				std::vector<bool> is_cutting_face = sub_cutting_faces.at(i);

				std::vector<ACCESSIBLE> accessibility_one_voxel_size;
				std::vector<ACCESSIBLE> accessibility_half_voxel_size;
				std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

				double one_ray_offset = 1 * ray_offset;
				occlusion_test(slice_dir, v, f, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

				double half_ray_offset = 0.5 * ray_offset;
				occlusion_test(slice_dir, v, f, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

				double quater_ray_offset = 0.25 * ray_offset;
				occlusion_test(slice_dir, v, f, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

				outname = basedir + "/" + std::to_string(0) + "_" +
					modelname + "_" +
					std::to_string(naive_slicing_dir_idx) + "_slice_near_" +
					std::to_string(i) + ".obj";

				std::string mtuname = std::to_string(0) + "_" + modelname + "_" + std::to_string(naive_slicing_dir_idx) + "_slice_near_" + std::to_string(i) + ".mtl";
				std::string mtufilename = basedir + "/" + mtuname;

				// Export with accessibility
				export_with_different_accessibility(outname, mtuname, mtufilename, v, f, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
				//export_with_color(outname, mtuname, mtufilename, v, f, is_cutting_face);
			}

			vs.clear();
			fs.clear();
			sub_cutting_faces.clear();
			slice_components.clear();

			Eigen::Vector3d dir_reverse = slice_dir * -1.0;
			new_modelname = modelname + "_naive_far";
			slice_by_interval(
				V_model, F_model,
				V_stock, F_stock,
				rot,
				far_hit_pos,
				dir_reverse,
				slice_intervals,
				cutting_face,
				vs, fs, sub_cutting_faces, slice_components,
				0, naive_slicing_dir_idx,
				basedir, new_modelname);


			for (int i = 0; i < vs.size(); i++)
			{
				Eigen::MatrixXd v = vs.at(i);
				Eigen::MatrixXi f = fs.at(i);
				std::vector<bool> is_cutting_face = sub_cutting_faces.at(i);

				std::vector<ACCESSIBLE> accessibility_one_voxel_size;
				std::vector<ACCESSIBLE> accessibility_half_voxel_size;
				std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

				double one_ray_offset = 1 * ray_offset;
				occlusion_test(dir_reverse, v, f, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

				double half_ray_offset = 0.5 * ray_offset;
				occlusion_test(dir_reverse, v, f, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

				double quater_ray_offset = 0.25 * ray_offset;
				occlusion_test(dir_reverse, v, f, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

				outname = basedir + "/" + std::to_string(0) + "_" +
					modelname + "_" +
					std::to_string(naive_slicing_dir_idx) + "_slice_far_" +
					std::to_string(i) + ".obj";

				std::string mtuname = std::to_string(0) + "_" + modelname + "_" + std::to_string(naive_slicing_dir_idx) + "_slice_far_" + std::to_string(i) + ".mtl";
				std::string mtufilename = basedir + "/" + mtuname;

				// Export with accessibility
				export_with_different_accessibility(outname, mtuname, mtufilename, v, f, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
				//export_with_color(outname, mtuname, mtufilename, v, f, is_cutting_face);
			}

		}
	


		/// ====================================================================
		/// Ablation Studies
		///		- smart slicing: slice with the maximum thickness 
		///						 if violate constraint, half the thickness
		if (smarter_slicing)
		{
			Eigen::Vector3d slice_dir = slicing_dirs.at(smarter_slicing_dir_idx);

			Eigen::MatrixXd V_stock;
			Eigen::MatrixXi F_stock;
			create_default_slice_geometry(V_stock, F_stock);

			Eigen::Matrix3d rot;
			Eigen::Vector3d trans_near;
			Eigen::Vector3d trans_far;
			Eigen::Vector3d near_hit_pos;
			Eigen::Vector3d far_hit_pos;
			get_transformation(thickness, model_size, slice_dir, V_model, F_model, V_stock, F_stock, rot, trans_near, trans_far, near_hit_pos, far_hit_pos);

			int num_slice = 0;
			double current_thickness = thickness;
			
			Eigen::MatrixXd current_stock_V;
			Eigen::Vector3d current_trans;
			Eigen::Matrix3d scale_M = Eigen::Matrix3d::Identity();

			Eigen::MatrixXd current_V_model = V_model;
			Eigen::MatrixXi current_F_model = F_model;

			Eigen::Vector3d start_pos = near_hit_pos;

			std::vector<bool> prev_cutting_face(F_model.rows(), false);

			/// ===================================================================
			/// Slice the model
			do {
				if (num_slice == 0)
				{
					// For first silce, scale a bit for boolean to work properly
					scale_M(2, 2) = current_thickness * 0.5 * 1.1;
					current_stock_V = V_stock * scale_M;
					current_stock_V = current_stock_V * rot;
					current_trans = start_pos + (current_thickness * 0.5 - (current_thickness * 0.5 * 0.1)) * slice_dir;
					current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
				}
				else
				{
					scale_M(2, 2) = current_thickness * 0.5;
					current_stock_V = V_stock * scale_M;
					current_stock_V = current_stock_V * rot;
					current_trans = start_pos + (current_thickness * 0.5) * slice_dir;
					current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
				}

				// Get the intersection
				Eigen::MatrixXd V_slice;
				Eigen::MatrixXi F_slice;
				Eigen::VectorXi new_faces;
				igl::copyleft::cgal::mesh_boolean(
					current_V_model, current_F_model,
					current_stock_V, F_stock,
					igl::MESH_BOOLEAN_TYPE_INTERSECT,
					V_slice, F_slice, new_faces);

				bool is_valid_slice = true;

				if (V_slice.rows() == 0 || F_slice.rows() == 0)
				{
					break;
				}
				else 
				{
					// Divide connected components
					std::vector<Eigen::MatrixXd> component_Vs;
					std::vector<Eigen::MatrixXi> component_Fs;
					std::vector<std::vector<bool>> component_cutting_faces;
					int n_components = divide_connected_components(
						current_F_model.rows(),
						V_slice, F_slice,
						new_faces, prev_cutting_face,
						component_Vs, component_Fs, component_cutting_faces);

					printf("\nSlice %d has %d connected components\n", num_slice, n_components);

					for (int c = 0; c < n_components; c++)
					{
						Eigen::MatrixXd V_compo = component_Vs.at(c);
						Eigen::MatrixXi F_compo = component_Fs.at(c);

						/// Check the accessibility of the intersection part
						std::vector<ACCESSIBLE> F_accessibility;
						//std::cout << "  Occlusion test ......" << std::endl;
						occlusion_test(slice_dir, V_compo, F_compo,
							thickness, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit,
							F_accessibility);


						/// Get the area of the component, excluding the cutting faces
						// Get the cutting faces
						std::vector<bool> &is_cutting_face = component_cutting_faces.at(c);

						Eigen::VectorXd compo_areas;
						igl::doublearea(V_compo, F_compo, compo_areas);

						double blocked_area = 0.0;
						for (int f = 0; f < F_accessibility.size(); f++)
						{
							if (F_accessibility[f] == NEITHER && !is_cutting_face.at(f))
							{
								blocked_area += (0.5 * compo_areas(f));
							}
						}

						if (blocked_area > total_surface_area * area_threshold_percentage)
						{
							// not valid slice
							is_valid_slice = false;
							break;
						}
					}

					if (!is_valid_slice)
					{
						current_thickness *= 0.5;
						printf("current thickness: %f\n", current_thickness);
					}
					else
					{
						for (int c = 0; c < n_components; c++)
						{
							Eigen::MatrixXd &V_compo = component_Vs.at(c);
							Eigen::MatrixXi &F_compo = component_Fs.at(c);
							std::vector<bool> &is_cutting_face = component_cutting_faces.at(c);

							std::vector<ACCESSIBLE> accessibility_one_voxel_size;
							std::vector<ACCESSIBLE> accessibility_half_voxel_size;
							std::vector<ACCESSIBLE> accessibility_quater_voxel_size;

							// Export the slice
							double one_ray_offset = 1 * ray_offset;
							occlusion_test(slice_dir, V_compo, F_compo, thickness, one_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_one_voxel_size);

							double half_ray_offset = 0.5 * ray_offset;
							occlusion_test(slice_dir, V_compo, F_compo, thickness, half_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_half_voxel_size);

							double quater_ray_offset = 0.25 * ray_offset;
							occlusion_test(slice_dir, V_compo, F_compo, thickness, quater_ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit, accessibility_quater_voxel_size);

							std::string outname = basedir + "/" + std::to_string(0) + "_" +
								modelname + "_" +
								std::to_string(smarter_slicing_dir_idx) + "_slice_near_" +
								std::to_string(num_slice) + "_" +
								std::to_string(c) + ".obj";

							std::string mtuname = std::to_string(0) + "_" + modelname + "_" + std::to_string(smarter_slicing_dir_idx) + "_slice_near_" + std::to_string(num_slice) + "_" + std::to_string(c) + ".mtl";
							std::string mtufilename = basedir + "/" + mtuname;

							// Export with accessibility
							export_with_different_accessibility(outname, mtuname, mtufilename, V_compo, F_compo, is_cutting_face, accessibility_one_voxel_size, accessibility_half_voxel_size, accessibility_quater_voxel_size);
							//export_with_color(outname, mtuname, mtufilename, V_compo, F_compo, is_cutting_face);
						}

						// Move the slice
						start_pos = start_pos + current_thickness * slice_dir;

						num_slice++;
						current_thickness = thickness;
					}
				}

			} while (true);

		}



		/// ====================================================================
		/// Measurement 
		///
		if (measure)
		{
			printf("\nStart measurement ======================================\n");

			std::vector<Eigen::MatrixXd> rotated_slices_V;
			std::vector<Eigen::MatrixXi> rotated_slices_F;
			std::vector<std::vector<bool>> slice_cutting_faces;
			std::vector<std::string> filenames;

			/// Rotate slices to z-plane ======================================================
			//std::string slice_folder = fs_utils::joinPath(basedir, "2_slices");
			//std::string slice_info_file = slice_folder + "/" + modelname +  "_slice_opt_info.txt";
			//
			////std::vector<std::string> filenames;
			//read_slice_info_file(slice_info_file, filenames);
			//
			//std::string rotated_folder = fs_utils::joinPath(basedir, "rotated_slices");
			//fs_utils::createFolder(rotated_folder);
			//
			////std::vector<Eigen::MatrixXd> rotated_slices_V;
			////std::vector<Eigen::MatrixXi> rotated_slices_F;
			////std::vector<std::vector<bool>> slice_cutting_faces;
			//
			//read_slices(filenames, slice_folder, slicing_dirs, rotated_slices_V, rotated_slices_F, slice_cutting_faces, true);
			//
			//for (int s = 0; s < filenames.size(); s++)
			//{
			//	std::string slice_file_name = rotated_folder + "/" + filenames.at(s);
			//
			//	std::string slice_name = filenames.at(s).substr(0, filenames.at(s).size() - 4);
			//	printf("%s\n", slice_name.c_str());
			//
			//	Eigen::MatrixXd s_V = rotated_slices_V.at(s);
			//	Eigen::MatrixXi s_F = rotated_slices_F.at(s);
			//	std::vector<bool> is_cutting_face = slice_cutting_faces.at(s);
			//
			//	// Move the slice to z-plane
			//	Eigen::RowVector3d slice_bb_min = s_V.colwise().minCoeff();
			//	s_V = s_V.rowwise() - slice_bb_min;
			//
			//	// Save
			//	std::string mtuname = slice_name + ".mtl";
			//	std::string mtufilename = rotated_folder + "/" + slice_name + ".mtl";
			//	export_with_color(slice_file_name, mtuname, mtufilename, s_V, s_F, is_cutting_face);
			//}



			std::string packed_folder = basedir + "/packed_new";
			std::string  final_slices_info = packed_folder + "/" + modelname + "_slice_opt_info.txt";
			
			read_slice_info_file(final_slices_info, filenames);
			
			for (int i = 0; i < filenames.size(); i++)
			{
				std::string file = packed_folder + "/" + filenames.at(i);
			
				printf("%s\n", file.c_str());
				Eigen::MatrixXd V_i;
				Eigen::MatrixXi F_i;
				igl::readOBJ(file, V_i, F_i);
				rotated_slices_V.push_back(V_i);
				rotated_slices_F.push_back(F_i);
			}
			

			double total_slice_thickness = 0.0, avg_slice_thickness, max_slice_thickness = -1.0, median_slice_thickness, min_slice_thickness = 10000.0;
			std::vector<double> slice_thicknesses;

			std::string record_file = basedir + "/" + modelname + "_measurements.txt";
			FILE *f = fopen(record_file.c_str(), "w");

			std::string slice_info_record_file = basedir + "/" + modelname + "_slice_data.txt";
			FILE *f2 = fopen(slice_info_record_file.c_str(), "w");

			printf("\n#slice: %d\n", filenames.size());
			for (int i = 0; i < rotated_slices_V.size(); i++)
			{
				Eigen::Vector3d slice_bb_min = rotated_slices_V.at(i).colwise().minCoeff();
				Eigen::Vector3d slice_bb_max = rotated_slices_V.at(i).colwise().maxCoeff();

				Eigen::Vector3d translated_bb_max = slice_bb_max - slice_bb_min;
				double slice_thickness = slice_bb_max.z() - slice_bb_min.z();
				double slice_diagonal = (slice_bb_max - slice_bb_min).norm();
				printf("\nslice %d:\n", i);
				printf("bb_max: %f, %f, %f\n", translated_bb_max.x(), translated_bb_max.y(), translated_bb_max.z());
				printf("slice diagonal: %f\n", slice_diagonal);
				printf("slice thickness: %f\n", slice_thickness);

				fprintf(f2, "%s bb_max: %f, %f, %f slice_diagonal: %f slice_thickness: %f\n", filenames.at(i).c_str(), translated_bb_max.x(), translated_bb_max.y(), translated_bb_max.z(), slice_diagonal, slice_thickness);

				slice_thicknesses.push_back(slice_thickness);
				total_slice_thickness += slice_thickness;
				if (max_slice_thickness < slice_thickness)
					max_slice_thickness = slice_thickness;

				if (min_slice_thickness > slice_thickness)
					min_slice_thickness = slice_thickness;
			}
			fclose(f2);

			avg_slice_thickness = total_slice_thickness / filenames.size();
			std::sort(slice_thicknesses.begin(), slice_thicknesses.end());
			if (filenames.size() % 2 == 0)
			{
				int idx = filenames.size() / 2;
				median_slice_thickness = 0.5 * (slice_thicknesses.at(idx - 1) + slice_thicknesses.at(idx));
			}
			else
			{
				int idx = std::floor(filenames.size() / 2.0);
				median_slice_thickness = slice_thicknesses.at(idx);
			}

			fprintf(f, "Diagonal: %f; H_max: %f; min thick: %f; avg thick: %f; median thick: %f; max thick: %f\n", model_bb_diagonal,thickness, min_slice_thickness, avg_slice_thickness, median_slice_thickness, max_slice_thickness);
			printf("\navg thick: %f; median thick: %f; max thick: %f\n", avg_slice_thickness, median_slice_thickness, max_slice_thickness);

			fclose(f);


			/// ====================================================================
			/// Material waste 
			/// ====================================================================
			//
			//std::string slice_vol_record_file = basedir + "/" + modelname + "_slice_vol.txt";
			//FILE *f3 = fopen(slice_vol_record_file.c_str(), "w");
			//
			//double total_slice_volume = 0.0;
			//
			//Eigen::Vector3d view_vector(0.0, 0.0, -1.0);
			//
			//for (int i = 0; i < rotated_slices_V.size(); i++)
			//{
			//	Eigen::MatrixXd slice_v = rotated_slices_V.at(i);
			//	Eigen::MatrixXi slice_f = rotated_slices_F.at(i);
			//
			//	// Get the contour
			//	Eigen::MatrixXd Hole;
			//	Eigen::MatrixXd silhouette_v;
			//	Eigen::MatrixXi silhouette_edges;
			//
			//	if (flag == 0)
			//		get_silhouette2(view_vector, slice_v, slice_f, basedir, modelname, 0, i, Hole, silhouette_v, silhouette_edges);
			//	else
			//		get_base_face(slice_v, slice_f, basedir, modelname, 0, i, silhouette_v, silhouette_edges);
			//
			//	// Calculate tha area of base
			//	// Triangulate 2D contour
			//	Eigen::MatrixXd V_tri;
			//	Eigen::MatrixXi F_tri;
			//
			//	Hole.resize(1, 2);
			//	Hole << 0, 0;
			//
			//	igl::triangle::triangulate(silhouette_v, silhouette_edges, Hole, "qY", V_tri, F_tri);
			//	Eigen::MatrixXd V_tri_3d;
			//	V_tri_3d.resize(V_tri.rows(), 3);
			//	for (int v_iter = 0; v_iter < V_tri.rows(); v_iter++)
			//	{
			//		V_tri_3d(v_iter, 0) = V_tri(v_iter, 0);
			//		V_tri_3d(v_iter, 1) = V_tri(v_iter, 1);
			//		V_tri_3d(v_iter, 2) = 0.0;
			//	}
			//	std::string outname = basedir + "/" + modelname + "_silhouette_triangulate_" + std::to_string(i) + ".obj";
			//	igl::writeOBJ(outname, V_tri_3d, F_tri);
			//
			//	Eigen::VectorXd areas;
			//	igl::doublearea(V_tri, F_tri, areas);
			//
			//	double base_area = 0.0;
			//	for (int f = 0; f < F_tri.rows(); f++)
			//		base_area += (areas[f] * 0.5);
			//
			//	// Calculate the volume
			//
			//	//double thickness_used = max_slice_thickness;
			//	double thickness_used = thickness;
			//
			//	double slice_volume = base_area * thickness_used;
			//
			//	printf("\nslice %d:\n", i);
			//	printf("base area: %f\n", base_area);
			//	printf("height: %f\n", thickness_used);
			//	printf("slice volume: %f\n\n", slice_volume);
			//
			//	fprintf(f3, "%s base_area: %f height_used: %f slice_volume: %f\n", filenames.at(i).c_str(), base_area, thickness_used, slice_volume);
			//
			//	total_slice_volume += slice_volume;
			//}
			//
			//fclose(f3);
			//
			//
			//// Read tetrahedra meshes and calculate volume
			//std::string tet_mesh = basedir + "/" + modelname + ".1.mesh";
			//Eigen::MatrixXd V;
			//Eigen::MatrixXi T;
			//Eigen::MatrixXi F;
			//igl::readMESH(tet_mesh, V, T, F);
			//
			//Eigen::VectorXd vols;
			//igl::volume(V, T, vols);
			//
			//double total_volume = 0.0;
			//for (int t = 0; t < vols.size(); t++)
			//	total_volume += vols[t];
			//
			//if (flag != 0)
			//	scale_factor = 1.0;
			//
			//total_volume *= (scale_factor * scale_factor * scale_factor);
			//
			//printf("\nInput volume: %f\n", total_volume);
			//printf("total slice volume: %f\n", total_slice_volume);
			//fprintf(f, "\nInput volume: %f\n", total_volume);
			//fprintf(f, "total slice volume: %f\n", total_slice_volume);
			//
			//double volume_measure = (total_slice_volume / total_volume) - 1.0;
			//printf("volume measure: %f\n", volume_measure);
			//fprintf(f, "volume measure: %f\n", volume_measure);
			//
			//fclose(f);
		
		}



		if (compute_angle)
		{
			printf("\nStart compute angles ======================================\n");

			std::vector<Eigen::MatrixXd> rotated_slices_V;
			std::vector<Eigen::MatrixXi> rotated_slices_F;
			std::vector<std::vector<bool>> slice_cutting_faces;
			std::vector<std::string> filenames;

			//std::string slice_folder = basedir + "/2_slices";
			//std::string slice_info_file = slice_folder + "/" + modelname +  "_slice_opt_info.txt";
			//read_slice_info_file(slice_info_file, filenames);

			std::string packed_folder = basedir + "/packed_new_tight";
			std::string slice_info_file = basedir + "/input_final_info.txt";
			read_slice_info_file(slice_info_file, filenames);
			
			std::vector<std::unordered_set<double>> slice_angles;
			slice_angles.resize(filenames.size());

			// Record
			std::string record_file = basedir + "/" + modelname + "_slice_angles_between_axis.txt";
			FILE *f = fopen(record_file.c_str(), "w");

			for (int i = 0; i < filenames.size(); i++)
			{
				std::string file = packed_folder + "/" + filenames.at(i);
				printf("%s\n", file.c_str());

				Eigen::MatrixXd V_i;
				Eigen::MatrixXi F_i;
				std::vector<bool> cutting_face_i;

				std::string mtl = "gray";
				read_obj_file_with_mtu3(file, V_i, F_i, cutting_face_i, mtl);

				rotated_slices_V.push_back(V_i);
				rotated_slices_F.push_back(F_i);
				slice_cutting_faces.push_back(cutting_face_i);


				/// Compute angles for each slices
				std::unordered_set<double> angles;

				Eigen::VectorXd areas;
				igl::doublearea(V_i, F_i, areas);

				/// Get edge topology
				//Eigen::MatrixXi EV;
				//Eigen::MatrixXi FE;
				//Eigen::MatrixXi EF;
				//igl::edge_topology(V_i, F_i, EV, FE, EF);
				//
				//for (int e = 0; e < EF.rows(); e++)
				//{
				//	int f1 = EF(e, 0);
				//	int f2 = EF(e, 1);
				//	if (cutting_face_i.at(f1) && cutting_face_i.at(f2))
				//	{
				//		// Calculate areas of faces
				//		if (areas[f1] > avg_f_area && areas[f2] > avg_f_area)
				//		{
				//			Eigen::Vector3d n1, n2;
				//			get_tri_normal(f1, V_i, F_i, n1);
				//			get_tri_normal(f2, V_i, F_i, n2);
				//			
				//			double cos_a = n1.dot(n2);
				//			if (cos_a < cos(radians(30)))
				//			{
				//				// On the boundary
				//				bool find_close = false;
				//				for (double old_a : angles)
				//				{
				//					if (std::abs(old_a - cos_a) < 10e-4)
				//					{
				//						find_close = true;
				//					}
				//				}
				//
				//				if (!find_close)
				//					angles.insert(cos_a);
				//			}
				//		}
				//	}
				//}


				for (int f = 0; f < F_i.rows(); f++)
				{
					if (cutting_face_i.at(f))
					{
						// Is a cutting face
						if (areas[f] > 5 * avg_f_area)
						{
							Eigen::Vector3d n;
							get_tri_normal(f, V_i, F_i, n);

							Eigen::Vector3d axis(0.0, 0.0, 1.0);
							double cos_a = n.dot(axis);
								
							bool find_close = false;
							for (double old_a : angles)
							{
								if (std::abs(old_a - cos_a) < 10e-4)
								{
									find_close = true;
								}
							}
				
							if (!find_close)
								angles.insert(cos_a);
						}
					}
				}

				slice_angles.push_back(angles);

				for (double a : angles)
				{
					fprintf(f, "%s: %f \n", filenames.at(i).c_str(), a);
				}
			}

			fclose(f);
		}



		/// ====================================================================
		/// Milling simulation
		/// ====================================================================
		//if (milling_sim)
		//{
		//	// Milling simulation
		//	Simulator aSimulator;
		//	aSimulator.milling(slice_axis, V_model, F_model);
		//}



		/// ====================================================================
		/// Post process the milled slices
		/// and union the milled slices to a whole model
		/// ====================================================================
		// THIS IS FOR X/Y/Z AXIS
		//if (postprocess)
		//{
		//	Eigen::MatrixXd V_milled;
		//	Eigen::MatrixXi F_milled;
		//	std::string milled_file = basedir + "\\" + modelname + "_" + direction_str[slice_axis] + "_milled.obj";
		//	FILE *milled_f = fopen(milled_file.c_str(), "r");
		//	if (milled_f == NULL)
		//	{
		//		std::cout << "Post processing milled stocks......\n" << std::endl;
		//		post_process(slice_axis, slice_count, basedir, modelname, direction_str[slice_axis], V_milled, F_milled);
		//		igl::writeOBJ(milled_file, V_milled, F_milled);
		//	}
		//	else
		//	{
		//		std::cout << "Milled file exists! Reading milled file " << milled_file << std::endl;
		//		std::cout << std::endl;
		//		igl::readOBJ(milled_file, V_milled, F_milled);
		//	}
		//
		//	//std::cout << "Computing diff between milled and original......\n" << std::endl;
		//	//igl::readOBJ(file, V_model, F_model);
		//	//Eigen::MatrixXd V_diff;
		//	//Eigen::MatrixXi F_diff;
		//	//std::string diff_file = basedir + "\\" + modelname + "_" + direction_str[slice_axis] + "_diff.obj";
		//	//igl::copyleft::cgal::mesh_boolean(V_milled, F_milled, V_model, F_model, igl::MeshBooleanType::MESH_BOOLEAN_TYPE_XOR, V_diff, F_diff);
		//	//igl::writeOBJ(diff_file, V_diff, F_diff);
		//}



		/// ====================================================================
		/// Evaluate the difference between the milled
		/// and original model
		/// - closest distance
		/// - voxel difference
		/// ====================================================================
		//if (eval)
		//{
		//	///=================================
		//	/// Closest distance
		//	//
		//	// Random sample on original meshes
		//	Eigen::MatrixXd samplePs;
		//	sampling(basedir, modelname, V_model, F_model, n_samples, samplePs);
		//	
		//	Eigen::MatrixXd V_milledX, V_milledY, V_milledZ;
		//	Eigen::MatrixXi F_milledX, F_milledY, F_milledZ;
		//	bool x_exist = false, y_exist = false, z_exist = false;
		//	
		//	std::string milledX_file = basedir + "\\" + modelname + "_X_milled_coarse.obj";
		//	std::string milledY_file = basedir + "\\" + modelname + "_Y_milled_coarse.obj";
		//	std::string milledZ_file = basedir + "\\" + modelname + "_Z_milled_coarse.obj";
		//	
		//	FILE *x_file = fopen(milledX_file.c_str(), "r");
		//	if (x_file != NULL)
		//	{
		//		std::cout << "\nRead X milled model file: " << milledX_file << std::endl;
		//		igl::readOBJ(milledX_file, V_milledX, F_milledX);
		//		x_exist = true;
		//		fclose(x_file);
		//	}
		//	
		//	FILE *y_file = fopen(milledY_file.c_str(), "r");
		//	if (y_file != NULL)
		//	{
		//		std::cout << "Read Y milled model file:" << milledY_file << std::endl;
		//		igl::readOBJ(milledY_file, V_milledY, F_milledY);
		//		y_exist = true;
		//		fclose(y_file);
		//	}
		//	
		//	FILE *z_file = fopen(milledZ_file.c_str(), "r");
		//	if (z_file != NULL)
		//	{
		//		std::cout << "Read Z milled model file:" << milledZ_file << std::endl;
		//		igl::readOBJ(milledZ_file, V_milledZ, F_milledZ);
		//		z_exist = true;
		//		fclose(z_file);
		//	}
		//	
		//	double dis_err = accuracy * model_bb_diagonal;
		//	
		//	if (x_exist)
		//		evaluate_by_distance(direction_str[0], basedir, modelname, V_milledX, F_milledX, samplePs, dis_err);
		//	
		//	if (y_exist)
		//		evaluate_by_distance(direction_str[1], basedir, modelname, V_milledY, F_milledY, samplePs, dis_err);
		//	
		//	if (z_exist)
		//		evaluate_by_distance(direction_str[2], basedir, modelname, V_milledZ, F_milledZ, samplePs, dis_err);
		//	
		//	///=======================================
		//	/// Check difference between voxelizatin
		//	//
		//	x_exist = false; y_exist = false; z_exist = false;
		//	std::string original_voxelized = basedir + "\\" + modelname + "_voxelize_voxel.txt";
		//	FILE *voxel_f = fopen(original_voxelized.c_str(), "r");
		//	if (voxel_f != NULL)
		//	{
		//		std::string milledX_voxelized = basedir + "\\" + modelname + "_voxelize_X_milled_voxel.txt";
		//		std::string milledY_voxelized = basedir + "\\" + modelname + "_voxelize_Y_milled_voxel.txt";
		//		std::string milledZ_voxelized = basedir + "\\" + modelname + "_voxelize_Z_milled_voxel.txt";
		//	
		//		FILE *x_milledfile = fopen(milledX_voxelized.c_str(), "r");
		//		if (x_milledfile != NULL)
		//		{
		//			x_exist = true;
		//			fclose(x_milledfile);
		//		}
		//	
		//		FILE *y_milledfile = fopen(milledY_voxelized.c_str(), "r");
		//		if (y_milledfile != NULL)
		//		{
		//			y_exist = true;
		//			fclose(y_milledfile);
		//		}
		//	
		//		FILE *z_milledfile = fopen(milledZ_voxelized.c_str(), "r");
		//		if (z_milledfile != NULL)
		//		{
		//			z_exist = true;
		//			fclose(z_milledfile);
		//		}
		//	
		//		if (x_exist)
		//			diff_voxelization(basedir, modelname, direction_str[0]);
		//	
		//		if (y_exist)
		//			diff_voxelization(basedir, modelname, direction_str[1]);
		//	
		//		if (z_exist)
		//			diff_voxelization(basedir, modelname, direction_str[2]);
		//	}
		//	
		//	/// =============================================
		//	/// Voxelize the blocked part
		//	/// count the number of voxels
		//	//
		//	// Read in files
		//	std::string slice_compo_file = basedir + "/" + modelname + "_blocked_slice_map.txt";
		//	std::vector<int> slice_compo_info;
		//	Eigen::Vector3d slice_dir;
		//	
		//	read_slice_compo_info(slice_compo_file, slice_compo_info, slice_dir);
		//	
		//	std::cout << "Slice dir: " << slice_dir.transpose() << std::endl;
		//	
		//	double voxel_size = model_bb_diagonal * accuracy;
		//	double thickness = model_bb_diagonal * percentage;
		//	std::cout << "Voxel size: " << voxel_size << std::endl;
		//	std::cout << "Thickness: " << thickness << std::endl;
		//	double voxel_count = 0;
		//	
		//	for (int i = 0; i < slice_compo_info.size(); i++)
		//	//for (int i = 0; i < 1; i++)
		//	{
		//		std::cout << "Slice: " << i << std::endl;
		//		int n_slice_compo = slice_compo_info[i];
		//		for (int j = 0; j < n_slice_compo; j++)
		//		{
		//			std::string compo_file = basedir + "/" + modelname + "_blocked_slice_" + std::to_string(i) + "_compo_" + std::to_string(j) + ".obj";
		//			std::cout << "Voxelize blocked component: " << compo_file << std::endl;
		//	
		//			Eigen::MatrixXd V_compo;
		//			Eigen::MatrixXi F_compo;
		//	
		//			igl::readOBJ(compo_file, V_compo, F_compo);
		//	
		//			voxel_count += voxelize(i, j, voxel_size, thickness, slice_dir, V_compo, F_compo, basedir, modelname);
		//		}
		//		std::cout << std::endl;
		//	}
		//	
		//	std::cout << "Occluded voxels count: " << voxel_count << std::endl;
		//}



		if (compose)
		{
			std::vector<std::string> count;
			count.push_back("0030");
			count.push_back("0042");
			count.push_back("0058");
			count.push_back("0092");
			

			std::string new_folder = fs_utils::joinPath(basedir, "aligned_new");
			fs_utils::createFolder(new_folder);

			std::string debug_folder = fs_utils::joinPath(basedir, "aligned_new_debug");
			fs_utils::createFolder(debug_folder);

			for (int i = 0; i < count.size(); i++)
			{
				std::string new_folder1 = fs_utils::joinPath(new_folder, count.at(i));
				fs_utils::createFolder(new_folder1);

				std::string debug_folder1 = fs_utils::joinPath(debug_folder, count.at(i));
				fs_utils::createFolder(debug_folder1);
			}


			// Read directions
			std::string dir_file = basedir + "/" + modelname + "_dirs.txt";
			std::vector<Eigen::Vector3d> selected_dirs;

			std::fstream f(dir_file);
			std::string line;
			while (std::getline(f, line))
			{
				std::stringstream s(line);
				std::string segment;
				std::vector<std::string> seglist;

				while (std::getline(s, segment, ' '))
				{
					seglist.push_back(segment);
				}

				Eigen::Vector3d selected_dir;
				for (int i = 2; i < seglist.size(); i++)
				{
					double value = std::stod(seglist.at(i));
					selected_dir[i - 2] = value;
				}

				selected_dirs.push_back(selected_dir);
			}


			std::vector<Eigen::MatrixXd> Vs;
			std::vector<Eigen::MatrixXi> Fs;

			for (int j = 0; j < count.size(); j++)
			{
				for (int i = 0; i < selected_dirs.size(); i++)
				//for (int i = 0; i < 1; i++)
				{
					std::string f1 = basedir + "/part" + std::to_string(i) + "/" + count.at(j) + "/dhf_obj_01000000_0.obj";
					std::string f2 = basedir + "/part" + std::to_string(i) + "/" + count.at(j) + "/dhf_obj_01000000_1.obj";

					if (is_file_exist(f1) && is_file_exist(f2))
					{
						Eigen::MatrixXd V1, V2;
						Eigen::MatrixXi F1, F2;
						igl::readOBJ(f1, V1, F1);
						igl::readOBJ(f2, V2, F2);

						// Remove extra
						Eigen::MatrixXd new_V1, new_V2;
						Eigen::MatrixXi new_F1_inverse, new_F2;

						remove_extra2(V2, F2, V1, F1, new_V2, new_F2, new_V1, new_F1_inverse);

						// Flip V1 face orientation
						Eigen::MatrixXi new_F1;
						flip_face_orientation(new_F1_inverse, new_F1);

						std::string new_f1_removed = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_0_no_outside.obj";
						std::string new_f2_removed = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_1_no_outside.obj";
						igl::writeOBJ(new_f1_removed, new_V1, new_F1);
						igl::writeOBJ(new_f2_removed, new_V2, new_F2);


						// Remove orthogonal
						Eigen::MatrixXd V1_removed_orthogonal, V2_removed_orthogonal;
						Eigen::MatrixXi F1_removed_orthogonal, F2_removed_orthogonal;
						remove_orthogonal_faces(new_V1, new_F1, V1_removed_orthogonal, F1_removed_orthogonal);
						remove_orthogonal_faces(new_V2, new_F2, V2_removed_orthogonal, F2_removed_orthogonal);
						
						new_f1_removed = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_0_no_orthogonal.obj";
						new_f2_removed = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_1_no_orthogonal.obj";
						igl::writeOBJ(new_f1_removed, V1_removed_orthogonal, F1_removed_orthogonal);
						igl::writeOBJ(new_f2_removed, V2_removed_orthogonal, F2_removed_orthogonal);


						// Get rotation matrix
						Eigen::Vector3d dir = selected_dirs.at(i);
						Eigen::Vector3d z(0.0, 0.0, 1.0);

						Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

						double dot_product = dir.dot(z);
						if (dot_product != 1.0 && dot_product != -1.0)
						{
							Eigen::Vector3d u = dir.cross(z);
							u.normalize();
							double theta = acos(dir.dot(z));
							get_rotation_m(u, theta, rotation);
						}

						// Rotate no outside
						Eigen::MatrixXd new_V1_rotated, new_V2_rotated;
						new_V1_rotated = new_V1 * rotation;
						new_V2_rotated = new_V2 * rotation;

						std::string new_f1 = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_0_no_outside_aligned.obj";
						std::string new_f2 = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_1_no_outside_aligned.obj";
						igl::writeOBJ(new_f1, new_V1_rotated, new_F1);
						igl::writeOBJ(new_f2, new_V2_rotated, new_F2);


						// Rotate no orthogonal
						Eigen::MatrixXd V1_removed_orthogonal_rotated, V2_removed_orthogonal_rotated;
						V1_removed_orthogonal_rotated = V1_removed_orthogonal * rotation;
						V2_removed_orthogonal_rotated = V2_removed_orthogonal * rotation;


						new_f1 = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_0_no_orthogonal_aligned.obj";
						new_f2 = debug_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_1_no_orthogonal_aligned.obj";
						igl::writeOBJ(new_f1, V1_removed_orthogonal_rotated, F1_removed_orthogonal);
						igl::writeOBJ(new_f2, V2_removed_orthogonal_rotated, F2_removed_orthogonal);

						
						if (i == 0)
						{
							// Fill the gap
							Eigen::MatrixXd V_fill_gap;
							Eigen::MatrixXi F_fill_gap;

							fill_gap(new_V1_rotated, new_F1, new_V2_rotated, new_F2, V_fill_gap, F_fill_gap);

							std::string dir1_f = new_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000_filled.obj";
							igl::writeOBJ(dir1_f, V_fill_gap, F_fill_gap);
						}

						Eigen::MatrixXd V_union;
						Eigen::MatrixXi F_union;

						std::vector<Eigen::MatrixXd> all_V;
						std::vector<Eigen::MatrixXi> all_F;
						all_V.push_back(V1_removed_orthogonal_rotated);
						all_V.push_back(V2_removed_orthogonal_rotated);
						all_F.push_back(F1_removed_orthogonal);
						all_F.push_back(F2_removed_orthogonal);
						
						combine_meshes(all_V, all_F, V_union, F_union);
						
						std::string all_f = new_folder + "/" + count.at(j) + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_01000000.obj";
						igl::writeOBJ(all_f, V_union, F_union);


						//Eigen::VectorXi new_faces_union;
						//// Get the union
						//igl::copyleft::cgal::mesh_boolean(
						//	new_V1_rotated, new_F1,
						//	new_V2_rotated, new_F2,
						//	igl::MeshBooleanType::MESH_BOOLEAN_TYPE_UNION,
						//	V_union, F_union, new_faces_union);


						Vs.push_back(V_union);
						Fs.push_back(F_union);
					}
				}


				// Combine all meshes
				Eigen::MatrixXd cur_V = Vs.at(0);
				Eigen::MatrixXi cur_F = Fs.at(0);

				for (int i = 1; i < Vs.size(); i++)
				{
					Eigen::MatrixXd V_combine;
					Eigen::MatrixXi F_combine;

					combine_two_meshes(cur_V, cur_F, Vs.at(i), Fs.at(i), V_combine, F_combine);

					std::string prefix = "_part";
					for (int k = 0; k <= i; k++)
					{
						prefix += std::to_string(k) + "_";
					}
					std::string all_f = new_folder + "/" + count.at(j) + "/" + modelname + prefix + "dhf_obj_01000000_combined.obj";
					igl::writeOBJ(all_f, V_combine, F_combine);

					cur_V = V_combine;
					cur_F = F_combine;
				}

				Vs.clear();
				Fs.clear();


				//printf("Intersecting ----------->\n");
				//
				//Eigen::MatrixXd cur_V = Vs.at(0);
				//Eigen::MatrixXi cur_F = Fs.at(0);
				//for (int i = 1; i < Vs.size(); i++)
				//{
				//	Eigen::MatrixXd V = Vs.at(i);
				//	Eigen::MatrixXi F = Fs.at(i);
				//
				//	// Get the intersection
				//	Eigen::MatrixXd V_intersect;
				//	Eigen::MatrixXi F_intersect;
				//	Eigen::VectorXi new_faces_intersect;
				//
				//	igl::copyleft::cgal::mesh_boolean(
				//		cur_V, cur_F,
				//		V, F,
				//		igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
				//		V_intersect, F_intersect, new_faces_intersect);
				//
				//	std::string intersect_f = new_folder + "/" + modelname + "_intersect_" + std::to_string(i) + ".obj";
				//	igl::writeOBJ(intersect_f, V_intersect, F_intersect);
				//
				//	cur_V = V_intersect;
				//	cur_F = F_intersect;
				//}
			
			}
		}


		if (simple_compose)
		{
			std::string new_folder = fs_utils::joinPath(basedir, "aligned_removed_new");
			fs_utils::createFolder(new_folder);


			std::string f1 = basedir + "/dhf_obj_00100000_0.obj";
			std::string f2 = basedir + "/dhf_obj_00100000_1.obj";

			Eigen::MatrixXd V1, V2;
			Eigen::MatrixXi F1, F2;
			igl::readOBJ(f1, V1, F1);
			igl::readOBJ(f2, V2, F2);

			// Remove extra
			Eigen::MatrixXd new_V1, new_V2;
			Eigen::MatrixXi new_F1_inverse, new_F2;
			//remove_extra(V1, F1, new_V1, new_F1);
			//remove_extra(V2, F2, new_V2, new_F2);

			remove_extra2(V2, F2, V1, F1, new_V2, new_F2, new_V1, new_F1_inverse);

			// Flip V1 face orientation
			//Eigen::MatrixXi new_F1;
			//flip_face_orientation(new_F1_inverse, new_F1);

			Eigen::MatrixXi new_F2_flipped;
			flip_face_orientation(new_F2, new_F2_flipped);

			std::string new_f1_removed = new_folder + "/dhf_obj_00100000_0_remove.obj";
			std::string new_f2_removed = new_folder + "/dhf_obj_00100000_1_remove.obj";
			//export_points_simple(new_V1, new_f1_removed);
			//export_points_simple(new_V2, new_f2_removed);
			//igl::writeOBJ(new_f1_removed, new_V1, new_F1);
			//igl::writeOBJ(new_f2_removed, new_V2, new_F2);

			igl::writeOBJ(new_f1_removed, new_V1, new_F1_inverse);
			igl::writeOBJ(new_f2_removed, new_V2, new_F2_flipped);

			// Get the union
			Eigen::MatrixXd V_union;
			Eigen::MatrixXi F_union;
			Eigen::VectorXi new_faces_union;

			// Fill the gap
			//fill_gap(new_V1, new_F1, new_V2, new_F2, V_union, F_union);
			fill_gap(new_V1, new_F1_inverse, new_V2, new_F2_flipped, V_union, F_union);

			std::string union_f = new_folder + "/dhf_obj_00100000_union.obj";
			igl::writeOBJ(union_f, V_union, F_union);
		}


		if (remove_orthogonal)
		{
			std::string new_folder = fs_utils::joinPath(basedir, "remove_orthogonal");
			fs_utils::createFolder(new_folder);

			std::string f(argv[1]);

			Eigen::MatrixXd V;
			Eigen::MatrixXi F;
			igl::readOBJ(f, V, F);

			Eigen::MatrixXd N;
			igl::per_face_normals(V, F, N);

			Eigen::Vector3d axis(0.0, 0.0, 1.0);

			std::vector<int> left_faces;
			for (int i = 0; i < F.rows(); i++)
			{

				Eigen::Vector3d n = N.row(i);
				double dot_product = n.dot(axis);
				double angle_radian = acos(dot_product);
				double angle = angle_radian * (180.0 / M_PI);

				// Debugging
				/*
				if (i == 204935)
				{
					printf("Stop!Debug!\n");

					Eigen::Vector3i tri = F.row(i);
					printf("tri: (%d, %d, %d)\n", tri.x(), tri.y(), tri.z());
					printf("normals: (%f, %f, %f)\n", n.x(), n.y(), n.z());
					printf("dot product: %f\n", dot_product);
					printf("angle: %f\n", angle);

					Eigen::Vector3d normal;
					get_tri_normal(i, V, F, normal);
					double dot_product2 = normal.dot(axis);

					printf("normals: (%f, %f, %f)\n", normal.x(), normal.y(), normal.z());
					printf("dot product: %f\n", dot_product2);

					double angle_radian2 = acos(dot_product2);
					double angle2 = angle_radian2 * (180.0 / M_PI);
					printf("angle: %f\n", angle2);
				}
				*/


				if (std::abs(angle - 90.0) < 5.0)
				{
					continue;
				}
				else
				{
					left_faces.push_back(i);
				}
			}


			// Export
			FILE *model_file;
			std::string file_name = new_folder + "/" + modelname + "_no_orthogonal.obj";
			model_file = fopen(file_name.c_str(), "w");

			std::vector<Eigen::Vector3d> Vs;
			std::vector<Eigen::Vector3i> Fs;

			std::map<int, int> old_V_to_new_V;

			for (int f = 0; f < left_faces.size(); f++)
			{
				int f_idx = left_faces.at(f);
				Eigen::VectorXi face = F.row(f_idx);

				int old_v1_idx = face[0];
				int old_v2_idx = face[1];
				int old_v3_idx = face[2];

				Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
				Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
				Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

				if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
				{
					Vs.push_back(v1);
					int new_v1_idx = Vs.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}

				if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
				{
					Vs.push_back(v2);
					int new_v2_idx = Vs.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}

				if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
				{
					Vs.push_back(v3);
					int new_v3_idx = Vs.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
				}


				Eigen::Vector3i tri;
				tri[0] = old_V_to_new_V.at(old_v1_idx);
				tri[1] = old_V_to_new_V.at(old_v2_idx);
				tri[2] = old_V_to_new_V.at(old_v3_idx);

				Fs.push_back(tri);
			}

			if (model_file)
			{
				// Write V
				for (int i = 0; i < Vs.size(); i++)
				{
					Eigen::Vector3d v = Vs.at(i);
					fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
				}

				// Write F
				for (int i = 0; i < Fs.size(); i++)
				{
					Eigen::Vector3i f = Fs.at(i);
					fprintf(model_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
				}

				fclose(model_file);
			}
			else
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;

		}


		if (remove_more)
		{
			std::string new_folder = fs_utils::joinPath(basedir, "aligned_removed_more");
			fs_utils::createFolder(new_folder);

			std::string debug_folder = fs_utils::joinPath(basedir, "aligned_removed_more_debug");
			fs_utils::createFolder(debug_folder);


			std::string dir_file = basedir + "/" + modelname + "_dirs.txt";
			std::vector<Eigen::Vector3d> selected_dirs;

			std::fstream f(dir_file);
			std::string line;
			while (std::getline(f, line))
			{
				std::stringstream s(line);
				std::string segment;
				std::vector<std::string> seglist;

				while (std::getline(s, segment, ' '))
				{
					seglist.push_back(segment);
				}

				Eigen::Vector3d selected_dir;
				for (int i = 2; i < seglist.size(); i++)
				{
					double value = std::stod(seglist.at(i));
					selected_dir[i - 2] = value;
				}

				selected_dirs.push_back(selected_dir);
			}

			std::vector<Eigen::MatrixXd> Vs;
			std::vector<Eigen::MatrixXi> Fs;


			/*
			for (int i = 0; i < selected_dirs.size(); i++)
			{
				std::string f1 = basedir + "/part" + std::to_string(i) + "_output/0128/dhf_obj_00100000_0.obj";
				std::string f2 = basedir + "/part" + std::to_string(i) + "_output/0128/dhf_obj_00100000_1.obj";

				Eigen::MatrixXd V1, V2;
				Eigen::MatrixXi F1, F2;
				igl::readOBJ(f1, V1, F1);
				igl::readOBJ(f2, V2, F2);


				// Remove extra outside
				Eigen::MatrixXd new_V1, new_V2;
				Eigen::MatrixXi new_F1_inverse, new_F2;
				//remove_extra(V1, F1, new_V1, new_F1);
				//remove_extra(V2, F2, new_V2, new_F2);

				remove_extra2(V2, F2, V1, F1, new_V2, new_F2, new_V1, new_F1_inverse);

				// Flip V1 face orientation
				Eigen::MatrixXi new_F1;
				flip_face_orientation(new_F1_inverse, new_F1);

				std::string new_f1_removed = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_0_no_outside.obj";
				std::string new_f2_removed = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_1_no_outside.obj";
				//export_points_simple(new_V1, new_f1_removed);
				//export_points_simple(new_V2, new_f2_removed);
				//igl::writeOBJ(new_f1_removed, new_V1, new_F1);
				//igl::writeOBJ(new_f2_removed, new_V2, new_F2);


				// Remove the orthogonal faces
				Eigen::MatrixXd V1_removed_orthogonal, V2_removed_orthogonal;
				Eigen::MatrixXi F1_removed_orthogonal, F2_removed_orthogonal;
				remove_orthogonal_faces(new_V1, new_F1, V1_removed_orthogonal, F1_removed_orthogonal);
				remove_orthogonal_faces(new_V2, new_F2, V2_removed_orthogonal, F2_removed_orthogonal);

				new_f1_removed = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_0_no_orthogonal.obj";
				new_f2_removed = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_1_no_orthogonal.obj";
				//igl::writeOBJ(new_f1_removed, V1_removed_orthogonal, F1_removed_orthogonal);
				//igl::writeOBJ(new_f2_removed, V2_removed_orthogonal, F2_removed_orthogonal);


				// Get rotation matrix
				Eigen::Vector3d dir = selected_dirs.at(i);
				Eigen::Vector3d z(0.0, 0.0, 1.0);

				Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

				double dot_product = dir.dot(z);
				if (dot_product != 1.0 && dot_product != -1.0)
				{
					Eigen::Vector3d u = dir.cross(z);
					u.normalize();
					double theta = acos(dir.dot(z));
					get_rotation_m(u, theta, rotation);
				}

				Eigen::MatrixXd new_V1_rotated, new_V2_rotated;
				new_V1_rotated = new_V1 * rotation;
				new_V2_rotated = new_V2 * rotation;


				Eigen::MatrixXd V1_removed_orthogonal_rotated, V2_removed_orthogonal_rotated;
				V1_removed_orthogonal_rotated = V1_removed_orthogonal * rotation;
				V2_removed_orthogonal_rotated = V2_removed_orthogonal * rotation;


				std::string new_f1 = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_0_no_outside_rotated.obj";
				std::string new_f2 = debug_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_1_no_outside_rotated.obj";
				//igl::writeOBJ(new_f1, new_V1_rotated, new_F1);
				//igl::writeOBJ(new_f2, new_V2_rotated, new_F2);


				new_f1 = new_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_0_no_outside_orthogonal_rotated.obj";
				new_f2 = new_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_1_no_outside_orthogonal_rotated.obj";
				//igl::writeOBJ(new_f1, V1_removed_orthogonal_rotated, F1_removed_orthogonal);
				//igl::writeOBJ(new_f2, V2_removed_orthogonal_rotated, F2_removed_orthogonal);

				Eigen::MatrixXd new_V;
				Eigen::MatrixXi new_F;
				int total_V = V1_removed_orthogonal_rotated.rows() + V2_removed_orthogonal_rotated.rows();
				int total_F = F1_removed_orthogonal.rows() + F2_removed_orthogonal.rows();

				new_V.resize(total_V, 3);
				new_F.resize(total_F, 3);

				int v_count = 0, f_count = 0;
				for (int v = 0; v < V1_removed_orthogonal_rotated.rows(); v++)
				{
					new_V.row(v_count) = V1_removed_orthogonal_rotated.row(v);
					v_count += 1;
				}
				for (int v = 0; v < V2_removed_orthogonal_rotated.rows(); v++)
				{
					new_V.row(v_count) = V2_removed_orthogonal_rotated.row(v);
					v_count += 1;
				}
				for (int f = 0; f < F1_removed_orthogonal.rows(); f++)
				{
					new_F.row(f_count) = F1_removed_orthogonal.row(f);
					f_count += 1;
				}
				for (int f = 0; f < F2_removed_orthogonal.rows(); f++)
				{
					Eigen::Vector3i new_face;
					new_face(0) = F2_removed_orthogonal.row(f).x() + V1_removed_orthogonal_rotated.rows();
					new_face(1) = F2_removed_orthogonal.row(f).y() + V1_removed_orthogonal_rotated.rows();
					new_face(2) = F2_removed_orthogonal.row(f).z() + V1_removed_orthogonal_rotated.rows();
					new_F.row(f_count) = new_face;
					f_count += 1;
				}

				Vs.push_back(new_V);
				Fs.push_back(new_F);

				std::string new_f = new_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_combine_no_outside_orthogonal.obj";
				igl::writeOBJ(new_f, new_V, new_F);
			}
			*/

			
			for (int i = 0; i < selected_dirs.size(); i++)
			{
				std::string file = new_folder + "/" + modelname + "_part" + std::to_string(i) + "_dhf_obj_00100000_combine_no_outside_orthogonal.obj";

				Eigen::MatrixXd V;
				Eigen::MatrixXi F;
				igl::readOBJ(file, V, F);

				Vs.push_back(V);
				Fs.push_back(F);
			}

			
			// Remove more faces
			Eigen::MatrixXd V_new;
			Eigen::MatrixXi F_new;
			remove_more_faces(selected_dirs, Vs, Fs, V_new, F_new);

			std::string new_f = new_folder + "/" + modelname + "_dhf_obj_00100000_no_orthogonal_more.obj";
			igl::writeOBJ(new_f, V_new, F_new);
		}


		if (check_area)
		{
			/// Check GC area
			/*
			std::string mtl_file = basedir + "/blocks_new_greedy/" + modelname + ".mtl";
			std::string gc_file = basedir + "/blocks_new_greedy/" + modelname + "_dirs.obj";

			std::vector<std::string> dirs;

			// Read how many parts
			std::string line;
			std::ifstream mtlF(mtl_file);
			if (mtlF.is_open())
			{
				while (getline(mtlF, line))
				{
					int idx = line.find(" ");

					std::string prev_str = line.substr(0, idx);
					std::string dir_str = line.substr(idx + 1, line.length());

					if (prev_str == "newmtl")
						dirs.push_back(dir_str);
				}
				mtlF.close();
			}

			for (int i = 0; i < dirs.size(); i++)
			{
				printf("dir: %s\n", dirs.at(i));
			}


			std::vector<std::string> F_dirs;

			// Read file
			std::ifstream objF(gc_file);
			if (objF.is_open())
			{
				while (getline(objF, line))
				{
					int idx = line.find(" ");

					std::string prev_str = line.substr(0, idx);
					if (prev_str == "mtllib")
					{
						continue;
					}
					else if (prev_str == "v")
					{
						//std::string data = line.substr(idx + 1, line.length());
						//
						//std::stringstream ss(data);
						//float x, y, z;
						//ss >> x >> y >> z;
						//
						//Eigen::Vector3d v;
						//v.x() = x;
						//v.y() = y;
						//v.z() = z;
						//
						//Vs.push_back(v);

						continue;
					}
					else if (prev_str == "usemtl")
					{
						std::string dir_str = line.substr(idx + 1, line.length());
						F_dirs.push_back(dir_str);

						getline(objF, line);
						int idx = line.find(" ");
						
						std::string prev_str = line.substr(0, idx);
						if (prev_str == "f")
						{
							//std::string data = line.substr(idx + 1, line.length());
							//
							//std::stringstream ss(data);
							//int v1, v2, v3;
							//ss >> v1 >> v2 >> v3;
							//
							//Eigen::Vector3i f;
							//f.x() = v1 - 1;
							//f.y() = v2 - 1;
							//f.z() = v3 - 1;
							//
							//Fs.push_back(f);

							continue;
						}
					}
				}

				objF.close();
			}


			printf("#f_dirs: %d\n", F_dirs.size());

			double total_area = 0.0;
			std::vector<double> separate_areas(dirs.size(), 0.0);
			std::vector<int> face_counts(dirs.size(), 0);
			//separate_areas.resize(dirs.size(), 0.0);
			//face_counts.resize(dirs.size(), 0);

			for (int i = 0; i < F_dirs.size(); i++)
			{
				std::string dir_str = F_dirs.at(i);
				double f_area = areas(i);
				
				total_area += f_area;

				for (int d = 0; d < dirs.size(); d++)
				{
					std::string a_dir = dirs.at(d);
					if (dir_str == a_dir)
					{
						separate_areas.at(d) += f_area;
						face_counts.at(d) += 1;
					}
				}
			}

			std::string area_file = basedir + "/" + modelname + "_area.txt";
			std::ofstream areaF(area_file);
			if (areaF.is_open())
			{
				areaF << "total area: " << total_area << "\n";
				printf("total area: %f\n", total_area);

				for (int i = 0; i < separate_areas.size(); i++)
				{
					double percentage = separate_areas.at(i) / total_area * 100.0;
					areaF << "dir " << dirs.at(i) << " - faces: "<< face_counts.at(i) << ", area: " << separate_areas.at(i) << ", percentage: " << percentage << ", total area: " << total_area << "\n";
					printf("dir %s - faces: %d, area: %f, percentage %f\n", dirs.at(i), face_counts.at(i), separate_areas.at(i), percentage);
				}

				areaF.close();
			}
			*/


			/// ===========================================================================
			/// Ray tracing
			printf("Occlusion test for entire model for all directions ----------->\n");

			double occlusion_test_thickness = 100000.0;  // No slice thickness limitation
			printf("  Thickness used for occlusion test: %f\n", occlusion_test_thickness);
			printf("  #dirs: %d\n", slicing_dirs.size());

			Eigen::MatrixXi F_accessibility;
			Eigen::MatrixXd hit_pos_distances;
			Eigen::MatrixXd hit_neg_distances;

			occlusion_test_model(
				slicing_dirs,
				V_model, F_model, areas,
				ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
				F_accessibility,
				hit_pos_distances,
				hit_neg_distances);
			printf("  Finish occlusion test!\n\n");


			/// ===========================================================================
			/// Collect total_area

			// Record the number of dirs that are not accessible for that face
			std::vector<int> non_accessible_dirs_per_face;
			double avg_non_accessible_dirs = get_num_dir_face(
				F_accessibility,
				slicing_dirs,
				non_accessible_dirs_per_face,
				V_model, F_model,
				basedir, modelname);

			double total_area = 0.0;
			std::vector<int> all_blocked_faces;
			for (int f_idx = 0; f_idx < non_accessible_dirs_per_face.size(); f_idx++)
			{
				if (non_accessible_dirs_per_face.at(f_idx) == slicing_dirs.size())
				{
					all_blocked_faces.push_back(f_idx);
				}
				else
				{
					total_area += (0.5 * areas[f_idx]);
				}
			}
			
			// Export the visible faces
			std::string visible_surface = basedir + "/blocks_new_greedy/" + modelname + "_visible_surface.obj";
			export_visible_surface(V_model, F_model, all_blocked_faces, visible_surface);

			
			std::string mtl_file = basedir + "/blocks_new_greedy/" + modelname + ".mtl";

			std::vector<std::string> dirs;
			std::vector<double> part_areas;

			// Read how many parts
			std::string line;
			std::ifstream mtlF(mtl_file);
			if (mtlF.is_open())
			{
				while (getline(mtlF, line))
				{
					int idx = line.find(" ");

					std::string prev_str = line.substr(0, idx);
					std::string dir_str = line.substr(idx + 1, line.length());

					if (prev_str == "newmtl")
						dirs.push_back(dir_str);
				}
				mtlF.close();
			}

			for (int i = 0; i < dirs.size(); i++)
			{
				printf("dir: %s\n", dirs.at(i));
			}

			double cur_total_part_area = 0.0;
			part_areas.resize(dirs.size());
			for (int i = 0; i < dirs.size(); i++)
			{
				std::string part_file = basedir + "/blocks_new_greedy/" + modelname + "_level_" + std::to_string(i) + "_dir_" + dirs.at(i) + "_hole.obj";
				printf("part file name: %s\n", part_file.c_str());
				
				Eigen::MatrixXd part_V;
				Eigen::MatrixXi part_F;
				igl::readOBJ(part_file, part_V, part_F);

				Eigen::VectorXd part_area;
				igl::doublearea(part_V, part_F, part_area);

				double total_part_surface_area = 0.0;
				for (int f = 0; f < part_F.rows(); f++)
				{
					total_part_surface_area += (0.5 * part_area(f));
				}

				double actual_part_surface_area = total_part_surface_area - cur_total_part_area;
				part_areas.at(i) = actual_part_surface_area;

				cur_total_part_area += actual_part_surface_area;
			}
			
			std::string area_file = basedir + "/" + modelname + "_area.txt";
			std::ofstream areaF(area_file);
			if (areaF.is_open())
			{
				for (int i = 0; i < part_areas.size(); i++)
				{
					double percentage = part_areas.at(i) / total_area * 100.0;
					areaF << "dir " << dirs.at(i) << " - area: " << part_areas.at(i) << ", percentage: " << percentage << ", total area: " << total_area << "\n";
					printf("dir %s - area: %f, percentage: %f, total_area: %f \n", dirs.at(i), part_areas.at(i), percentage, total_area);
				}

				areaF.close();
			}

		}
	

		if (sampling_points)
		{
			std::string sampled_points_file = basedir + "/" + modelname + "_points_10M.obj";
			std::string sampled_points_idx_file = basedir + "/" + modelname + "_points_10M_idx.txt";
			
			Eigen::MatrixXd points_V;
			Eigen::MatrixXi points_F;
			igl::readOBJ(sampled_points_file, points_V, points_F);

			std::vector<int> points_V_f_idx;
			std::ifstream idx_f(sampled_points_idx_file);
			int f;
			while (idx_f >> f)
			{
				points_V_f_idx.push_back(f);
			}
			printf("first f_idx: %d\n", points_V_f_idx.at(0));

			int total_sampled_points = V_model.rows() + points_V.rows();
			
			printf("# V: %d\n", V_model .rows());
			printf("# sampled points: %d\n", points_V.rows());
			printf("# total sampled point: %d\n\n", total_sampled_points);
			
			Eigen::MatrixXd ray_points(total_sampled_points, 3);
			
			int ray_point_idx = 0;
			for (int i = 0; i < V_model.rows(); i++)
			{
				ray_points.row(ray_point_idx) = V_model.row(i);
				ray_point_idx += 1;
			}
			for (int i = 0; i < points_V.rows(); i++)
			{
				ray_points.row(ray_point_idx) = points_V.row(i);
				ray_point_idx += 1;
			}


			Eigen::MatrixXd N_faces;
			igl::per_face_normals(V_model, F_model, N_faces);

			Eigen::MatrixXd N_vertices;
			compute_vertex_normal(V_model, F_model, areas, N_faces, N_vertices);

			// Sample dirctions
			std::vector<Eigen::Vector3d> ray_directions;
			sample_directions(51, ray_directions);
			Eigen::Vector3d x_axis(1.0, 0.0, 0.0);
			Eigen::Vector3d y_axis(0.0, 1.0, 0.0);
			ray_directions.push_back(x_axis);
			ray_directions.push_back(y_axis);

			printf("Sample ray directions: %d\n\n", ray_directions.size());

			/// ===========================================================================
			/// Ray tracing
			printf("Occlusion test ----------->\n");
			double offset = ray_offset * 0.1;
			printf("  ray offest: %f\n", offset);

			std::vector<int> non_visible_points;

			// Initialize embree
			igl::embree::EmbreeIntersector embree;
			embree.init(V_model.cast<float>(), F_model.cast<int>());

			std::vector<Eigen::Vector3d> vertices;
			std::vector<std::vector<int>> vertices_dirs;

			for (int r = 0; r < ray_points.rows(); r++)
			{
				bool added = false;
				
				std::vector<std::vector<int>> dir_num_hits;
				dir_num_hits.resize(ray_directions.size());

				for (int d = 0; d < ray_directions.size(); d++)
				{
					// Offset rays
					Eigen::RowVector3d ray_pos1;
					Eigen::RowVector3d ray_pos2;
					if (r < V_model.rows())
					{
						ray_pos1 = ray_points.row(r) + offset * N_vertices.row(r);
						ray_pos2 = ray_points.row(r) - offset * N_vertices.row(r);
					}
					else
					{
						int f_idx = points_V_f_idx.at((r - V_model.rows()));
						ray_pos1 = ray_points.row(r) + offset * N_faces.row(f_idx);
						ray_pos2 = ray_points.row(r) - offset * N_faces.row(f_idx);
					}

					//Eigen::RowVector3d ray_pos = ray_points.row(r);
					//Eigen::RowVector3d ray_pos = ray_points.row(r) + ray_offset * N_vertices.row(r);
					//vertices.push_back(ray_pos.transpose());

					Eigen::RowVector3d ray_dir = ray_directions.at(d).transpose();

					//Eigen::Vector3d end_point = ray_pos.transpose() + 10.0 * ray_dir.transpose();
					//vertices.push_back(end_point);

					std::vector<int> ray_hits;
					ray_hits.resize(4);

					std::vector<igl::Hit> hits;
					int num_hits;

					embree.intersectRay(ray_pos1.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
					ray_hits.at(0) = hits.size();

					hits.clear(); 
					num_hits = -1;
					embree.intersectRay(ray_pos2.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
					ray_hits.at(2) = hits.size();

					ray_dir = -1.0 * ray_dir;

					hits.clear();
					num_hits = -1;
					embree.intersectRay(ray_pos1.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
					ray_hits.at(1) = hits.size();

					hits.clear();
					num_hits = -1;
					embree.intersectRay(ray_pos2.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
					ray_hits.at(3) = hits.size();
					
					dir_num_hits.at(d) = ray_hits;
				}

				bool is_all_blocked = true;
				for (int d = 0; d < dir_num_hits.size(); d++)
				{
					std::vector<int> hits = dir_num_hits.at(d);
					if (hits.at(0) == 0 || hits.at(1) == 0 || hits.at(2) == 0 || hits.at(3) == 0)
					{
						is_all_blocked = false;
						break;
					}
				}

				if (added)
				{
					std::vector<int> dirs;
					for (int d = 0; d < dir_num_hits.size(); d++)
					{
						std::vector<int> hits = dir_num_hits.at(d);
						if (hits.at(0) == 0 || hits.at(2) == 0)
						{
							dirs.push_back(d);
						}
						if (hits.at(1) == 0 || hits.at(3) == 0)
						{
							dirs.push_back(-d);
						}	
					}

					vertices_dirs.push_back(dirs);
				}

				if (is_all_blocked)
				{
					non_visible_points.push_back(r);
				}
			}

			if (vertices.size() > 0)
			{
				std::string debug_file = basedir + "/" + modelname + "_rays.obj";
				FILE *debug_f;
				debug_f = fopen(debug_file.c_str(), "w");
				if (debug_f)
				{
					std::vector<std::pair<int, int>> lines;

					// Write V
					int v_idx = 0;
					for (int i = 0; i < vertices.size(); i++)
					{
						std::vector<int> dirs = vertices_dirs.at(i);
						if (dirs.size() > 0)
						{
							Eigen::Vector3d v = vertices.at(i);
							fprintf(debug_f, "v %f %f %f\n", v[0], v[1], v[2]);


							for (int d = 0; d < dirs.size(); d++)
							{
								Eigen::Vector3d end_point;
								if (dirs.at(d) >= 0)
								{
									end_point = v + 10.0 * ray_directions.at(dirs.at(d));
								}
								else
								{
									int dir_idx = -dirs.at(d);
									end_point = v - 10.0 * ray_directions.at(dir_idx);
								}

								fprintf(debug_f, "v %f %f %f\n", end_point[0], end_point[1], end_point[2]);

								lines.push_back(std::pair<int, int>(v_idx + 1, v_idx + d + 2));
							}

							v_idx += (dirs.size() + 1);
						}
					}

					// Write Line
					//for (int i = 0; i < ray_directions.size(); i++)
					//{
					//	fprintf(debug_f, "l %d %d\n", 1, i + 2);
					//}
					for (int i = 0; i < lines.size(); i++)
					{
						fprintf(debug_f, "l %d %d\n", lines.at(i).first, lines.at(i).second);
					}

					fclose(debug_f);
				}
			}


			// Output
			Eigen::MatrixXd new_points;
			int num_final_points = total_sampled_points - non_visible_points.size();
			printf("\n# final visible points: %d\n", num_final_points);
			
			new_points.resize(num_final_points, 3);
			
			std::vector<int> new_points_idx;
			new_points_idx.resize(num_final_points);

			int new_point_idx = 0;
			for (int r = 0; r < ray_points.rows(); r++)
			{
				if (std::find(non_visible_points.begin(), non_visible_points.end(), r) == non_visible_points.end())
				{
					new_points.row(new_point_idx) = ray_points.row(r);

					if (r < V_model.rows())
					{
						new_points_idx.at(new_point_idx) = r;
					}
					else
					{
						int f_idx = points_V_f_idx.at((r - V_model.rows()));
						new_points_idx.at(new_point_idx) = f_idx;
					}

					new_point_idx += 1;
				}
			}

			std::string new_points_file = basedir + "/" + modelname + "_points_10M_visible.obj";
			std::string new_points_idx_file = basedir + "/" + modelname + "_points_10M_visible_idx.txt";

			FILE *new_f, *new_idx_f;
			new_f = fopen(new_points_file.c_str(), "w");
			new_idx_f = fopen(new_points_idx_file.c_str(), "w");

			if (new_f && new_idx_f)
			{
				// Write V
				for (int i = 0; i < new_points.rows(); i++)
				{
					Eigen::Vector3d v = new_points.row(i);
					fprintf(new_f, "v %f %f %f\n", v[0], v[1], v[2]);

					fprintf(new_idx_f, "%d\n", new_points_idx.at(i));
				}

				fclose(new_f);
				fclose(new_idx_f);
			}
		}
	}

	unsigned long end_time = timeGetTime();
	unsigned long deltaTicks = end_time - start_time;
	printf("\ntime: %d\n", deltaTicks);
}
