#ifndef DEFINITION_H
#define DEFINITION_H

#include <random>
#include <unordered_map>

#define PRE_PROCESS_WATERLINE_GC_INPUT

#define radians(deg) ((deg) * M_PI  / 180.0)
#define degrees(rad) ((rad) * 180.0 / M_PI)

static Eigen::IOFormat OctaveFmt(Eigen::StreamPrecision, 0, ", ", ";\n", "", "", "[", "]");

// The direction of slices
enum AXIS {
	X = 0,
	Y,
	Z
};

enum ACCESSIBLE {
	POSITIVE,
	NEGATIVE,
	NEITHER,
	BOTH,
	EMPTY
};

static std::string axis_str[] = { "X", "Y", "Z" };
static std::string accessible_str[] = { "POSITIVE", "NEGATIVE", "NEITHER", "BOTH", "EMPTY" };
static std::vector<Eigen::Vector3d> axis_dirs = { 
	Eigen::Vector3d(1.0, 0.0, 0.0), 
	Eigen::Vector3d(0.0, 1.0, 0.0), 
	Eigen::Vector3d(0.0, 0.0, 1.0) };

static std::vector<Eigen::Vector3d> packing_dirs = {
	Eigen::Vector3d(0.0, -20.0, 0.0),
	Eigen::Vector3d(-20.0, 0.0, 0.0),
	Eigen::Vector3d(0.0, 1020.0, 0.0),
	Eigen::Vector3d(1020.0, 0.0, 0.0) };

static std::random_device rd;  // will be used to obtain a seed for the random number engine
static std::mt19937 gen(rd());  // standard mersenne_twister_engine seeded with rd()

static std::uniform_real_distribution<double> rand_num(0.0, 1.0);  // random number between [0, 1)

static const double PSI = sqrt(5.0) * 0.5 + 0.5;


struct SLICE_INFO
{
	int num_compo;

	// Record the number of voxels for each components
	std::vector<int> compo_2_voxels;

	// Record the surface area for each components
	// excludes the intersections faces
	std::vector<double> compo_2_areas;

	// Record the f_idx of cutting faces
	std::vector<std::vector<bool>> compo_2_cutting_faces;

	//// Determine if the slice is too thin to mill
	//std::vector<bool> compo_valid;
};


// Record all the slicing informations for a direction 
struct DIR_INFO
{	
	int dir_idx;

	int max_area_t_idx;

	int min_voxel_t_idx;

	Eigen::Matrix3d rotation;
	Eigen::Vector3d translation_near, translation_far;

	// Record all slice information for each t_idx
	// size = #t
	std::vector<std::vector<SLICE_INFO>> t_2_slice_infos;

	// Record for each t_idx, the total number of voxels
	std::vector<int> t_2_voxels;

	// Record for each t_idx, the continuous occlusion-free surface area
	std::vector<double> t_2_continuous_area;

	// record for each t_idx, the idx of continuous occlusion-free slices
	// e.g. 0, 0, 3, 4 => the continuous slices are [0], [3, 4]
	std::vector<std::vector<int>> t_2_continuous_slices;

	std::vector<std::vector<int>> t_2_partially_slices;
};


// Record cost per strip per direction
struct COST_INFO
{
	int dir_idx;
	int interval_idx;
	int interval_type;

	double cost;
};



#endif // !DEFINITION_H

