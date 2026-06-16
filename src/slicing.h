#ifndef SLICING_H
#define SLICING_H

#include <iostream>
#include <algorithm>
#include <unordered_set>

#include <igl/copyleft/cgal/mesh_boolean.h>
#include <igl/copyleft/cgal/convex_hull.h>
#include <igl/facet_components.h>
#include <igl/adjacency_list.h>
#include <igl/triangle_triangle_adjacency.h>
#include <igl/vertex_triangle_adjacency.h>
#include <igl/writeOBJ.h>
#include <igl/avg_edge_length.h>

#include "definition.h"
#include "occlusion_test.h"
#include "helper.h"
#include "voxelization.h"
#include "Timer.h"
#include "ray_intersect_embree.h"


extern double angle_threshold;
extern double local_maxima_angle_threshold;


/// ==================================================================
/// Create "stock" geometry
/// This is hard-coded after scaling the model to be inside cube
/// (0, 0, 0) - (100, 100, 100)
void create_slice_geometry(
	double thickness,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock
);



/// ==================================================================
/// Create default "stock" geometry
void create_default_slice_geometry(
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock
);



/// ==================================================================
/// Find the start point to cut
/// First move the stock to one of bounding box corner
/// Then move the stock to first intersection of the mesh
void get_transformation(
	double thickness,
	double box_size,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V_model,
	Eigen::MatrixXi & F_model,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	Eigen::Matrix3d & rotation,
	Eigen::Vector3d & translation_near,
	Eigen::Vector3d & translation_far,
	Eigen::Vector3d & closest_hit_near_pos,
	Eigen::Vector3d & closest_hit_far_pos
);



/// ==================================================================
/// Move up stock along slice direction by thickness
void move_stock_by_dir(
	double thickness,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V_stock
);



/// ==================================================================
/// Slice the model by direction vector
/// return the number of occluded voxels
int slice(
	int slice_level,
	int m_c_idx,
	int dir_idx,
	int t_idx,
	int slice_idx,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & current_V_model,
	Eigen::MatrixXi & current_F_model,
	std::vector<bool> & prev_cutting_face,
	Eigen::MatrixXd & current_V_stock,
	Eigen::MatrixXi & current_F_stock,
	double thickness,
	double voxel_size,
	double ray_offset,
	double degree_radian_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::string basedir,
	std::string modelname,
	std::vector<SLICE_INFO> & slice_infos
);



/// ==================================================================
/// Slice the model by direction vector
/// return the all slice information about that model
void slice_model(
	int slice_level,
	int m_c_idx,
	DIR_INFO & current_dir_info,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	double thickness,
	double voxel_size,
	double ray_offset,
	double degree_radian_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::string basedir,
	std::string modelname
);




/// ==================================================================
/// Output slices with selected d_idx and t_idx
void slice_model_t(
	int slice_level,
	int m_c_idx,
	int dir_idx,
	int t_idx,
	int num_slices,
	DIR_INFO & current_dir_info,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	double thickness,
	double voxel_size,
	double ray_offset,
	double degree_radian_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::string basedir,
	std::string modelname
);




/// ===================================================================
/// Calculate the surface area of consecutive occlusion-free slices
///    - e.g. [0, 0, 1, 3] => slice 0 (might has multiple connected components), 
///							  slice 1, slice 2, slice 3 are occlusion-free
void get_continuous_slices(
	int t_idx,
	double & max_continuous_area,
	std::vector<SLICE_INFO> & slice_infos,
	DIR_INFO & current_dir_info
);



/// ===================================================================
/// Remove the continuous occlusion-free slices from the model
/// for next slice level
void remove_continuous_slices(
	int slice_level,
	int m_c_idx,
	DIR_INFO & current_dir_info,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	double thickness,
	std::string basedir,
	std::string modelname,
	Eigen::MatrixXd & left_V,
	Eigen::MatrixXi & left_F,
	std::vector<bool> & left_cutting_faces,
	std::vector<std::tuple<int, int, int, int, int, int>> & final_slices
);




/// ==================================================================
/// Determine if a slice is too thin to mill
int is_thin_slice(
	int slice_idx,
	int n_slice,
	double thin_epsilon,
	double thickness,
	Eigen::Vector3d & slice_dir,
	Eigen::Vector3d & starting_trans,
	Eigen::MatrixXd & slice_V,
	Eigen::MatrixXi & slice_F,
	std::string slice_name,
	std::string basedir,
	std::string modelname
);



void is_thin_slice2(
	Eigen::Vector3d & slice_dir,
	double thin_epsilon,
	Eigen::Vector3d & near_pos,
	std::vector<std::pair<double, double>> & intervals,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_area,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<bool, bool>> & is_intervals_skinny,
	std::vector<std::pair<double, double>> & intervals_skinny_min_dis,
	std::vector<std::pair<double, double>> & intervals_skinny_max_dis,
	std::string basedir,
	std::string modelname
);



bool grow_skinny_slice2(
	double thin_epsilon,
	double thickness,
	std::vector<std::pair<double, double>> & old_interval,
	std::vector<std::pair<double, double>> & new_interval,
	std::vector<std::pair<bool, bool>> & is_intervals_skinny,
	std::vector<std::pair<double, double>> & intervals_skinny_min_dis,
	std::vector<std::pair<double, double>> & intervals_skinny_max_dis,
	std::vector<std::pair<int, int>> & interval_change_dir_from_last_step,
	std::vector<std::pair<int, int>> & new_interval_change_dir_from_last_step,
	std::string basedir,
	std::string modelname
);



void slice_by_interval(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	Eigen::Matrix3d & rot,
	Eigen::Vector3d & start_pos,
	Eigen::Vector3d & slice_dir,
	std::vector<std::pair<double, double>> & slice_intervals,
	std::vector<bool> & cutting_faces,
	std::vector<Eigen::MatrixXd> & vs,
	std::vector<Eigen::MatrixXi> & fs,
	std::vector<std::vector<bool>> & sub_cutting_faces,
	std::vector<int> & num_components,
	int block_idx,
	int dir_idx,
	std::string basedir,
	std::string modelname
);



/// ==================================================================
/// Linear search find the best cuts
bool find_cuts(
	double thickness,
	double thin_epsilon,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	std::vector<std::vector<int>> & adjVV,
	Eigen::MatrixXi & adjTT,
	std::vector<std::vector<int>> & adjVF,
	std::vector<std::vector<int>> & adjVFi,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & slice_dir,
	Eigen::Vector3d & near_hit_pos,
	Eigen::Vector3d & far_hit_pos,
	Eigen::Matrix3d & rot,
	int dir_idx,
	int block_idx,
	std::vector<std::pair<double, double>> & slice_intervals,
	std::string basedir,
	std::string modelname
);




/// ==================================================================
/// Find thin regions
void find_thin_intervals(
	double thin_epsilon,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	Eigen::MatrixXi & adjTT,
	std::vector<std::vector<int>> & adjVF,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & near_hit_pos,
	Eigen::Vector3d & far_hit_pos,
	Eigen::Vector3d & slice_dir,
	std::vector<std::pair<double, double>> & thin_intervals,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname
);



void find_special_points(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_vertices,
	std::vector<int> & internal_points,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & slice_dir_vec,
	Eigen::Vector3d & start,
	std::vector<int> & local_maximum,
	std::vector<int> & saddles,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname
);




void find_special_points2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_vertices,
	std::vector<int> & internal_points,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & slice_dir_vec,
	Eigen::Vector3d & start,
	std::vector<int> & local_maximum_points,
	std::vector<int> & saddle_points,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname
);




void find_special_points3(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_vertices,
	std::vector<int> & internal_points,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & slice_dir_vec,
	Eigen::Vector3d & start,
	std::vector<int> & local_maximum_points,
	std::vector<int> & saddle_points,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname
);





/// ==================================================================
/// Find forbidden regions
void find_forbidden_intervals(
	double thin_epsilon,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	Eigen::MatrixXi & adjTT,
	std::vector<std::vector<int>> & adjVF,
	std::vector<std::vector<int>> & adjVFi,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & start,
	Eigen::Vector3d & far_hit_pos,
	Eigen::Vector3d & slice_dir,
	std::vector<std::pair<double, double>> & thin_intervals,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname
);



void enumerate_all_cuts(
	int num_cuts,
	int num_open_intervals,
	std::vector<std::vector<int>> & num_cuts_in_interval
);



void heuristic_slicing(
	double thin_epsilon,
	double thickness,
	Eigen::Vector3d & slice_dir,
	std::vector<std::pair<double, double>> & slice_intervals,
	Eigen::Vector3d & hit_pos,
	Eigen::MatrixXd & V_block,
	Eigen::MatrixXi & F_block,
	Eigen::VectorXd & F_block_areas,
	std::vector<bool> & cutting_face,
	std::string & debug_folder,
	std::string & modelname
);







#endif // !SLICING_H

