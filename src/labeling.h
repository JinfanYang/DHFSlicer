#ifndef LABELING_H
#define LABELING_H

#include <graph_cut/GCoptimization.h>
#include <igl/triangle_triangle_adjacency.h>
#include <igl/per_face_normals.h>
#include <igl/facet_components.h>
#include <igl/edge_topology.h>

#include "occlusion_test.h"
#include "export.h"
#include "slicing.h"
#include "definition.h"

#include <set>
#include <unordered_set>
#include <unordered_map>


extern double angle_threshold;
extern double local_maxima_angle_threshold;


struct SmoothData
{
	SmoothData(const std::vector<Eigen::Vector3d> &dirs)
	: slice_dirs(dirs)
	{
	}

	// Data required by smooth function
	const std::vector<Eigen::Vector3d> &slice_dirs;
};


double s_smooth_func(int s1, int s2, int l1, int l2, void *ptr);


/// ==================================================================
/// Graph cut labeling
/// - label based on accessibility
void labeling(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & ranked_near,
	std::vector<int> & ranked_far,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc
);



/// ==================================================================
/// Graph cut labeling based on intervals
void labeling2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc,
	std::vector<int> & faces_labeled_dirs
);




/// ==================================================================
/// Graph cut labeling based on intervals
/// - per strip per direction
void labeling3_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	std::vector<COST_INFO> & ranked_dirs_strips_cost,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc,
	std::vector<int> & faces_labeled_dir
);




/// ==================================================================
/// Ranking the label based on how far it can go without 
/// encountering blocked areas
void rank_labels_by_dis(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double surface_area,
	std::vector<bool> & is_cutting_face,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<int> & ranked_near,
	std::vector<int> & ranked_far
);



int get_cost_dirs(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double area_tolerance,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<std::pair<int, double>> & ranked_dir_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	bool rounding,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);



int get_cost_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double area_tolerance,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);




void get_cost_dirs_grown(
	double thin_epsilon,
	double thickness,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<std::pair<int, double>> & ranked_dir_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	bool is_grow_remainder,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);




/// ===============================================================================
/// Grow the intervals to avoid skinny slices
void get_cost_stripes_grown(
	double thin_epsilon,
	double thickness,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	bool is_grow_remainder,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);



double get_overlapping_inaccessible_faces(
	int decompose_level,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<int> & faces_inaccessible_all_directions,
	std::vector<bool> & is_cutting_face,
	std::string basedir,
	std::string modelname
);




void grow_skinny_slice(
	double thin_epsilon,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	int dir_idx,
	Eigen::Vector3d & dir,
	Eigen::Vector3d & near_pos,
	Eigen::Vector3d & far_pos,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<double, double>> & blocked_interval,
	std::vector<std::pair<double, double>> & exposed_interval,
	std::vector<std::pair<double, double>> & new_blocked_interval,
	std::vector<std::pair<double, double>> & new_exposed_interval,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx
);



/// ==================================================================
/// Determine if a region is too thin
void is_thin_region(
	Eigen::Vector3d & slice_dir,
	double thin_epsilon,
	Eigen::Vector3d & near_pos,
	std::vector<std::pair<double, double>> & intervals,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_area,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<double, double>> & is_intervals_skinny,
	double total_surface_area,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx,
	int d_idx,
	int iteration,
	int check_grey_or_yellow
);



double get_num_dir_face(
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & face_num_non_accessible_dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname
);



void compute_cost_dirs(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> & faces_labeled_dir,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<COST_INFO> & ranked_dirs_stripe_cost,
	std::vector<bool> & is_cutting_face,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval
);



void compute_cost_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> & faces_labeled_dir,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<COST_INFO> & ranked_dirs_stripe_cost,
	std::vector<bool> & is_cutting_face,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval
);


#endif // !LABELING_H



