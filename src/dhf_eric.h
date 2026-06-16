#pragma once

#include <iostream>

#include <igl/boundary_loop.h>
#include <igl/doublearea.h>
#include <igl/octree.h>
#include <igl/knn.h>

#include "occlusion_test.h"
#include "labeling.h"
#include "slicing.h"


struct hit_info {
	double t;
	int tri_id;
};


struct ray_hit_count {
	int ray_hit0;
	int ray_hit1;
	int ray_hit2;
	int ray_hit3;
};


struct point3D {
	float x;
	float y;
	float z;

	int idx;

	int idx_sort;

	point3D()
	{
		x = 0.0;
		y = 0.0;
		z = 0.0;

		idx = -1;

		idx_sort = -1;
	}

	point3D(float in_x, float in_y, float in_z)
	{
		x = in_x;
		y = in_y;
		z = in_z;
	}

	point3D(float in_x, float in_y, float in_z, int in_idx)
	{
		x = in_x;
		y = in_y;
		z = in_z;

		idx = in_idx;
	}


	//bool operator < (const point3D& other) const
	//{
	//	if (x < other.x)
	//	{
	//		return true;
	//	}
	//	else if (x == other.x)
	//	{
	//		if (y < other.y)
	//		{
	//			return true;
	//		}
	//		else if (y == other.y)
	//		{
	//			if (z < other.z)
	//			{
	//				return true;
	//			}
	//			else
	//			{
	//				return false;
	//			}
	//		}
	//		else
	//		{
	//			return false;
	//		}
	//	}
	//	else
	//	{
	//		return false;
	//	}
	//}
};


struct idx_pair {
	int idx;
	int idx_sort;

	idx_pair()
	{
		idx = -1;
		idx_sort = -1;
	}

	idx_pair(int in_idx, int in_idx_sort)
	{
		idx = in_idx;
		idx_sort = in_idx_sort;
	}
};



double gaussian(double x, double mu, double sig);


bool normalize_model_center(
	double box_size,
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max
);



int get_dirs_cost_simple_with_stripe(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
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
	double area_tolerance,
	double avg_dir_count,
	int slice_level,  // record the slice level
	int model_compo_id,  // record the components from previous level
	std::string basedir,
	std::string modelname
);




int get_dirs_cost_simple(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<std::pair<int, double>> & ranked_dir_cost,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	double area_tolerance,
	double avg_dir_count,
	int slice_level,  // record the slice level
	int model_compo_id,  // record the components from previous level
	std::string basedir,
	std::string modelname
);



void labeling_new(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::string basedir,
	std::string modelname,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir
);




void labeling_new_simple(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::string basedir,
	std::string modelname,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir
);




void export_to_OBJ_simple(
	Eigen::MatrixXd & V,
	std::vector<int> &vertices,
	std::vector<Eigen::Vector3i> &faces,
	std::string & basedir,
	std::string & modelname
);



void export_points(
	Eigen::MatrixXd & V,
	std::vector<int> &vertices,
	std::string & basedir,
	std::string & modelname
);


void export_to_OBJ_GC(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & faces,
	std::string & basedir,
	std::string & modelname,
	std::string & mtlfile
);




void export_to_OBJ_dir(
	int dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::string & basedir,
	std::string & modelname,
	std::string & mtlfile
);



void check_regions(
	Eigen::MatrixXi & F_accessibility,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<std::pair<int, std::vector<int>>> & new_sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir
);



void decompoeDHF(
	std::vector<Eigen::Vector3d> & dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	double ray_offset,
	double n_samples_per_area_unit,
	double area_tolerance,
	double model_size,
	int slice_level,
	int model_compo_id,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);



void fill_holes(
	int dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new,
	std::string & basedir,
	std::string & modelname
);



bool fill_hole(
	Eigen::MatrixXd & V,
	std::vector<int> & boundary_points,
	std::vector<Eigen::Vector3i> & new_Fs
);



void remove_extra(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & new_V,
	Eigen::MatrixXi & new_F
);


void remove_extra2(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & new_V1,
	Eigen::MatrixXi & new_F1,
	Eigen::MatrixXd & new_V2,
	Eigen::MatrixXi & new_F2
);



void export_points_simple(
	Eigen::MatrixXd & V,
	std::string & file
);



void flip_face_orientation(
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & new_F
);



void fill_gap(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F
);


void remove_orthogonal_faces(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new
);



void remove_more_faces(
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::MatrixXd> & Vs,
	std::vector<Eigen::MatrixXi> & Fs,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new
);


void combine_meshes(
	std::vector<Eigen::MatrixXd> & Vs,
	std::vector<Eigen::MatrixXi> & Fs,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new
);


void combine_two_meshes(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new
);



void decompoeDHF2(
	std::vector<Eigen::Vector3d> & dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	double ray_offset,
	double n_samples_per_area_unit,
	double area_tolerance,
	double model_size,
	int slice_level,
	int model_compo_id,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);



int get_dirs_cost_simple2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<double> & dir_lengths,
	std::vector<std::pair<int, double>> & ranked_dir_cost,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	double area_tolerance,
	double avg_dir_count,
	int slice_level,  // record the slice level
	int model_compo_id,  // record the components from previous level
	std::string basedir,
	std::string modelname
);



void decompoeDHF3(
	std::vector<Eigen::Vector3d> & dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	double ray_offset,
	double n_samples_per_area_unit,
	double area_tolerance,
	double model_size,
	int slice_level,
	int model_compo_id,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);



void second_labeling_new_simple(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> &faces,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::string basedir,
	std::string modelname,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir
);



void simple_export_to_OBJ_GC_2nd(
	std::vector<int> & unique_labels,
	std::vector<int> & faces,
	std::vector<int> & face_labels,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string & basedir,
	std::string & modelname
);


void check_regions2(
	Eigen::MatrixXi & F_accessibility,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<std::pair<int, std::vector<int>>> & new_sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir
);


// Greedy algorithm for choosing directions
void greedy_selecting(
	std::vector<Eigen::Vector3d> & dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	double ray_offset,
	double n_samples_per_area_unit,
	double area_tolerance,
	double model_size,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);



int get_dirs_cost_simple_new(
	std::vector<int> & left_faces,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<double> & dir_lengths,
	std::vector<std::pair<int, double>> & ranked_dir_cost,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	double area_tolerance,
	double avg_dir_count,
	int level,  // record the slice level
	std::string basedir,
	std::string modelname
);


void export_visible_surface(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & all_blocked_faces,
	std::string &filename
);


void check_visible_points(
	std::string sampled_points_file,
	std::string sampled_points_idx_file,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	std::vector<Eigen::Vector3d> & ray_directions,
	double ray_offset,
	std::vector<point3D> & visible_points,
	std::vector<std::vector<ray_hit_count>> & visible_points_hits,
	std::vector<int> & visible_points_tris,
	std::vector<Eigen::Vector3d> & visible_points_normals
);



// Greedy algorithm for choosing directions
void greedy_selecting_by_points(
	std::vector<Eigen::Vector3d> & dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	std::string sampled_points_obj_file,
	std::string sampled_points_idx_file,
	double ray_offset,
	double range_threshold,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);


int get_dirs_greedy_by_points(
	std::vector<idx_pair> & left_points,
	std::vector<point3D> & visible_points,
	std::vector<std::vector<ray_hit_count>> & visible_points_hits,
	std::vector<Eigen::Vector3d> & visible_points_normals,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<double> & dirs_lengths,
	std::vector<double> & dirs_left_points,
	std::vector<std::vector<int>> & dirs_covered_points,
	int level,
	std::string basedir,
	std::string debug_basedir,
	std::string modelname
);


void delete_close_left_points(
	double range_threshold,
	Eigen::MatrixXd & visible_points,
	std::vector<int> & covered_points,
	std::vector<int> & left_points,
	std::vector<int> & deleted_left_points,
	std::vector<int> & final_left_points
);



void delete_close_left_points_octree(
	double range_threshold,
	Eigen::MatrixXd & visible_points,
	Eigen::MatrixXi & KNN_1000,
	std::vector<bool> & is_covered,
	std::vector<int> & left_points,
	std::vector<int> & deleted_left_points,
	std::vector<int> & final_left_points
);



void delete_close_left_points2(
	double range_threshold,
	std::vector<point3D> & sorted_visible_points,
	std::vector<bool> & is_covered_points,
	std::vector<idx_pair> & left_points,
	std::vector<idx_pair> & deleted_left_points,
	std::vector<idx_pair> & final_left_points
);