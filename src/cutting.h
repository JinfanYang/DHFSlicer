#ifndef CUTTING_H
#define CUTTING_H

#include <vector>
#include <unordered_map>

#include <Eigen/Core>

#include <igl/copyleft/cgal/mesh_boolean.h>
#include <igl/copyleft/cgal/convex_hull.h>
#include <igl/facet_components.h>
#include <igl/remove_duplicate_vertices.h>
#include <igl/remove_duplicates.h>
#include <igl/on_boundary.h>
#include <igl/matrix_to_list.h>
#include <igl/triangle_triangle_adjacency.h>

#include "definition.h"
#include "export.h"
#include "slicing.h"
#include "labeling.h"


void find_overlapping_regions(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<int> & dirs_gc,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & faces_labeled_dir,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_overlap_areas,
	std::vector<std::vector<std::vector<int>>> & dirs_overlap_triangles,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);




void find_overlapping_regions_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	std::vector<COST_INFO> ranked_dirs_stripes_cost,
	std::vector<int> & dirs_gc,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & face_num_non_accessible_dirs,
	double & avg_dir_count,
	std::vector<int> & faces_labeled_dir,
	std::vector<double> & dirs_overlap_areas,
	std::vector<std::vector<int>> & dirs_overlap_triangles,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);





bool cut_greatest_overlapping_dirs(
	double thickness,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> & dirs_gc,
	std::vector<std::vector<double>> & dirs_overlap_areas,
	std::vector<std::vector<std::vector<int>>> & dirs_overlap_triangles,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<Eigen::Matrix3d> & dir_rotations,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_left,
	Eigen::MatrixXi & F_left,
	std::vector<bool> & left_cutting_faces,
	std::vector<int> & selected_dirs,
	std::vector<Eigen::MatrixXd> & selected_slice_Vs,
	std::vector<Eigen::MatrixXi> & selected_slice_Fs,
	std::vector<std::vector<bool>> & selected_slice_cutting_faces,
	int & greatest_overlapping_dir,
	double total_surface_area,
	double small_block_diagonal_threshold,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx,
	std::vector<std::string> & block_filenames
);




bool cut_greatest_overlapping_stripes(
	double thickness,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	std::vector<int> & labels_gc,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<double> & stripes_overlap_areas,
	std::vector<std::vector<int>> & stripes_overlap_triangles,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<Eigen::Matrix3d> & dir_rotations,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_left,
	Eigen::MatrixXi & F_left,
	std::vector<bool> & left_cutting_faces,
	std::vector<int> & selected_dirs,
	std::vector<Eigen::MatrixXd> & selected_slice_Vs,
	std::vector<Eigen::MatrixXi> & selected_slice_Fs,
	std::vector<std::vector<bool>> & selected_slice_cutting_faces,
	int & greatest_overlapping_dir,
	double total_surface_area,
	double small_block_diagonal_threshold,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx,
	std::vector<std::string> & block_filenames
);




void glue_components_back(
	int selected_compo,
	Eigen::MatrixXd & original_V,
	Eigen::MatrixXi & original_F,
	std::vector<bool> & prev_cutting_face,
	Eigen::MatrixXd & cut_off_part_V,
	Eigen::MatrixXi & cut_off_part_F,
	Eigen::VectorXi & cut_off_f_parent_idx,
	Eigen::MatrixXd & left_V,
	Eigen::MatrixXi & left_F,
	Eigen::VectorXi & left_f_parent_idx,
	Eigen::MatrixXd & glued_V,
	Eigen::MatrixXi & glued_F,
	std::vector<bool> & is_cutting_face,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx
);



void get_exposure_cut(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	std::vector<int> & faces_inaccessible_all_directions,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<Eigen::Matrix3d> & dir_rotations,
	double ray_offset,
	double thickness,
	double n_samples_per_area_unit,
	double total_surface_area,
	std::vector<bool> & prev_cutting_faces,
	std::vector<Eigen::MatrixXd> & exposed_component_Vs,
	std::vector<Eigen::MatrixXi> & exposed_component_Fs,
	std::vector<std::vector<bool>> & exposed_component_cutting_faces,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname
);



void find_cutting_point(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & faces_inaccessible_all_directions,
	Eigen::Vector3d & cutting_points,
	int & cutting_tri_id,
	std::string basedir,
	std::string modelname
);




bool greedy_cut(
	double thickness,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock,
	Eigen::MatrixXi & F_accessibility,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<Eigen::Vector3d> & slice_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<Eigen::Matrix3d> & dir_rotations,
	std::vector<bool> & prev_cutting_faces,
	Eigen::MatrixXd & V_left,
	Eigen::MatrixXi & F_left,
	std::vector<bool> & left_cutting_faces,
	std::vector<int> & selected_dirs,
	std::vector<Eigen::MatrixXd> & selected_slice_Vs,
	std::vector<Eigen::MatrixXi> & selected_slice_Fs,
	std::vector<std::vector<bool>> & selected_slice_cutting_faces,
	double total_surface_area,
	double small_block_diagonal_threshold,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx,
	std::vector<std::string> & block_filenames
);




#endif
