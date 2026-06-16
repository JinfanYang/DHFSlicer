#ifndef HELPER_H
#define HELPER_H

#define _USE_MATH_DEFINES

#include <math.h>
#include <map>
#include <iostream>
#include <unordered_set>
#include <Eigen/Core>

#include <igl/facet_components.h>
#include <igl/vertex_triangle_adjacency.h>

#include "definition.h"

/// ==================================================================
/// Separate the base dir and modelname
void make_basefilename(
	std::string & filename,
	std::string & basedir,
	std::string & modelname,
	std::string & exetension
);


/// ==================================================================
/// Translate the bounding box to (0, 0, 0)
/// and scale the model to be inside cube (0, 0, 0) - (100, 100, 100)
double normalize_model(
	double box_size,
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max,
	bool ifScale
);


/// ==================================================================
/// Transform the model to original location and size
void reverse_normalize_model(
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max,
	bool ifScale
);


/// ==================================================================
/// Compute the centroid of a triangle
void get_tri_centroid(
	int tri_id,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::Vector3d & centroid
);



/// ==================================================================
/// Compute the normal of a triangle
void get_tri_normal(
	int tri_id,
	const Eigen::MatrixXd & V,
	const Eigen::MatrixXi & F,
	Eigen::Vector3d & normal
);



/// ==================================================================
/// Compute the normal of v1 on 2d line segments
void get_v_normal_2d(
	Eigen::VectorXd & v0,
	Eigen::VectorXd & v1,
	Eigen::VectorXd & v2,
	Eigen::VectorXd & normal
);



void get_mesh_barycenter(
	Eigen::MatrixXd & V,
	Eigen::Vector3d & barycenter
);


double get_mesh_radius(
	Eigen::MatrixXd & V
);



/// ==================================================================
/// Get the rotation matrix by providing a rotate
/// axis and rot angle
void get_rotation_m(
	Eigen::Vector3d & rot_axis,
	double rot_angle,
	Eigen::Matrix3d & rot
);




/// ==================================================================
/// Get the rotation matrix by providing a rotate
/// axis and rot angle
void get_rotation_m2(
	Eigen::Vector3d & rot_axis,
	double rot_angle_cos,
	Eigen::Matrix3d & rot
);


/// ==================================================================
/// Get the rotation matrix to rotate from z axis (0, 0, 1)
/// to any direction
void rotate_plane_m(
	Eigen::Vector3d & dir,
	Eigen::Matrix3d & rot
);


/// ==================================================================
/// Project a point along the direction
void project_point_along_dir(
	Eigen::Vector3d & dir,
	Eigen::Vector3d & p,
	Eigen::Vector3d & projected_p
);


/// ==================================================================
/// Uniformly sample n_dirs direction vectors on a sphere
/// spherical Fibonacci sampling
void sample_directions(
	int n_dirs,
	std::vector<Eigen::Vector3d> & dirs
);


/// ==================================================================
/// Keep the samples from last round and add more samples
void sample_directions2(
	int n_dirs,
	std::vector<Eigen::Vector3d> & dirs
);


/// ==================================================================
/// Get a random vector inside a cone defined by 
/// the center and the angle of the cone
/// max_angle is in radius
void random_vector_inside_cone(
	Eigen::Vector3d & center_dir,
	double cone_angle,
	Eigen::Vector3d & random_dir
);


/// ==================================================================
/// Divide mesh into connected components
int divide_connected_components(
	int num_prev_faces,  // the number to determine if a face is new or not
	Eigen::MatrixXd & V_parent,
	Eigen::MatrixXi & F_parent,
	Eigen::VectorXi & new_faces,
	std::vector<bool> & prev_cutting_face,
	std::vector<Eigen::MatrixXd> & component_Vs,
	std::vector<Eigen::MatrixXi> & component_Fs,
	std::vector<std::vector<bool>> & component_cutting_faces
);



/// ==================================================================
/// Divide mesh into connected components
int divide_connected_components2(
	Eigen::MatrixXd & V_parent,
	Eigen::MatrixXi & F_parent,
	std::vector<bool> & current_cutting_faces,
	std::vector<Eigen::MatrixXd> & component_Vs,
	std::vector<Eigen::MatrixXi> & component_Fs,
	std::vector<std::vector<bool>> & component_cutting_faces
);



/// ==================================================================
/// Determine if 2 line segments (x1, y1) and (x2, y2) are overlapping
bool line_overlap(
	double x1,
	double y1,
	double x2,
	double y2
);



/// ==================================================================
/// Convert std::vector to Eigen matrixes
void convert_to_Eigen(
	std::vector<Eigen::VectorXd> & vectors,
	Eigen::MatrixXd & matrix
);



/// ==================================================================
/// Convert std::vector to Eigen matrixes
void convert_to_Eigen(
	std::vector<Eigen::VectorXi> & vectors,
	Eigen::MatrixXi & matrix
);



/// ==================================================================
/// Print out the informations of final slices
void print_final_info(
	int n_level,
	int final_voxel_count,
	std::vector<std::tuple<int, int, int, int, int, int>> & final_slices,
	std::string basedir,
	std::string modelname
);



/// ==================================================================
/// Compute vertex noraml of meshes
/// based on the weight of area
void compute_vertex_normal(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & areas,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices
);



void compute_vertex_normal2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & areas,
	std::vector<bool> & is_cutting_face,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices
);



void merge_yellow_interval(
	double thin_epsilon,
	std::vector<std::pair<double, double>> & old_intervals,
	std::vector<std::pair<double, double>> & new_intervals
);



void merge_grey_interval(
	double thin_epsilon,
	double path_dis,
	std::vector<std::pair<double, double>> & new_blocked_intervals,
	std::vector<std::pair<double, double>> & new_exposed_intervals
);



bool read_obj_file_with_mtu(
	std::string filename,
	std::string basedir,
	int & dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material
);



bool read_obj_file_with_mtu2(
	std::string filename,
	std::string basedir,
	int & dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material
);


bool read_obj_file_with_mtu3(
	std::string file,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material
);



void read_slices2(
	std::string basedir,
	std::vector<std::string>& filenames,
	std::vector<std::vector<Eigen::MatrixXd>>& slices_V,
	std::vector<std::vector<Eigen::MatrixXi>>& slices_F,
	std::vector<std::vector<std::vector<bool>>>& slices_cutting_face,
	std::vector<int>& slice_dirs,
	std::string & material
);


int find_neighbors(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & neighbor_vs
);



int find_2nd_neighbors(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & neighbor_vs
);




double smoothed_distance(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & start_point,
	Eigen::Vector3d & slice_dir
);



int get_oriented_neighbor(
	int v_idx,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & oriented_f,
	std::vector<int> & oriented_v
);



void get_oriented_2nd_neighbor(
	int v_idx,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & second_oriented_f,
	std::vector<int> & second_oriented_v
);



inline bool is_file_exist(const std::string& name) {
	if (FILE *file = fopen(name.c_str(), "r")) {
		fclose(file);
		return true;
	}
	else {
		return false;
	}
}



///// temp funciton
//bool read_info(
//	std::string basedir,
//	std::string modelname,
//	std::vector<int> & directions,
//	std::vector<int> & n_slices,
//	std::vector<int> & t_idxs,
//	std::vector<std::vector<int>> & slice_compos,
//	std::vector<std::vector<bool>> & slice_if_occluded
//);


///// ==================================================================
///// Determine if a ray intersects a triangle
//bool ray_intersect_tri(
//	Eigen::Vector3d & ray_origin,
//	Eigen::Vector3d & ray_vector,
//	Eigen::Vector3d & v0,
//	Eigen::Vector3d & v1,
//	Eigen::Vector3d & v2,
//	double & dis
//);


///// ==================================================================
///// Determine if a ray intersects a mesh by performing 
///// ray_intersect_tri for all triangles of a mesh
//bool ray_intersect_mesh(
//	Eigen::Vector3d & ray_origin,
//	Eigen::Vector3d & ray_vector,
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	std::vector<Eigen::Vector3d> & intersect_ps
//);


///// ==================================================================
///// Read the file containing information about the
///// occluded part for each slice
//bool read_slice_compo_info(
//	std::string & filename,
//	std::vector<int> & slice_compo_info,
//	Eigen::Vector3d & slice_dir
//);


///// ==================================================================
///// Write the information about the occluded part for each
///// slice to a file
//bool write_slice_compo_info(
//	std::string & filename,
//	std::vector<int> & slice_compo_info
//);


#endif
