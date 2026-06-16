#ifndef EXPORT_H
#define EXPORT_H

#define _USE_MATH_DEFINES

#include <math.h>
#include <iostream>
#include <vector>
#include <map>

#include <Eigen/Core>

#include "definition.h"
#include "helper.h"


/// =========================================================
/// Export mesh with colors (from occlusion test) to 
/// obj file
/// along with obj file with Fusion setup (rotate the slice 
/// so that the flat intersection surfaces are slong with z
/// axis)
void export_to_OBJ(
	std::string & basedir,
	std::string & modelname,
	AXIS slice_axis,
	std::string & direction_str,
	int slice_count,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility,
	bool export2Fusion
);



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
void simple_export_to_OBJ(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility
);



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
/// and intersection faces
void simple_export_wit_intersection_to_OBJ(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility,
	std::vector<bool> & is_intersection_face
);


void simple_export_wit_intersection_to_OBJ2(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility,
	std::vector<bool> & is_intersection_face
);



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
void simple_export_to_OBJ2(
	int dir_idx,
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility
);


/// =========================================================
/// Export mesh with labels (from graph-cut) to obj file
void simple_export_to_OBJ_GC(
	std::vector<int> & unique_labels,
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<Eigen::Vector3d> & slice_dirs,
	std::vector<int> & labels
);



/// =========================================================
/// Export point cloud of the closest distance
///		- color them red if beyond the error
void export_points(
	std::string & basedir,
	std::string & modelname,
	std::string & direction_str,
	Eigen::MatrixXd & P1,
	Eigen::MatrixXd & P2,
	Eigen::VectorXd & square_distance,
	double error
);



/// =========================================================
/// Export meshes with face label
///	  - color flat triangle yellow
void export_with_colored_tri(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & colored_triangles
);



/// =========================================================
/// Export meshes with face label
///	  - color flat triangle yellow
void export_with_colored_tri2(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & colored_triangles
);



/// =========================================================
/// Export line segment
void export_line(
	std::string & outname,
	Eigen::MatrixXd & points,
	Eigen::MatrixXi & edges
);



void export_line2(
	std::string & outname,
	std::vector<int> & points,
	Eigen::MatrixXd & V
);



void export_line3(
	std::string & outname,
	std::vector<Eigen::Vector3d> & points
);



void export_edges(
	std::string & outname,
	std::vector<Eigen::VectorXi> & edges,
	Eigen::MatrixXd & V
);


void export_directions(
	std::string & outname,
	Eigen::Vector3d & dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility
);


void export_ranked_dirs(
	std::string & outname,
	std::string & mtuname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility
);



/// =========================================================
/// Export several meshes
void export_several_meshes(
	std::string & outdir,
	std::vector<Eigen::MatrixXd> & V_list,
	std::vector<Eigen::MatrixXi> & F_list
);



/// =========================================================
/// Export mesh colored with different accessibility
void export_with_different_accessibility(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufilename,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> is_cutting_face,
	std::vector<ACCESSIBLE> accessibility_one_voxel_size,
	std::vector<ACCESSIBLE> accessibility_half_voxel_size,
	std::vector<ACCESSIBLE> accessibility_quater_voxel_size
);



/// =========================================================
/// Export mesh with random surface color
void export_with_color(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufilename,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face
);



void export_with_skinny(
	std::string & basedir,
	std::string & mtuname,
	std::string & outname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & color
);



void export_dir_accessibility(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int max_dir_count,
	std::vector<int> & f_num_non_accessible_dirs
);



void export_points2(
	std::string & outname,
	std::vector<int> & points,
	Eigen::MatrixXd & V
);



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
void simple_export_to_OBJ_point_color(
	std::string & outname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::unordered_set<int> & total_visited_vs
);


#endif
