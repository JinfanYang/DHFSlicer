#ifndef OCCLUSION_TEST_H
#define OCCLUSION_TEST_H

#include <igl/per_face_normals.h>
#include <igl/per_vertex_normals.h>
#include <igl/doublearea.h>
#include <igl/triangle_triangle_adjacency.h>
//#include <igl/ray_mesh_intersect.h>
//#include <igl/Hit.h>

// For triangle intersection
#include <boost/geometry/geometry.hpp>
#include <boost/geometry/geometries/polygon.hpp>
#include <boost/geometry/geometries/point_xy.hpp>
#include <boost/foreach.hpp>

#include "definition.h"
#include "ray_intersect_embree.h"
#include "helper.h"

typedef boost::geometry::model::d2::point_xy<double> BPoint;  // boost point
typedef boost::geometry::model::polygon<BPoint> BPolygon;  // boost polygon


/// =============================================================
/// Occlusion test for vertices by ray casting
void occlusion_test_V(
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_v,
	double offset,
	double thickness,
	std::vector<ACCESSIBLE> & V_accessibility
);



/// =============================================================
/// Occlusion Test based on vertex accessibility
///		- If all 3 vertices of a face are occluded
///       then this face is blocked
int occlusion_F_by_V(
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & V_accessibility,
	std::vector<ACCESSIBLE> & F_accessibility
);



/// =================================================
/// Occlusion test for faces by ray casting
/// Sample more points on this face by face area
void occlusion_test_F(
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_f,
	double n_sample_per_area_unit,
	double degree_epsilon,
	double offset,
	double thickness,
	std::vector<ACCESSIBLE> & F_accessibility
);



/// =====================================================
/// Check if input geometry is accessible from positive/
/// negative slicing direction - if the faces are blocked
/// by other faces
void occlusion_test(
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	double thickness,
	double offset,
	double degree_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::vector<ACCESSIBLE> & F_accessibility
);



/// =============================================================
/// Occlusion test for the entire model for all directions
void occlusion_test_model(
	std::vector<Eigen::Vector3d> & slice_dirs,
	Eigen::MatrixXd & V_model,
	Eigen::MatrixXi & F_model,
	Eigen::VectorXd & F_areas,
	double offset,
	double thickness,
	double n_samples_per_area_unit,
	Eigen::MatrixXi & F_accessibility,
	Eigen::MatrixXd & hit_pos_distance,
	Eigen::MatrixXd & hit_neg_distance
);



/// =============================================================
/// Project faces to the plane that is perpendicular to slice
/// slice direction
//void project_faces(
//	Eigen::Vector3d & slice_dir,
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	Eigen::MatrixXd & N_f,
//	double degree_epsilon,
//	std::vector<BPolygon> & polygons_pos,
//	std::vector<int> & polygons_idx_pos,
//	std::vector<BPolygon> & polygons_neg,
//	std::vector<int> & polygons_idx_neg,
//	std::vector<ACCESSIBLE> & F_accessible
//);



/// =============================================================
/// Determine the order of triangles by centroid
//int triangle_order(
//	ACCESSIBLE dir,
//	Eigen::Vector3d & slice_dir,
//	int idx1,
//	int idx2,
//	Eigen::MatrixXd &V,
//	Eigen::MatrixXi &F
//);



/// =============================================================
/// Intersect test for projected 2d faces
//void intersection_test(
//	ACCESSIBLE dir,
//	Eigen::Vector3d & slice_dir,
//	std::vector<BPolygon> & polygons,
//	std::vector<int> & polygons_idx,
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	double area_epsilon,
//	std::vector<ACCESSIBLE> &F_accessibility
//);



/// =============================================================
/// Occlusion test for faces by projecting faces to plane that is 
/// perpendicular to slicing direction, and check if projected 
/// 2d face intersects with other projected 2d faces
//void occlusion_test_F_by_projection(
//	Eigen::Vector3d & slice_dir,
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	Eigen::MatrixXd & N_f,
//	double degree_epsilon,
//	double area_epsilon,
//	std::vector<ACCESSIBLE> & F_accessibility
//);


#endif // !OCCLUSION_TEST_H

