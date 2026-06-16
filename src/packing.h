#ifndef PACKING_H
#define PACKING_H

#include <vector>
#include <tuple>
#include <set>
#include <iostream>
#include <Eigen/Core>
#include <Eigen/Sparse>
#include <string>

#include <igl/readOBJ.h>
#include <igl/writeOBJ.h>
#include <igl/per_face_normals.h>
#include <igl/edge_topology.h>
#include <igl/triangle/triangulate.h>
#include <igl/boundary_loop.h>
#include <igl/cotmatrix.h>
#include <igl/slice.h>
#include <igl/slice_into.h>
#include <igl/copyleft/cgal/mesh_boolean.h>
#include <igl/facet_components.h>
#include <igl/adjacency_list.h>
#include <igl/edges_to_path.h>

#include "binpack2d.h"

#include "helper.h"
#include "export.h"
#include "occlusion_test.h"
#include "slicing.h"



// Read slice info from .txt file
void read_slice_info_file(
	std::string final_slices_info,
	std::vector<std::string> & filenames
);



// Read slice obj file
void read_slices(
	std::vector<std::string> & filenames,
	std::string basedir,
	std::vector<Eigen::Vector3d> & slicing_dirs,
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::vector<std::vector<bool>> & slices_cutting_faces,
	bool if_rotate
);



// Separate slices to single milling or double milling
void divide_slices(
	double slice_thickness,
	double offset,
	double degree_radia_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::vector<int> & single_milling,
	std::vector<int> & double_milling,
	std::unordered_map<int, std::vector<int>> & candidate_regions
);



// Pack slices
void packing(
	std::vector<int> & slices,
	std::vector<Eigen::MatrixXd> & slices_V, 
	std::vector<Eigen::MatrixXi> & slices_F, 
	double distance, 
	double canvas_width, 
	double canvas_height, 
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> & packed_slices
);



// Create connectors
// Based on shortest length of connector
void create_connectors(
	std::vector<Eigen::MatrixXd> & packed_meshes_V,
	std::vector<Eigen::MatrixXi> & packed_meshes_F,
	std::vector<std::vector<int>> & candidate_regions,
	double slice_thickness,
	double connector_thickness,
	double offset,
	double degree_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::vector<Eigen::MatrixXd> & connectors_V,
	std::vector<Eigen::MatrixXi> & connectors_F
);



//// Pack slices directly from slicing operation
//void pack_slices(
//	std::vector<Eigen::Vector3d> & slicing_dirs,
//	std::vector<std::tuple<int, int, int, int, int>> & final_slices,
//	double distance,
//	double canvas_width,
//	double canvas_height,
//	std::string basedir,
//	std::string modelname,
//	std::vector<Eigen::MatrixXd> & slices_V,
//	std::vector<Eigen::MatrixXi> & slices_F
//);



// Get the new meshes after packing
// Translated to new locations
void get_packed_mesh(
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>>& packed_slices,
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::vector<std::vector<bool>> & slices_cutting_face,
	std::vector<std::string> & slices_filenames,
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::vector<std::vector<std::vector<bool>>> & packed_meshes_cutting_face,
	std::vector<std::vector<std::string>> & packed_meshes_filename
);



// Get the new meshes after packing
// Translated to new locations
// And find the regions where could be placed the connectors
void get_packed_mesh_with_candidate_regions(
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>>& packed_slices,
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::unordered_map<int, std::vector<int>> & candidate_regions_map,
	std::vector<Eigen::MatrixXd> & packed_meshes_V,
	std::vector<Eigen::MatrixXi> & packed_meshes_F,
	std::vector<std::vector<int>> & candidate_regions
);



// Export all packed meshes to one single file
void export_packed_mesh(
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::string basedir,
	std::string modelname
);



// Export packed meshes separately
void export_packed_mesh_separately(
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::vector<std::vector<std::vector<bool>>> & packed_meshes_cutting_face,
	std::vector<std::vector<std::string>> & packed_meshes_filenames,
	std::string basedir,
	std::string modelname
);




// Create connector geometry
void create_box_geometry(
	Eigen::Vector3d & min_corner,
	Eigen::Vector3d & max_corner,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F
);



// Find the directions that are not blocked
bool is_blocked(
	int idx,
	Eigen::MatrixXd & V,
	std::vector<Eigen::MatrixXd> & other_V,
	std::vector<int> & connected,
	std::vector<int> & directions
);



// Test if other_obj blocks obj at direction dir_idx
bool is_blocked2(
	int dir_idx,
	Eigen::MatrixXd & obj_V,
	Eigen::MatrixXd & other_obj_V
);



// Determine if obj can be connected to other objs in
// previous layer
// if can: create the connector geometry
// if not: push this obj to next layer
bool if_connected(
	int obj_idx,
	bool first,
	double connector_thickness,
	std::vector<int> & previous_layer,
	std::vector<std::vector<int>> & candidate_regions,
	std::vector<std::vector<int>> & unblocked_directions,
	std::vector<Eigen::MatrixXd> & packed_meshes_V,
	std::vector<Eigen::MatrixXi> & packed_meshes_F,
	std::vector<Eigen::MatrixXd> & connector_V,
	std::vector<Eigen::MatrixXi> & connector_F
);



// Find the potential regions that could place a connector
// By doing occlusion test
void find_candidate_region(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	double thickness,
	double offset,
	double degree_epsilon,
	double area_epsilon,
	double n_samples_per_area_unit,
	std::vector<ACCESSIBLE> & F_accessibility,
	std::vector<int> & candidate_region
);



// Find the silhouette of a obj
void get_contour(
	Eigen::Vector3d & view_vector,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & projected_points,
	Eigen::MatrixXi & contour_edges
);



void get_base_face(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & base_points,
	Eigen::MatrixXi & base_edges
);



// Get the outline
void get_silhouette(
	Eigen::Vector3d & view_vector,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & Hole,
	Eigen::MatrixXd & waterline_V,
	Eigen::MatrixXi & waterline_edges,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & stock_V,
	Eigen::MatrixXi & stock_F
);



void get_silhouette2(
	Eigen::Vector3d & view_vector,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & Hole,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges
);




// Expand the contour
void expand_silhouette(
	double distance,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & expand_silhouette_V,
	Eigen::MatrixXi & expand_silhouette_edges
);



// Get the expanded silhouette hole for milling
void get_expand_silhouette_geometry(
	double distance,
	double thickness,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & expand_silhouette_V,
	Eigen::MatrixXi & expand_silhouette_edges,
	Eigen::MatrixXd & expand_silhouette_V_3d,
	Eigen::MatrixXi & expand_silhouette_F_3d
);



void get_expand_silhouette_hole(
	double distance,
	double thickness,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & stock_V,
	Eigen::MatrixXi & stock_F,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & silhouette_hole_V,
	Eigen::MatrixXi & silhouette_hole_F,
	Eigen::MatrixXd & expand_silhouette_V_3d,
	Eigen::MatrixXi & expand_silhouette_F_3d
);




// Triangulate the silhouette
void triangulate_silhouette(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	double support_surface_margin,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & Hole,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & V_tri,
	Eigen::MatrixXi & F_tri
);



// Clean up the edges
// - Collapase straight edges
// - Fix the small cut 
void cleanup_edges(
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXd & new_silhouette,
	Eigen::MatrixXi & new_silhouette_edges
);



// Find the surface
void find_surface(
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	std::vector<Eigen::Vector3d> & smoothed_vertices,
	Eigen::MatrixXd & V_tri,
	Eigen::MatrixXi & F_tri,
	Eigen::MatrixXd & V_slice,
	Eigen::MatrixXi & F_slice,
	Eigen::MatrixXd & new_V
);



void get_membrane(
	Eigen::MatrixXd & slice_V,
	Eigen::MatrixXi & slice_F,
	std::vector<bool> & is_cutting_face,
	double slice_thickness,
	double membrane_thickness,
	double wave_height,
	Eigen::MatrixXd & supporting_surface_V,
	Eigen::MatrixXi & supporting_surface_F,
	Eigen::MatrixXd & membrane_V,
	Eigen::MatrixXi & membrane_F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx
);




// Get the actual bounding box for packed slices
void get_packed_bb(
	std::vector<Eigen::MatrixXd> & packed_slices_V,
	Eigen::Vector3d & canvas_min,
	Eigen::Vector3d & canvas_max
);



// Create connectors to expanded silhouette
void create_connector(
	double distance,
	double connector_thickness,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<Eigen::MatrixXd> & connectors_V,
	std::vector<Eigen::MatrixXi> & connectors_F
);

//void get_waterline(
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	std::vector<ACCESSIBLE>& F_accessibility,
//	std::vector<ACCESSIBLE> & new_F_accessibility,
//	std::string basedir,
//	std::string modelname,
//	int block_idx,
//	int slice_idx
//);

std::vector<int> get_waterline_gc(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE>& F_accessibility,
	std::vector<ACCESSIBLE> & new_F_accessibility,
	std::string basedir,
	std::string modelname,
	int block_idx,
	int slice_idx
);

void smooth_waterline(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & ordered_vertices,
	std::vector<Eigen::Vector3d> & smoothed_coordinates,
	std::string basedir,
	std::string modelname,
	int pack_idx,
	int slice_idx
);



void project_to_plane(
	Eigen::Vector3d & view_vector,
	std::vector<Eigen::Vector3d> & smoothed_coordinates,
	std::vector<Eigen::Vector3d> & projected_coordinates,
	Eigen::MatrixXd & triangulated_waterline_V,
	Eigen::MatrixXi & triangulated_waterline_F,
	std::string basedir,
	std::string modelname,
	int pack_idx,
	int slice_idx
);


void generate_bounding_rectangle(
	double avg_length,
	Eigen::Vector2d & bb_min,
	Eigen::Vector2d & bb_max,
	std::vector<Eigen::Vector2d> & boundingVerts,
	std::vector<unsigned int> & boundingIndices
);


//// Test code to read some intermediate results
//void read_packed_mesh(
//	std::vector<Eigen::MatrixXd> & packed_meshes_V,
//	std::vector<Eigen::MatrixXi> & packed_meshes_F,
//	std::string basedir,
//	std::string modelname,
//	int n_slices
//);



#endif // !PACKING_H

