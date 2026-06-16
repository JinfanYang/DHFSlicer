#include "slicing.h"
#include "definition.h"
#include "export.h"
#include "combinations.h"
#include "optimal_slicing.h"
#include <set>
#include <list>

#include <igl/rows_to_matrix.h>
#include <igl/per_vertex_normals.h>

extern bool print_debug_info;
extern int N_TRANSLATIONS;
extern double avg_f_area;
extern double avg_edge_len;


typedef std::pair<int, double> distance_pair; 
//bool operator< (const distance_pair &a, const distance_pair &b) 
//{ return a.second > b.second; }

struct greater1 {
	bool operator()(const distance_pair& a, const distance_pair& b) const {
		return a.second > b.second;
	}
};


/// ==================================================================
/// Create "stock" geometry
/// This is hard-coded after scaling the model to be inside cube
/// (0, 0, 0) - (100, 100, 100)
void create_slice_geometry(
	double thickness,
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock)
{
	// First create the slice geometry whose center locating at origin
	// and the normal is z axis (0, 0, 1)
	V_stock = (Eigen::MatrixXd(8, 3) <<
		-200.0, -200.0, -thickness * 0.5,
		200.0, -200.0, -thickness * 0.5,
		200.0, -200.0, thickness * 0.5,
		-200.0, -200.0, thickness * 0.5,
		-200.0, 200.0, -thickness * 0.5,
		200.0, 200.0, -thickness * 0.5,
		200.0, 200.0, thickness * 0.5,
		-200.0, 200.0, thickness * 0.5).finished();

	F_stock = (Eigen::MatrixXi(12, 3) <<
		4, 1, 0,
		4, 5, 1,
		5, 2, 1,
		5, 6, 2,
		6, 3, 2,
		6, 7, 3,
		7, 0, 3,
		7, 4, 0,
		7, 5, 4,
		7, 6, 5,
		1, 2, 0,
		2, 3, 0).finished();
}



void create_default_slice_geometry(
	Eigen::MatrixXd & V_stock,
	Eigen::MatrixXi & F_stock)
{
	// First create the slice geometry whose center locating at origin
	// and the normal is z axis (0, 0, 1)
	V_stock = (Eigen::MatrixXd(8, 3) <<
		-200.0, -200.0, -1.0,
		 200.0, -200.0, -1.0,
		 200.0, -200.0,  1.0,
		-200.0, -200.0,  1.0,
		-200.0,  200.0, -1.0,
		 200.0,  200.0, -1.0,
		 200.0,  200.0,  1.0,
		-200.0,  200.0,  1.0).finished();

	F_stock = (Eigen::MatrixXi(12, 3) <<
		4, 1, 0,
		4, 5, 1,
		5, 2, 1,
		5, 6, 2,
		6, 3, 2,
		6, 7, 3,
		7, 0, 3,
		7, 4, 0,
		7, 5, 4,
		7, 6, 5,
		1, 2, 0,
		2, 3, 0).finished();
}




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
	Eigen::Vector3d & closest_hit_far_pos)
{
	// Get rotation matrix
	// Rotate the stock geometry to be perpendicular to slice direction
	rotation = Eigen::Matrix3d::Identity();

	Eigen::Vector3d pole(0.0, 0.0, 1.0);
	// If the slicing dir is not parallel to pole
	double dot_product = slice_dir.dot(pole);
	if (dot_product != 1.0 && dot_product != -1.0)
	{
		Eigen::Vector3d u = slice_dir.cross(pole);
		u.normalize();
		double theta = acos(slice_dir.dot(pole));
		get_rotation_m(u, theta, rotation);
	}


	Eigen::MatrixXd V_normal;
	//igl::per_vertex_normals(V_model, F_model, V_normal);

	Eigen::VectorXd F_areas;
	igl::doublearea(V_model, F_model, F_areas);
	Eigen::MatrixXd F_normal;
	igl::per_face_normals_stable(V_model, F_model, F_normal);
	compute_vertex_normal(V_model, F_model, F_areas, F_normal, V_normal);

	// Get translation
	// Translate to the start point
	// Choose one of the corners as the start point
	int move_dir;
	Eigen::Vector3d trans_near, trans_far;
	trans_near = Eigen::Vector3d::Zero();
	trans_far = Eigen::Vector3d::Zero();
	if (slice_dir.x() >= 0 && slice_dir.y() >= 0 && slice_dir.z() >= 0)
	{
		trans_near.x() = -thickness;
		trans_near.y() = -thickness;
		trans_near.z() = -thickness;

		trans_far.x() = box_size + thickness;
		trans_far.y() = box_size + thickness;
		trans_far.z() = box_size + thickness;
	}
	else if (slice_dir.x() >= 0 && slice_dir.y() >= 0 && slice_dir.z() < 0)
	{
		trans_near.z() = box_size + thickness;
		trans_near.x() = -thickness;
		trans_near.y() = -thickness;

		trans_far.x() = box_size + thickness;
		trans_far.y() = box_size + thickness;
		trans_far.z() = -thickness;
	}
	else if (slice_dir.x() >= 0 && slice_dir.y() < 0 && slice_dir.z() >= 0)
	{
		trans_near.y() = box_size + thickness;
		trans_near.x() = -thickness;
		trans_near.z() = -thickness;

		trans_far.x() = box_size + thickness;
		trans_far.z() = box_size + thickness;
		trans_far.y() = -thickness;
	}
	else if (slice_dir.x() >= 0 && slice_dir.y() < 0 && slice_dir.z() < 0)
	{
		trans_near.y() = box_size + thickness;
		trans_near.z() = box_size + thickness;
		trans_near.x() = -thickness;

		trans_far.x() = box_size + thickness;
		trans_far.y() = -thickness;
		trans_far.z() = -thickness;
	}
	else if (slice_dir.x() < 0 && slice_dir.y() >= 0 && slice_dir.z() >= 0)
	{
		trans_near.x() = box_size + thickness;
		trans_near.y() = -thickness;
		trans_near.z() = -thickness;

		trans_far.y() = box_size + thickness;
		trans_far.z() = box_size + thickness;
		trans_far.x() = -thickness;
	}
	else if (slice_dir.x() < 0 && slice_dir.y() >= 0 && slice_dir.z() < 0)
	{
		trans_near.x() = box_size + thickness;
		trans_near.z() = box_size + thickness;
		trans_near.y() = -thickness;

		trans_far.y() = box_size + thickness;
		trans_far.x() = -thickness;
		trans_far.z() = -thickness;
	}
	else if (slice_dir.x() < 0 && slice_dir.y() < 0 && slice_dir.z() >= 0)
	{
		trans_near.x() = box_size + thickness;
		trans_near.y() = box_size + thickness;
		trans_near.z() = -thickness;

		trans_far.z() = box_size + thickness;
		trans_far.x() = -thickness;
		trans_far.y() = -thickness;
	}
	else if (slice_dir.x() < 0 && slice_dir.y() < 0 && slice_dir.z() < 0)
	{
		trans_near.x() = box_size + thickness;
		trans_near.y() = box_size + thickness;
		trans_near.z() = box_size + thickness;
		
		trans_far.x() = -thickness;
		trans_far.y() = -thickness;
		trans_far.z() = -thickness;
	}

	// First move to the near bb-box corner
	// Find the translation near
	Eigen::MatrixXd current_stock_V = V_stock * rotation;
	current_stock_V = current_stock_V.rowwise() + trans_near.transpose();

	// Find the t of the fist hit
	int closest_near_hit_v_idx = -1;
	double t = ray_intersect_mesh_embree1(V_model, V_normal, slice_dir, current_stock_V, F_stock, closest_near_hit_v_idx);
	if (t > 0 && t < 1000000.0)
	{
		Eigen::Vector3d dis = slice_dir * t;
		translation_near = trans_near + dis;
		closest_hit_near_pos = V_model.row(closest_near_hit_v_idx);
	}
	else
	{
		//std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
		exit(1);
	}

	//// Export to test
	//current_stock_V = V_stock * rotation;
	//current_stock_V = current_stock_V.rowwise() + translation_near.transpose();
	//std::string outname = "D:\\research\\slicingfab\\dataset_test\\bimba\\stock_start_near.obj";
	//igl::writeOBJ(outname, current_stock_V, F_stock);


	// Second move to the far bb-box corner
	// Find the translation far
	current_stock_V = V_stock * rotation;
	current_stock_V = current_stock_V.rowwise() + trans_far.transpose();

	// Find the t of the fist hit
	int closest_far_hit_v_idx = -1;
	Eigen::Vector3d slice_dir_reverse = -1.0 * slice_dir;
	t = ray_intersect_mesh_embree1(V_model, V_normal, slice_dir_reverse, current_stock_V, F_stock, closest_far_hit_v_idx);
	if (t > 0 && t < 1000000.0)
	{
		Eigen::Vector3d dis = slice_dir_reverse * t;
		translation_far = trans_far + dis;
		closest_hit_far_pos = V_model.row(closest_far_hit_v_idx);
	}
	else
	{
		//std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
		exit(1);
	}

	//// Export to test
	//current_stock_V = V_stock * rotation;
	//current_stock_V = current_stock_V.rowwise() + translation_far.transpose();
	//outname = "D:\\research\\slicingfab\\dataset_test\\bimba\\stock_start_far.obj";
	//igl::writeOBJ(outname, current_stock_V, F_stock);
}



/// ==================================================================
/// Move up stock along slice direction by thickness
void move_stock_by_dir(
	double thickness,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & current_V_stock)
{
	Eigen::Vector3d dis = slice_dir * thickness;
	for (int i = 0; i < current_V_stock.rows(); i++)
	{
		current_V_stock.row(i) += dis;
	}
}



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
	std::vector<SLICE_INFO> & slice_infos)
{

	// Save the "stock" geometry
	//std::string stock_file = basedir + "/" + 
	//						 std::to_string(slice_level) + "_" +
	//						 modelname + "_" + std::to_string(m_c_idx) + "_" +
	//						 std::to_string(dir_idx) + "_" +
	//						 std::to_string(t_idx) + "_slice_" +
	//						 std::to_string(slice_idx) + "_stock.obj";
	//igl::writeOBJ(stock_file, current_V_stock, current_F_stock);


	// Get the intersection
	Eigen::MatrixXd V_slice;
	Eigen::MatrixXi F_slice;
	Eigen::VectorXi new_faces;
	igl::copyleft::cgal::mesh_boolean(current_V_model, current_F_model, 
		                              current_V_stock, current_F_stock, 
		                              igl::MESH_BOOLEAN_TYPE_INTERSECT, 
									  V_slice, F_slice, new_faces);


	if (V_slice.rows() == 0 || F_slice.rows() == 0)
	{
		// No intersection
		if(print_debug_info)
			//std::cout << "Current slice has no intersection with the mesh! Moving the slice!" << std::endl;
		return -1;
	}
	else
	{
		// Divide connected components
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;
		std::vector<std::vector<bool>> component_cutting_faces;
		int n_components = divide_connected_components(current_F_model.rows(), 
													   V_slice, F_slice, 
													   new_faces, prev_cutting_face, 
													   component_Vs, component_Fs, component_cutting_faces);

		printf("\nSlice %d has %d connected components\n", slice_idx, n_components);
		
		SLICE_INFO current_slice_info;
		current_slice_info.num_compo = n_components;
		current_slice_info.compo_2_voxels.resize(n_components, -1);
		current_slice_info.compo_2_areas.resize(n_components, 0.0);
		current_slice_info.compo_2_cutting_faces.resize(n_components);

		//current_slice_info.compo_valid.resize(n_components);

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
			current_slice_info.compo_2_cutting_faces.at(c) = is_cutting_face;

			Eigen::VectorXd compo_areas;
			igl::doublearea(V_compo, F_compo, compo_areas);

			double area = 0.0;
			for (int f = 0; f < F_compo.rows(); f++)
			{
				if (!is_cutting_face.at(f))
					area += (0.5 * compo_areas(f));
			}
			current_slice_info.compo_2_areas.at(c) = area;

			/// Output
			std::string outname;
			if (print_debug_info)
			{
				// Export the slice obj file
				// filename: slicingLevel_"modelname"_modelCompoIdx_dirIdx_transIdx_"slice"_sliceIdx_"compo"_compoIdx.obj
				outname = std::to_string(slice_level) + "_" +
					modelname + "_" + std::to_string(m_c_idx) + "_" +
					std::to_string(dir_idx) + "_" +
					std::to_string(t_idx) + "_slice_" +
					std::to_string(slice_idx) + "_compo_" +
					std::to_string(c);
				std::string mtuname = modelname + "_occlusion";
				//simple_export_to_OBJ(basedir, mtuname, outname, V_compo, F_compo, F_accessibility);
				simple_export_wit_intersection_to_OBJ(basedir, mtuname, outname, V_compo, F_compo, F_accessibility, is_cutting_face);
			}


			/// Voxelize the blocked faces
			///
			// Get the blocked faces
			std::vector<int> blocked_F;
			blocked_F.clear();
			for (int f = 0; f < F_accessibility.size(); f++)
			{
				if (F_accessibility[f] == NEITHER && !is_cutting_face.at(f))
					blocked_F.push_back(f);
			}

			// Covert blocked faces to matrix
			Eigen::MatrixXi F_blocked;
			F_blocked.resize(blocked_F.size(), 3);
			for (int f = 0; f < blocked_F.size(); f++)
				F_blocked.row(f) = F_compo.row(blocked_F.at(f));


			// Voxelize the blocked part
			if (blocked_F.size() > 0)
			{
				int voxel_num = voxelize_slice(slice_idx, voxel_size, thickness, area,
											   slice_dir, 
											   blocked_F, F_blocked,
											   V_compo, V_slice, F_slice, compo_areas,
											   basedir, outname, print_debug_info);
				current_slice_info.compo_2_voxels.at(c) = voxel_num;
				printf("    Component %d has %d voxels\n", c, voxel_num);
			}
			else
			{
				current_slice_info.compo_2_voxels.at(c) = 0;
				printf("    Component %d has no blocked area\n", c);
			}
		}

		slice_infos.push_back(current_slice_info);

		int n_voxels = 0;
		for (int c = 0; c < current_slice_info.num_compo; c++)
			n_voxels += current_slice_info.compo_2_voxels.at(c);

		if (print_debug_info)
			printf("  # Voxel: %d\n", n_voxels);

		return n_voxels;
	}
}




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
	std::string modelname)
{
	//printf("\nDirection idx: %d\n", current_dir_info.dir_idx);
	//printf("Slicing directions: (%f, %f, %f)\n", slice_dir.x(), slice_dir.y(), slice_dir.z());

	// Translation step size
	double t_size = thickness / ((N_TRANSLATIONS / 2.0) + 0.1);

	double max_continuous_area = 0.0;
	int min_voxels = 100000;


	// Iterate over different translation
	for (int t_idx = 0; t_idx < N_TRANSLATIONS; t_idx++)
	{
		printf("\nt %d:\n", t_idx);

		// Set up the stock geometry
		// Rotate the stock
		Eigen::MatrixXd current_stock_V = V_stock * current_dir_info.rotation;

		// Translate the stock
		Eigen::Vector3d current_trans;
		// Start from near 
		if (t_idx < N_TRANSLATIONS * 0.5)
		{
			// Move the slice to the starting point
			current_trans = current_dir_info.translation_near + slice_dir * ((t_idx + 1) * t_size);
			current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
		}
		else
		{
			current_trans = current_dir_info.translation_far - slice_dir * ((t_idx - N_TRANSLATIONS * 0.5 + 1) * t_size);
			current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
		}


		// Record slice information for current t_idx 
		std::vector<SLICE_INFO> slice_infos;

		int slice_idx = 0;
		int total_voxels = 0;
		int intersection_voxels = 0;

		/// ===================================================================
		/// Slice the model
		do {
			intersection_voxels = slice(slice_level, m_c_idx, current_dir_info.dir_idx, t_idx, slice_idx,
										slice_dir,
										V, F, prev_cutting_faces,
										current_stock_V, F_stock,
										thickness, voxel_size, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit,
										basedir, modelname,
										slice_infos);

			// Record the voxels for each slice
			if (intersection_voxels > -1)
			{
				total_voxels += intersection_voxels;
				slice_idx++;
			}

			// Move the slice
			if (t_idx < N_TRANSLATIONS * 0.5)
				move_stock_by_dir(thickness, slice_dir, current_stock_V);
			else
			{
				Eigen::Vector3d slicing_dir_reverse = -1.0 * slice_dir;
				move_stock_by_dir(thickness, slicing_dir_reverse, current_stock_V);
			}
		} while ((intersection_voxels > -1) || (slice_idx == 0));

		if (print_debug_info)
			printf("\nTotal occluded voxels: %d (t_idx = %d)\n", total_voxels, t_idx);


		// Store slice informations for current t
		current_dir_info.t_2_slice_infos.at(t_idx) = slice_infos;

		// Find the minimum voxels
		current_dir_info.t_2_voxels.at(t_idx) = total_voxels;
		if (total_voxels < min_voxels)
		{
			min_voxels = total_voxels;
			current_dir_info.min_voxel_t_idx = t_idx;
		}

		// Get the continuous slices info 
		get_continuous_slices(t_idx, max_continuous_area, slice_infos, current_dir_info);
	}


	// Print out the t_idx infomation
	//std::cout << "\nt info:" << std::endl;
	for (int t = 0; t < N_TRANSLATIONS; t++)
	{
		std::vector<int> &continuous_slices = current_dir_info.t_2_continuous_slices.at(t);
		std::string info = "";
		for (int cs = 0; cs < continuous_slices.size() - 1; cs += 2)
		{
			if ((cs + 1) < continuous_slices.size())
			{
				if (continuous_slices.at(cs) == continuous_slices.at(cs + 1))
				{
					std::string temp = "[" + std::to_string(continuous_slices.at(cs)) + "]";
					info += temp;
				}
				else
				{
					std::string temp = "[" + std::to_string(continuous_slices.at(cs)) + " " + std::to_string(continuous_slices.at(cs + 1)) + "]";
					info += temp;
				}
			}
		}
	
		std::vector<int> &partically_slices = current_dir_info.t_2_partially_slices.at(t);
		std::string info2 = "";
		for (int ps = 0; ps < partically_slices.size(); ps++)
		{
			std::string temp = std::to_string(partically_slices.at(ps)) + " ";
			info2 += temp;
		}
	
		printf("%d: #voxel %d; continuous area: %f; continuous slices: %s; partically slices: %s\n" ,
				t,
				current_dir_info.t_2_voxels.at(t),
				current_dir_info.t_2_continuous_area.at(t),
				info.c_str(),
				info2.c_str());
	}
}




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
	std::string modelname)
{
	
	//std::cout << "Getting slices..." << std::endl;


	// Translation step size
	double t_size = thickness / ((N_TRANSLATIONS / 2.0) + 0.1);

	// Set up the stock geometry
	// Rotate the stock
	Eigen::MatrixXd current_stock_V = V_stock * current_dir_info.rotation;

	// Translate the stock
	Eigen::Vector3d current_trans;
	// Start from near 
	if (t_idx < N_TRANSLATIONS * 0.5)
	{
		// Move the slice to the starting point
		current_trans = current_dir_info.translation_near + slice_dir * ((t_idx + 1) * t_size);
		current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
	}
	else
	{
		current_trans = current_dir_info.translation_far - slice_dir * ((t_idx - N_TRANSLATIONS * 0.5 + 1) * t_size);
		current_stock_V = current_stock_V.rowwise() + current_trans.transpose();
	}


	/// ===================================================================
	/// Slice the model
	int slice_idx = 0;
	do {
		// Get the intersection
		Eigen::MatrixXd V_slice;
		Eigen::MatrixXi F_slice;
		Eigen::VectorXi new_faces;
		igl::copyleft::cgal::mesh_boolean(V, F, current_stock_V, F_stock, igl::MESH_BOOLEAN_TYPE_INTERSECT, V_slice, F_slice, new_faces);

		if (V_slice.rows() == 0 || F_slice.rows() == 0)
		{
			// No intersection
			//if (print_debug_info)
			//	std::cout << "Current slice has no intersection with the mesh! Moving the slice!" << std::endl;
		
			break;
		}
		else
		{
			//std::cout << "\nSlice: " << slice_idx << std::endl;

			// Divide connected components
			std::vector<Eigen::MatrixXd> component_Vs;
			std::vector<Eigen::MatrixXi> component_Fs;
			std::vector<std::vector<bool>> component_cutting_faces;
			int n_components = divide_connected_components(F.rows(), V_slice, F_slice, new_faces, prev_cutting_faces, component_Vs, component_Fs, component_cutting_faces);


			for (int c = 0; c < n_components; c++)
			{
				Eigen::MatrixXd V_compo = component_Vs.at(c);
				Eigen::MatrixXi F_compo = component_Fs.at(c);

				/// Check the accessibility of the intersection part
				std::vector<ACCESSIBLE> F_accessibility;
				////std::cout << "  Occlusion test ......" << std::endl;
				occlusion_test(slice_dir, V_compo, F_compo,
							   thickness, ray_offset, degree_radian_epsilon, area_epsilon, n_samples_per_area_unit,
							   F_accessibility);


				/// Get the area of the component
				// exclude the intersection faces
				Eigen::VectorXd compo_areas;
				igl::doublearea(V_compo, F_compo, compo_areas);

				std::vector<bool> &is_cutting_face = component_cutting_faces.at(c);

				double area = 0.0;
				for (int f = 0; f < F_compo.rows(); f++)
				{
					if (!is_cutting_face.at(f))
						area += (0.5 * compo_areas(f));
				}

				
				// Export the slice obj file
				// filename: slicingLevel_"modelname"_modelCompoIdx_dirIdx_transIdx_"slice"_sliceIdx_"compo"_compoIdx.obj
				std::string outname = std::to_string(slice_level) + "_" +
					modelname + "_" + std::to_string(m_c_idx) + "_" +
					std::to_string(dir_idx) + "_" +
					std::to_string(t_idx) + "_slice_" +
					std::to_string(slice_idx) + "_compo_" +
					std::to_string(c);
				std::string mtuname = modelname + "_occlusion";
				//simple_export_to_OBJ(basedir, mtuname, outname, V_compo, F_compo, F_accessibility);
				simple_export_wit_intersection_to_OBJ(basedir, mtuname, outname, V_compo, F_compo, F_accessibility, is_cutting_face);
			
				/// Voxelize the blocked faces
				///
				// Get the blocked faces
				std::vector<int> blocked_F;
				blocked_F.clear();
				for (int f = 0; f < F_accessibility.size(); f++)
				{
					if (F_accessibility[f] == NEITHER && !is_cutting_face.at(f))
						blocked_F.push_back(f);
				}

				// Covert blocked faces to matrix
				Eigen::MatrixXi F_blocked;
				F_blocked.resize(blocked_F.size(), 3);
				for (int f = 0; f < blocked_F.size(); f++)
					F_blocked.row(f) = F_compo.row(blocked_F.at(f));

				// Voxelize the blocked part
				if (blocked_F.size() > 0)
				{
					int voxel_num = voxelize_slice(slice_idx, voxel_size, thickness, area,
												   slice_dir,
												   blocked_F, F_blocked,
												   V_compo,
												   V_slice, F_slice, compo_areas,
												   basedir, outname, true);
					
					printf("Slice %d, component %d has %d voxels\n", slice_idx, c, voxel_num);
				}			
			}

			// Move the slice
			if (t_idx < N_TRANSLATIONS * 0.5)
				move_stock_by_dir(thickness, slice_dir, current_stock_V);
			else
			{
				Eigen::Vector3d slicing_dir_reverse = -1.0 * slice_dir;
				move_stock_by_dir(thickness, slicing_dir_reverse, current_stock_V);
			}
			
			slice_idx++;
		}

		
	} while ((slice_idx < num_slices) || (slice_idx == 0));
}





/// ===================================================================
/// Calculate the surface area of consecutive occlusion-free slices
///    - e.g. [0, 0, 1, 3] => slice 0 (might has multiple connected components), 
///							  slice 1, slice 2, slice 3 are occlusion-free
void get_continuous_slices(
	int t_idx,
	double & max_continuous_area,
	std::vector<SLICE_INFO> & slice_infos,
	DIR_INFO & current_dir_info)
{
	// Find the consecutive slices
	std::vector<int> continuous_non_occluded_slices;
	std::vector<int> slices_partially;

	bool first = true;
	for (int s = 0; s < slice_infos.size(); s++)
	{
		int n_voxels = 0;
		for (int c = 0; c < slice_infos.at(s).num_compo; c++)
			n_voxels += slice_infos.at(s).compo_2_voxels.at(c);

		if (n_voxels == 0 && first)
		{
			continuous_non_occluded_slices.push_back(s);
			first = false;
			if (s == (slice_infos.size() - 1))
				continuous_non_occluded_slices.push_back(s);
		}
		else if (n_voxels == 0 && s == (slice_infos.size() - 1))
		{
			continuous_non_occluded_slices.push_back(s);
		}
		else if (n_voxels > 0)
		{
			if (!first)
			{
				continuous_non_occluded_slices.push_back(s - 1);
				first = true;
			}

			// Including components that are occlusion free
			for (int c = 0; c < slice_infos.at(s).num_compo; c++)
			{
				if (slice_infos.at(s).compo_2_voxels.at(c) == 0)
				{
					slices_partially.push_back(s);
					break;
				}
			}
		}
	}
	current_dir_info.t_2_continuous_slices.at(t_idx) = continuous_non_occluded_slices;
	current_dir_info.t_2_partially_slices.at(t_idx) = slices_partially;

	// Calculate continuous surface area
	if (continuous_non_occluded_slices.size() % 2 != 0)
	{
		//std::cout << "Something wrong when find the intervals!" << std::endl;
		//printf("# continuous_non_occluded_slices: %d\n", continuous_non_occluded_slices.size());
		//for (int k = 0; k < continuous_non_occluded_slices.size(); k++)
		//	std::cout << continuous_non_occluded_slices.at(k) << " ";
		//std::cout << std::endl;
		current_dir_info.t_2_continuous_area.at(t_idx) = 0.0;
	}
	else
	{
		double continuous_area = 0.0;
		for (int n = 0; n < continuous_non_occluded_slices.size(); n += 2)
		{
			int start_idx = continuous_non_occluded_slices.at(n);
			int end_idx = continuous_non_occluded_slices.at(n + 1);

			for (int s = start_idx; s <= end_idx; s++)
			{
				SLICE_INFO &a_slice_info = slice_infos.at(s);
				for (int c = 0; c < a_slice_info.num_compo; c++)
				{
					if (a_slice_info.compo_2_voxels.at(c) == 0)
						continuous_area += a_slice_info.compo_2_areas.at(c);
				}
			}
		}
		current_dir_info.t_2_continuous_area.at(t_idx) = continuous_area;

		if (max_continuous_area < continuous_area)
		{
			max_continuous_area = continuous_area;
			current_dir_info.max_area_t_idx = t_idx;
		}
	}
}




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
	std::vector<std::tuple<int, int, int, int, int, int>> & final_slices)
{
	// Translation step size
	double t_size = thickness / ((N_TRANSLATIONS / 2.0) + 0.1);

	int t_idx = current_dir_info.max_area_t_idx;
	int dir_idx = current_dir_info.dir_idx;

	Eigen::Matrix3d dir_rotation = current_dir_info.rotation;
	Eigen::Vector3d dir_translation;
	if (t_idx < N_TRANSLATIONS * 0.5)
		dir_translation = current_dir_info.translation_near + slice_dir * ((t_idx + 1) * t_size);
	else
		dir_translation = current_dir_info.translation_far - slice_dir * ((t_idx - N_TRANSLATIONS * 0.5 + 1) * t_size);

	std::vector<int> & continuous_slices = current_dir_info.t_2_continuous_slices.at(t_idx);
	std::vector<int> & partically_slices = current_dir_info.t_2_partially_slices.at(t_idx);
	int n_slices = current_dir_info.t_2_slice_infos.at(t_idx).size();
	

	left_V = V;
	left_F = F;
	left_cutting_faces = prev_cutting_faces;

	Eigen::MatrixXd V_temp;
	Eigen::MatrixXi F_temp;


	// Construct stock geometry representing those slices
	Eigen::MatrixXd V_stock_combined;
	Eigen::Vector3d trans_combined;


	for (int n = 0; n < continuous_slices.size() - 1; n += 2)
	{
		int start_idx = continuous_slices.at(n);
		int end_idx = continuous_slices.at(n + 1);
		//std::cout << start_idx << std::endl;
		//std::cout << end_idx << std::endl;

		// Scale the z axis of original stock geometry
		int n_s = end_idx - start_idx + 1;
		Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
		scaleM(2, 2) = n_s;
		V_stock_combined = V_stock * scaleM;

		// Rotate the stock
		V_stock_combined = V_stock_combined * dir_rotation;

		// Translate to correct place
		if (t_idx < N_TRANSLATIONS * 0.5)
			trans_combined = dir_translation + slice_dir * (thickness * start_idx + 0.5 * (thickness * (n_s - 1)));
		else
			trans_combined = dir_translation - slice_dir * (thickness * start_idx + 0.5 * (thickness * (n_s - 1)));

		V_stock_combined = V_stock_combined.rowwise() + trans_combined.transpose();
		//std::string stock_file = basedir + "/" + std::to_string(slice_level) + "_" + std::to_string(max_idx) + "_" + modelname + "_stock.obj";
		//igl::writeOBJ(stock_file, V_stock_combined, F_stock);

		// Get the left model
		Eigen::VectorXi new_faces;
		igl::copyleft::cgal::mesh_boolean(left_V, left_F, V_stock_combined, F_stock, igl::MeshBooleanType::MESH_BOOLEAN_TYPE_MINUS, V_temp, F_temp, new_faces);
		//std::string left_file = basedir + "/" + std::to_string(slice_level) + "_" + std::to_string(max_idx) + "_" + modelname + "_left" + std::to_string(n) + ".obj";
		//igl::writeOBJ(left_file, V_temp, F_temp);

		// Get the cutting faces
		std::vector<bool> temp_cutting_faces;
		temp_cutting_faces.resize(F_temp.rows(), false);
		for (int f = 0; f < F_temp.rows(); f++)
		{
			if (new_faces(f) >= left_F.rows())
				temp_cutting_faces.at(f) = true;
			else if (left_cutting_faces.at(new_faces(f)))
				temp_cutting_faces.at(f) = true;
		}
		
		left_V = V_temp;
		left_F = F_temp;
		left_cutting_faces = temp_cutting_faces;

		
		for (int s = start_idx; s <= end_idx; s++)
		{
			if (std::find(partically_slices.begin(), partically_slices.end(), s) == partically_slices.end())
			{
				for (int c = 0; c < current_dir_info.t_2_slice_infos.at(t_idx).at(s).num_compo; c++)
				{
					std::tuple<int, int, int, int, int, int> info = std::make_tuple(slice_level, m_c_idx, dir_idx, t_idx, s, c);
					final_slices.push_back(info);
				}
			}
		}
	}

	//std::string outname = basedir + "/" + std::to_string(slice_level) + "_" +
	//					  modelname + "_" + std::to_string(m_c_idx) + "_" +
	//					  std::to_string(dir_idx) + "_" +
	//					  std::to_string(t_idx) + "_left" + ".obj";
	//std::string mtuname = basedir + "/" + std::to_string(slice_level) + "_" +
	//					  modelname + "_" + std::to_string(m_c_idx) + "_" +
	//					  std::to_string(dir_idx) + "_" +
	//					  std::to_string(t_idx) + "_left" + ".mtl";
	//std::vector<int> colored_tris;
	//for (int f = 0; f < left_F.rows(); f++)
	//{
	//	if (left_cutting_faces.at(f))
	//		colored_tris.push_back(f);
	//}
	//export_with_colored_tri(outname, mtuname, left_V, left_F, colored_tris);


	// Handle slices that might have some connected components that are valid
	if (partically_slices.size() > 0)
	{
		for (int ps = 0; ps < partically_slices.size(); ps++)
		{
			int s_i = partically_slices.at(ps);
			SLICE_INFO &a_slice_info = current_dir_info.t_2_slice_infos.at(t_idx).at(s_i);

			for (int c = 0; c < a_slice_info.num_compo; c++)
			{
				if (a_slice_info.compo_2_voxels.at(c) == 0)
				{
					std::tuple<int, int, int, int, int, int> info = std::make_tuple(slice_level, m_c_idx, dir_idx, t_idx, s_i, c);
					final_slices.push_back(info);

					std::vector<bool> &cutting_faces = a_slice_info.compo_2_cutting_faces.at(c);

					// Slice them off
					// component that is perfect
					std::string outname = std::to_string(slice_level) + "_" +
										  modelname + "_" + std::to_string(m_c_idx) + "_" +
										  std::to_string(dir_idx) + "_" +
										  std::to_string(t_idx) + "_slice_" +
										  std::to_string(s_i) + "_compo_" +
										  std::to_string(c) + ".obj";
					std::string compo_filename = basedir + "/" + outname;

					Eigen::MatrixXd V_compo;
					Eigen::MatrixXi F_compo;
					igl::readOBJ(compo_filename, V_compo, F_compo);

					Eigen::Vector3d V_barycenter;
					get_mesh_barycenter(V_compo, V_barycenter);

					// Move to origin
					Eigen::MatrixXd new_V_compo = V_compo.rowwise() - V_barycenter.transpose();
					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_move_to_origin.obj";
					igl::writeOBJ(outname, new_V_compo, F_compo);

					// Rotate the component
					Eigen::Vector3d pole(0.0, 0.0, 1.0);
					Eigen::Vector3d u = pole.cross(slice_dir);
					u.normalize();
					double theta = acos(pole.dot(slice_dir));

					Eigen::Matrix3d rot = Eigen::Matrix3d::Identity();
					if (slice_dir == -pole)
					{
						rot(1, 1) = -1;
						rot(2, 2) = -1;
					}
					else if (slice_dir != pole)
						get_rotation_m(u, theta, rot);

					// Rotate the slice
					Eigen::MatrixXd rotated_V_compo = new_V_compo * rot;
					Eigen::Vector3d rotated_V_min = rotated_V_compo.colwise().minCoeff();
					Eigen::Vector3d rotated_V_max = rotated_V_compo.colwise().maxCoeff();
					bool is_smaller_thick = (std::abs(rotated_V_max.z() - rotated_V_min.z()) - thickness) < 0.0001;
					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_rotate_to_origin.obj";
					igl::writeOBJ(outname, rotated_V_compo, F_compo);

					double grow_dis = 0.5 * (rotated_V_max.z() - rotated_V_min.z());

					// Scale the component 
					Eigen::Matrix3d scale = Eigen::Matrix3d::Identity();
					scale(0, 0) = 1.5;
					scale(1, 1) = 1.5;
					Eigen::MatrixXd scaled_V_compo = rotated_V_compo * scale;

					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_scale_to_origin.obj";
					igl::writeOBJ(outname, scaled_V_compo, F_compo);


					// Use convex_hull
					Eigen::MatrixXd scaled_compo_convex_hull_V;
					Eigen::MatrixXi scaled_compo_convex_hull_F;
					igl::copyleft::cgal::convex_hull(scaled_V_compo, scaled_compo_convex_hull_V, scaled_compo_convex_hull_F);

					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_scale_to_origin_convex_hull.obj";
					igl::writeOBJ(outname, scaled_compo_convex_hull_V, scaled_compo_convex_hull_F);


					// Rotate it back
					Eigen::Matrix3d rot_inverse = rot.inverse();
					scaled_V_compo = scaled_compo_convex_hull_V * rot_inverse;
					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_scale_rotate_back.obj";
					igl::writeOBJ(outname, scaled_V_compo, F_compo);

					// Move back to original location
					scaled_V_compo = scaled_V_compo.rowwise() + V_barycenter.transpose();
					// Extend a bit along slicing directions
					std::set<int> v_on_cutting_faces;
					for (int f = 0; f < F_compo.rows(); f++)
					{
						if (cutting_faces.at(f))
							for (int i = 0; i < 3; i++)
							{
								v_on_cutting_faces.insert(F_compo(f, 0));
								v_on_cutting_faces.insert(F_compo(f, 1));
								v_on_cutting_faces.insert(F_compo(f, 2));
							}
					}
					Eigen::MatrixXd N_v;
					igl::per_vertex_normals(V_compo, F_compo, N_v);
					for (int v = 0; v < scaled_V_compo.rows(); v++)
					{
						if (v_on_cutting_faces.find(v) == v_on_cutting_faces.end())
						{	
							if (N_v.row(v).dot(slice_dir) > 0)
								scaled_V_compo.row(v) = scaled_V_compo.row(v) + grow_dis * slice_dir.transpose();
							else if (N_v.row(v).dot(slice_dir) < 0)
								scaled_V_compo.row(v) = scaled_V_compo.row(v) - grow_dis * slice_dir.transpose();
						}
					}
					

					outname = basedir + "/" + std::to_string(slice_level) + "_" +
						modelname + "_" + std::to_string(m_c_idx) + "_" +
						std::to_string(dir_idx) + "_" +
						std::to_string(t_idx) + "_slice_" +
						std::to_string(s_i) + "_compo_" +
						std::to_string(c) + "_scaled.obj";
					igl::writeOBJ(outname, scaled_V_compo, F_compo);


					// Boolean - minus off that component
					// Get the left model
					Eigen::VectorXi new_faces;
					igl::copyleft::cgal::mesh_boolean(left_V, left_F, scaled_V_compo, F_compo, igl::MeshBooleanType::MESH_BOOLEAN_TYPE_MINUS, V_temp, F_temp, new_faces);
					//std::string left_file = basedir + "/" + std::to_string(slice_level) + "_" + std::to_string(max_idx) + "_" + modelname + "_left" + std::to_string(n) + ".obj";
					//igl::writeOBJ(left_file, V_temp, F_temp);

					// Get the cutting faces
					std::vector<bool> temp_cutting_faces;
					temp_cutting_faces.resize(F_temp.rows(), false);
					for (int f = 0; f < F_temp.rows(); f++)
					{
						if (new_faces(f) >= left_F.rows())
							temp_cutting_faces.at(f) = true;
						else if (left_cutting_faces.at(new_faces(f)))
							temp_cutting_faces.at(f) = true;
					}

					left_V = V_temp;
					left_F = F_temp;
					left_cutting_faces = temp_cutting_faces;
				}
			}
		}
	}
}




/// ==================================================================
/// Determine if a slice is too thin to mill
///  0 -> positive direction is skinny, looking for neighbor slices with higher idx
///  1 -> negative direction is skinny, looking for neighbor slices with lower idx
///  2 -> both directions are skinny, need to looking for neighbors from both sides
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
	std::string modelname)
{
	int is_skinny = -1;

	Eigen::MatrixXd N_faces;
	igl::per_face_normals_stable(slice_V, slice_F, N_faces);


	std::vector<bool> is_nearly_orthogonal_face(slice_F.rows(), false);
	std::vector<bool> is_on_positive_cutting_face(slice_F.rows(), false);
	std::vector<bool> is_on_negative_cutting_face(slice_F.rows(), false);

	std::vector<double> face_distance(slice_F.rows(), 0.0);

	for (int f = 0; f < slice_F.rows(); f++)
	{
		Eigen::Vector3d f_n = N_faces.row(f);

		double cos_angle = f_n.dot(slice_dir);
		if (cos_angle > 0.9999)
		{
			is_nearly_orthogonal_face.at(f) = true;

			Eigen::Vector3d point = slice_V.row(slice_F(f, 0));
			Eigen::Vector3d point_vec = point - starting_trans;
			double dis = point_vec.dot(slice_dir);

			double stock_dis = slice_idx * thickness + thickness * 0.5;
			if (std::abs(stock_dis - dis) < 0.0001)
				is_on_positive_cutting_face.at(f) = true;
			else
				face_distance.at(f) = dis - (stock_dis - thickness);
		}
		else if (cos_angle < -0.9999)
		{
			is_nearly_orthogonal_face.at(f) = true;
			
			Eigen::Vector3d point = slice_V.row(slice_F(f, 0));
			Eigen::Vector3d point_vec = point - starting_trans;
			double dis = point_vec.dot(slice_dir);

			double stock_dis = (slice_idx - 1) * thickness + thickness * 0.5;
			if (std::abs(stock_dis - dis) < 0.0001)
				is_on_negative_cutting_face.at(f) = true;
			else
				face_distance.at(f) = (stock_dis + thickness) - dis;
		}
		else if (cos_angle > cos(M_PI / 16.0))  // nearly orthogonal face
		{
			is_nearly_orthogonal_face.at(f) = true;
			
			Eigen::Vector3d point;
			get_tri_centroid(f, slice_V, slice_F, point);
			Eigen::Vector3d point_vec = point - starting_trans;
			double dis = point_vec.dot(slice_dir);

			double stock_dis = (slice_idx - 1) * thickness + thickness * 0.5;
			
			face_distance.at(f) = dis - stock_dis;
		}
		else if (cos_angle < cos(M_PI - M_PI / 16.0))
		{
			is_nearly_orthogonal_face.at(f) = true;

			Eigen::Vector3d point;
			get_tri_centroid(f, slice_V, slice_F, point);
			Eigen::Vector3d point_vec = point - starting_trans;
			double dis = point_vec.dot(slice_dir);

			double stock_dis = slice_idx * thickness + thickness * 0.5;

			face_distance.at(f) = stock_dis - dis;
		}
	}

	std::vector<int> face_colors(slice_F.rows());
	for (int f = 0; f < slice_F.rows(); f++)
	{
		// if not cutting faces
		if (!is_on_negative_cutting_face.at(f) && !is_on_positive_cutting_face.at(f))
		{
			face_colors.at(f) = 0;
			
			if (is_nearly_orthogonal_face.at(f))
			{
				if (face_distance.at(f) < thin_epsilon)
				{
					Eigen::Vector3d face_normal = N_faces.row(f);
					if (face_normal.dot(slice_dir) < 0)
					{
						//std::cout << f << std::endl;
						face_colors.at(f) = 1;
						if (is_skinny == -1)
							is_skinny = 0;
						else if (is_skinny == 1)
						{
							is_skinny = 2;
							face_colors.at(f) = 3;
						}

					}
					else
					{
						//std::cout << f << std::endl;
						face_colors.at(f) = 2;
						if (is_skinny == -1)
							is_skinny = 1;
						else if (is_skinny == 0)
						{
							is_skinny = 2;
							face_colors.at(f) = 3;
						}
					}
				}
			}
		}
		else
			face_colors.at(f) = 4;
	}

	std::string outname = slice_name + "_skinny";
	export_with_skinny(basedir, modelname, outname, slice_V, slice_F, face_colors);

	return is_skinny;
}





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
	std::string modelname)
{
	std::vector<std::unordered_set<int>> interval_nearly_orthogonal_face(intervals.size());
	
	// positive: distance between near plane; negative: distance between far plane
	std::vector<std::vector<std::pair<int, double>>> interval_face_dis(intervals.size());
	
	//std::vector<std::vector<int>> interval_nearly_orthogonal_face(intervals.size());
	//std::vector<std::vector<double>> interval_face_dis(intervals.size()); // positive: distance between near plane; negative: distance between far plane

	Eigen::MatrixXd N_faces, N_vertices;
	igl::per_face_normals_stable(V, F, N_faces);
	compute_vertex_normal2(V, F, F_area, is_cutting_face, N_faces, N_vertices);

	is_intervals_skinny.resize(intervals.size());
	intervals_skinny_min_dis.resize(intervals.size());
	intervals_skinny_max_dis.resize(intervals.size());
	for (int i = 0; i < intervals.size(); i++)
	{
		std::pair<bool, bool> is_a_interval_skinny(false, false);
		is_intervals_skinny.at(i) = is_a_interval_skinny;
		
		std::pair<double, double> is_a_interval_skinny_min_dis(-1.0, -1.0);
		intervals_skinny_min_dis.at(i) = is_a_interval_skinny_min_dis;

		std::pair<double, double> is_a_interval_skinny_max_dis(-1.0, -1.0);
		intervals_skinny_max_dis.at(i) = is_a_interval_skinny_max_dis;
	}
	 
	for (int f = 0; f < F.rows(); f++)
	{
		if (!is_cutting_face.at(f) && F_area(f) != 0.0)
		{
			Eigen::Vector3d f_n = N_faces.row(f);

			for (int i = 0; i < intervals.size(); i++)
			{
				double start_dis = intervals.at(i).first;
				double end_dis = intervals.at(i).second;

				for (int v = 0; v < 3; v++)
				{
					Eigen::Vector3d v_i = V.row(F(f, v));
					Eigen::Vector3d dis_vec = v_i - near_pos;
					double dis = dis_vec.dot(slice_dir);

					if (dis >= start_dis && dis < end_dis)
					{
						double cos_angle = f_n.dot(slice_dir);

						if (cos_angle > cos(M_PI / 20.0))
						{
							interval_nearly_orthogonal_face.at(i).insert(f);
							break;
						}
						else if (cos_angle < cos(M_PI - M_PI / 20.0))
						{
							interval_nearly_orthogonal_face.at(i).insert(f);
							break;
						}
						else
						{
							// Check if the vertices are nearly  orthogonal
							for (int v = 0; v < 3; v++)
							{
								Eigen::Vector3d v_n = N_vertices.row(F(f, v));
								cos_angle = v_n.dot(slice_dir);

								if (cos_angle > cos(M_PI / 20.0))
								{
									interval_nearly_orthogonal_face.at(i).insert(f);
									break;
								}
								else if (cos_angle < cos(M_PI - M_PI / 20.0))
								{
									interval_nearly_orthogonal_face.at(i).insert(f);
									break;
								}
							}
						}
					}
				}
			}
		}
	}


	std::vector<int> colored_tris;
	//for (int i = 0; i < interval_nearly_orthogonal_face.size(); i++)
	//{
	//	std::unordered_set<int> nearly_orthogonal_face = interval_nearly_orthogonal_face.at(i);
	//	for (int i : nearly_orthogonal_face)
	//		colored_tris.push_back(i);
	//}
	std::string outname = basedir + "/" + modelname + "_nearly_orthogonal_face.obj";
	std::string mtuname = modelname + "_nearly_orthogonal_face.mtl";
	std::string mtufile = basedir + "/" + mtuname;
	//export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);


	for (int i = 0; i < intervals.size(); i++)
	{
		double start_dis = intervals.at(i).first;
		double end_dis = intervals.at(i).second;

		std::unordered_set<int> nearly_orthogonal_face = interval_nearly_orthogonal_face.at(i);

		for (int f : nearly_orthogonal_face)
		{
			Eigen::Vector3d f_n = N_faces.row(f);
			if (f_n.dot(slice_dir) > 0)
			{
				double shortest_dis_f = 1000.0;
				for (int v = 0; v < 3; v++)
				{
					Eigen::Vector3d dis_vec = V.row(F(f, v)) - near_pos.transpose();
					double dis = dis_vec.dot(slice_dir);
					if (dis < shortest_dis_f)
						shortest_dis_f = dis;
				}

				double height = shortest_dis_f - start_dis;

				std::pair<int, double> f_dis_pair(f, height);
				interval_face_dis.at(i).push_back(f_dis_pair);
			}
			else
			{
				double longest_dis_f = -1000.0;
				for (int v = 0; v < 3; v++)
				{
					Eigen::Vector3d dis_vec = V.row(F(f, v)) - near_pos.transpose();
					double dis = dis_vec.dot(slice_dir);
					if (dis > longest_dis_f)
						longest_dis_f = dis;
				}

				double height = (end_dis - longest_dis_f) * -1.0;

				std::pair<int, double> f_dis_pair(f, height);
				interval_face_dis.at(i).push_back(f_dis_pair);
			}
		}
	}


	colored_tris.clear();
	for (int i = 0; i < intervals.size(); i++)
	{
		// need to find the maximum distance with in thin_epsilon
		double min_near_dis_in_epsilon = 1000.0;
		double min_far_dis_in_epsilon = 1000.0;

		double max_near_dis_in_epsilon = -1000.0;
		double max_far_dis_in_epsilon = -1000.0;

		// Get the faces could be skinny
		for (int f = 0; f < interval_face_dis.at(i).size(); f++)
		{
			if (interval_face_dis.at(i).at(f).second > 0)
			{
				double distance = interval_face_dis.at(i).at(f).second;
				if (distance < thin_epsilon && distance > (0.1 * thin_epsilon))
				{
					colored_tris.push_back(interval_face_dis.at(i).at(f).first);

					is_intervals_skinny.at(i).first = true;

					if (distance < min_near_dis_in_epsilon)
						min_near_dis_in_epsilon = distance;

					if (distance > max_near_dis_in_epsilon)
						max_near_dis_in_epsilon = distance;
				}
			}
			else
			{
				double distance = std::abs(interval_face_dis.at(i).at(f).second);
				if (distance < thin_epsilon && distance > (0.1 * thin_epsilon))
				{
					colored_tris.push_back(interval_face_dis.at(i).at(f).first);

					is_intervals_skinny.at(i).second = true;

					if (distance < min_far_dis_in_epsilon)
						min_far_dis_in_epsilon = distance;

					if (distance > max_far_dis_in_epsilon)
						max_far_dis_in_epsilon = distance;
				}
			}
		}

		if (min_near_dis_in_epsilon != 1000.0)
			intervals_skinny_min_dis.at(i).first = min_near_dis_in_epsilon;
		else
			intervals_skinny_min_dis.at(i).first = -1.0;


		if (min_far_dis_in_epsilon != 1000.0)
			intervals_skinny_min_dis.at(i).second = min_far_dis_in_epsilon;
		else
			intervals_skinny_min_dis.at(i).second = -1.0;


		if (max_near_dis_in_epsilon != -1000.0)
			intervals_skinny_max_dis.at(i).first = max_near_dis_in_epsilon;
		else
			intervals_skinny_max_dis.at(i).first = -1.0;


		if (max_far_dis_in_epsilon != -1000.0)
			intervals_skinny_max_dis.at(i).second = max_far_dis_in_epsilon;
		else
			intervals_skinny_max_dis.at(i).second = -1.0;
	}


	outname = basedir + "/" + modelname + "_skinny_part.obj";
	mtuname = modelname + "_skinny_part.mtl";
	mtufile = basedir + "/" + mtuname;
	export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);
}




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
	std::string modelname)
{

	bool is_grow = false;

	new_interval.clear();
	
	for (int i = 0; i < old_interval.size(); i++)
	{		
		double interval_dis = old_interval.at(i).second - old_interval.at(i).first;

		if (is_intervals_skinny.at(i).first)
		{
			if (i == 0)
			{
				//printf("There are skinny parts on the first slice, but no where to grow!\n");
			}
			else 
			{
				double prev_interval_dis = old_interval.at(i - 1).second - old_interval.at(i - 1).first;
				double grow_dis = intervals_skinny_max_dis.at(i).first + (0.1 * thin_epsilon);
				if ((prev_interval_dis + grow_dis) <= thickness)
				{
					if (interval_change_dir_from_last_step.at(i - 1).second != 1)
					{
						old_interval.at(i - 1).second += grow_dis;
						old_interval.at(i).first += grow_dis;

						interval_change_dir_from_last_step.at(i - 1).second = 0;
						interval_change_dir_from_last_step.at(i).first = 0;
					}
					else
					{
						// only shrink prev interval
						grow_dis = thin_epsilon - intervals_skinny_min_dis.at(i).first + (0.1 * thin_epsilon);
						old_interval.at(i - 1).second -= grow_dis;
						old_interval.at(i).first -= grow_dis;

						interval_change_dir_from_last_step.at(i - 1).second = 1;
						interval_change_dir_from_last_step.at(i).first = 1;
					}
				}
				else
				{
					// only shrink prev interval
					grow_dis = thin_epsilon - intervals_skinny_min_dis.at(i).first + (0.1 * thin_epsilon);
					old_interval.at(i - 1).second -= grow_dis;
					old_interval.at(i).first -= grow_dis;

					interval_change_dir_from_last_step.at(i - 1).second = 1;
					interval_change_dir_from_last_step.at(i).first = 1;
				}
				
				is_grow = true;
			}
		}

		if (is_intervals_skinny.at(i).second)
		{
			if (i == old_interval.size() - 1)
			{
				//printf("There are skinny parts on the last slice, but no where to grow!\n");
			}
			else
			{
				double next_interval_dis = old_interval.at(i + 1).second - old_interval.at(i + 1).first;
				double grow_dis = thin_epsilon - intervals_skinny_min_dis.at(i).second + (0.1 * thin_epsilon);
				
				if ((interval_dis + grow_dis) <= thickness)
				{
					if (interval_change_dir_from_last_step.at(i + 1).first != 1)
					{
						old_interval.at(i).second += grow_dis;
						old_interval.at(i + 1).first += grow_dis;

						interval_change_dir_from_last_step.at(i).second = 0;
						interval_change_dir_from_last_step.at(i + 1).first = 0;
					}
					else
					{
						grow_dis = intervals_skinny_max_dis.at(i).second + (0.1 * thin_epsilon);
						old_interval.at(i).second -= grow_dis;
						old_interval.at(i + 1).first -= grow_dis;

						interval_change_dir_from_last_step.at(i).second = 1;
						interval_change_dir_from_last_step.at(i + 1).first = 1;
					}
				}
				else
				{
					grow_dis = intervals_skinny_max_dis.at(i).second + (0.1 * thin_epsilon);
					old_interval.at(i).second -= grow_dis;
					old_interval.at(i + 1).first -= grow_dis;

					interval_change_dir_from_last_step.at(i).second = 1;
					interval_change_dir_from_last_step.at(i + 1).first = 1;
				}

				is_grow = true;
			}
		}
	}

	// Make sure all intervals are under thickness
	if (is_grow)
	{
		double start, end;
		int thick_slice = -1;
		int reverse_slice = -1;

		for (int i = 0; i < old_interval.size(); i++)
		{
			start = old_interval.at(i).first;
			end = old_interval.at(i).second;

			//std::cout << start << std::endl;
			//std::cout << end << std::endl;
			//std::cout << (end - start) << std::endl;
			//std::cout << thickness << std::endl;
			//std::cout << thickness - (end - start) << std::endl;

			double dis = end - start;
			if (dis < thickness && dis > 0)
			{
				new_interval.push_back(old_interval.at(i));
				new_interval_change_dir_from_last_step.push_back(interval_change_dir_from_last_step.at(i));
			}
			else if (std::abs(thickness - dis) < 0.0001)
			{
				new_interval.push_back(old_interval.at(i));
				new_interval_change_dir_from_last_step.push_back(interval_change_dir_from_last_step.at(i));
			}
			else if (dis < 0)
			{
				reverse_slice = i;
				break;
			}
			else
			{
				thick_slice = i;
				break;
			}
		}

		if (thick_slice != -1)
		{
			start = old_interval.at(thick_slice).first;
			end = old_interval.at(thick_slice).second;

			double last = old_interval.at(old_interval.size() - 1).second;

			int iter = 0;
			
			while (end <= last)
			{
				if ((start + thickness) < last)
					end = start + thickness;
				else
					end = last;

				std::pair<double, double> a_new_interval(start, end);
				new_interval.push_back(a_new_interval);

				if (iter == 0)
				{
					std::pair<int, int> a_new_interval_change_dir(interval_change_dir_from_last_step.at(thick_slice).first, -1);
					new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);
				}
				else
				{
					std::pair<int, int> a_new_interval_change_dir(-1, -1);
					new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);
				}

				start = start + thickness;
				end = end + thickness;

				if (start < last && end >= last)
				{
					std::pair<double, double> last_new_interval(start, last);
					new_interval.push_back(last_new_interval);

					std::pair<int, int> a_new_interval_change_dir(-1, -1);
					new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);

					break;
				}
			}
		}


		if (reverse_slice != -1)
		{
			new_interval.clear();
			
			int start_slice = -1;
			double reverse_end = old_interval.at(reverse_slice).second;
			for (int i = reverse_slice - 1; i >= 0; i--)
			{
				if (old_interval.at(i).first < reverse_end)
				{
					start_slice = i;
					break;
				}
			}
			
			for (int i = 0; i < start_slice - 1; i++)
			{
				new_interval.push_back(old_interval.at(i));
				new_interval_change_dir_from_last_step.push_back(interval_change_dir_from_last_step.at(i));
			}


			if (start_slice == -1)
			{
				start_slice = 0;
				reverse_end = old_interval.at(start_slice + 1).second;
			}

			std::pair<double, double> a_new_interval(old_interval.at(start_slice).first, reverse_end);
			new_interval.push_back(a_new_interval);
			new_interval_change_dir_from_last_step.push_back(std::pair<int, int>(interval_change_dir_from_last_step.at(start_slice).first, 1));

			double last = old_interval.at(old_interval.size() - 1).second;
			double start = reverse_end;
			double end = start + thickness;
			if (start < last && end >= last)
			{
				std::pair<double, double> last_new_interval(start, last);
				new_interval.push_back(last_new_interval);

				std::pair<int, int> a_new_interval_change_dir(1, -1);
				new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);
			}
			else
			{
				while (end < last)
				{
					std::pair<double, double> a_new_interval(start, end);
					new_interval.push_back(a_new_interval);

					std::pair<int, int> a_new_interval_change_dir(-1, -1);
					new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);

					start = start + thickness;
					end = end + thickness;

					if (start < last && end >= last)
					{
						std::pair<double, double> last_new_interval(start, last);
						new_interval.push_back(last_new_interval);

						std::pair<int, int> a_new_interval_change_dir(-1, -1);
						new_interval_change_dir_from_last_step.push_back(a_new_interval_change_dir);

						break;
					}
				}
			}

		}
	}

	return is_grow;
}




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
	std::string modelname)
{
	int num_slice = slice_intervals.size();

	num_components.resize(slice_intervals.size());

	Eigen::MatrixXd current_stock_V;
	Eigen::Vector3d current_trans;
	Eigen::Matrix3d scale_M = Eigen::Matrix3d::Identity();
	
	for (int s = 0; s < num_slice; s++)
	{
		double start = slice_intervals.at(s).first;
		double end = slice_intervals.at(s).second;

		double slice_thick = end - start;
		double mid_dis = (start + end) * 0.5;

		if (s == 0)
		{
			// For first silce, scale a bit for boolean to work properly
			scale_M(2, 2) = slice_thick * 0.5 * 1.1;
			current_stock_V = V_stock * scale_M;
			current_stock_V = current_stock_V * rot;
			current_trans = start_pos + (mid_dis - (slice_thick * 0.5 * 0.1)) * slice_dir;
			current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

			//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
			//igl::writeOBJ(outname, current_stock_V, F_stock);
		}
		else if (s == num_slice - 1)
		{
			// For first silce, scale a bit for boolean to work properly
			scale_M(2, 2) = slice_thick * 0.5 * 1.1;
			current_stock_V = V_stock * scale_M;
			current_stock_V = current_stock_V * rot;
			current_trans = start_pos + (mid_dis + (slice_thick * 0.5 * 0.1)) * slice_dir;
			current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

			//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
			//igl::writeOBJ(outname, current_stock_V, F_stock);
		}
		else
		{
			scale_M(2, 2) = slice_thick * 0.5;
			current_stock_V = V_stock * scale_M;
			current_stock_V = current_stock_V * rot;
			current_trans = start_pos + mid_dis * slice_dir;
			current_stock_V = current_stock_V.rowwise() + current_trans.transpose();

			//outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_stock_" + std::to_string(s) + ".obj";
			//igl::writeOBJ(outname, current_stock_V, F_stock);
		}

		// Get the intersection
		Eigen::MatrixXd V_slice;
		Eigen::MatrixXi F_slice;
		Eigen::VectorXi new_faces;
		igl::copyleft::cgal::mesh_boolean(
			V, F,
			current_stock_V, F_stock,
			igl::MESH_BOOLEAN_TYPE_INTERSECT,
			V_slice, F_slice, new_faces);

		//std::cout << "\nSlice: " << s << std::endl;

		// Divide connected components
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;
		std::vector<std::vector<bool>> component_cutting_faces;
		int n_components = divide_connected_components(
			F.rows(),
			V_slice,
			F_slice,
			new_faces,
			cutting_faces,
			component_Vs,
			component_Fs,
			component_cutting_faces);

		num_components.at(s) = n_components;

		for (int c = 0; c < n_components; c++)
		{
			Eigen::MatrixXd V_compo = component_Vs.at(c);
			Eigen::MatrixXi F_compo = component_Fs.at(c);

			std::vector<bool> is_cutting_face = component_cutting_faces.at(c);

			//// Export the slice obj file
			//// filename: slicingLevel_"modelname"_dirIdx_"slice"_sliceIdx_"compo"_compoIdx.obj
			//std::string outname = basedir + "/" +
			//	std::to_string(block_idx) + "_" +
			//	modelname + "_" +
			//	std::to_string(dir_idx) + "_slice_" +
			//	std::to_string(s) + "_compo_" +
			//	std::to_string(c) + ".obj";
			//
			//std::string mtuname = modelname + "_" + std::to_string(dir_idx) + "_slice_" +
			//	std::to_string(s) + "_compo_" +
			//	std::to_string(c) + ".mtl";;
			//std::string mtufilename = basedir + "/" + mtuname;
			//
			//
			//FILE *file, *mtu_file;
			//file = fopen(outname.c_str(), "w");
			//mtu_file = fopen(mtufilename.c_str(), "w");
			//
			//if (file)
			//{
			//	// Create MTU color map
			//	fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
			//	fprintf(mtu_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
			//	fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
			//	fprintf(mtu_file, "newmtl other\nKd %.2f %.2f %.2f\n", ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)));
			//	fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
			//	fclose(mtu_file);
			//
			//	// Create OBJ mesh file
			//	fprintf(file, "mtllib %s\n", mtuname.c_str());
			//
			//	// Write V
			//	for (int n = 0; n < (int)V_compo.rows(); n++)
			//		fprintf(file, "v %f %f %f\n", V_compo(n, 0), V_compo(n, 1), V_compo(n, 2));
			//
			//	// Write F
			//	for (int j = 0; j < (int)F_compo.rows(); j++)
			//	{
			//		if (!is_cutting_face.at(j))
			//		{
			//			fprintf(file, "%s", "usemtl other\n");
			//		}
			//		else
			//			fprintf(file, "%s", "usemtl gray\n");
			//
			//		fprintf(file, "f %d %d %d\n", F_compo(j, 0) + 1, F_compo(j, 1) + 1, F_compo(j, 2) + 1);
			//	}
			//
			//	fclose(file);
			//}
			//else
			//	std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			//
			//
			//std::vector<int> colored_tri;
			//for (int f = 0; f < F_compo.rows(); f++)
			//	if (is_cutting_face.at(f))
			//		colored_tri.push_back(f);
			//
			//export_with_colored_tri(outname, mtuname, mtufile, V_compo, F_compo, colored_tri);

			vs.push_back(V_compo);
			fs.push_back(F_compo);
			sub_cutting_faces.push_back(is_cutting_face);
		}
	}
}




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
	std::string modelname)
{
	Eigen::VectorXd F_areas;
	igl::doublearea(V, F, F_areas);

	Eigen::MatrixXd N_faces, N_vertices;
	igl::per_face_normals_stable(V, F, N_faces);
	compute_vertex_normal2(V, F, F_areas, is_cutting_face, N_faces, N_vertices);

	//Eigen::MatrixXd N_vertices_with_internal_face;
	//compute_vertex_normal(V, F, F_areas, N_faces, N_vertices_with_internal_face);

	double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);
	double current_thin_epsilon = thin_epsilon;
	std::vector<std::pair<double, double>> forbidden_intervals;
	int iter = 0;
	do
	{
		// Identify the forbidden areas
		printf("Decrease thin threshold: %d\n", iter);
		printf("  thin threshold: %f\n\n", current_thin_epsilon);
		forbidden_intervals.clear();
		
		//find_thin_intervals(
		//	current_thin_epsilon, 
		//	total_surface_area, 
		//	V, F, F_areas, N_faces, N_vertices,
		//	adjVV, adjTT, adjVF,
		//	is_cutting_face, 
		//	near_hit_pos, far_hit_pos, slice_dir, forbidden_intervals, dir_idx, block_idx, iter,
		//	basedir, modelname);


		find_forbidden_intervals(
			current_thin_epsilon,
			total_surface_area,
			V, F, F_areas, N_faces, N_vertices,
			adjVV, adjTT, adjVF, adjVFi,
			is_cutting_face,
			near_hit_pos, far_hit_pos, slice_dir, forbidden_intervals, dir_idx, block_idx, iter,
			basedir, modelname);

		
		bool if_interval_thick = false;

		//// add padding to forbidden intervals
		//for (int i = 0; i < forbidden_intervals.size(); i++)
		//{
		//	double new_start = std::max(0.0, forbidden_intervals.at(i).first - 0.1 * current_thin_epsilon);
		//	double new_end = std::min(forbidden_intervals.at(i).second + 0.1 * current_thin_epsilon, path_dis);
		//	forbidden_intervals.at(i).first = new_start;
		//	forbidden_intervals.at(i).second = new_end;
		//}

		// merge overlapping
		std::vector<std::pair<double, double>> new_forbidden_intervals;
		std::pair<double, double> current_interval(0, 0);
		for (int i = 0; i < forbidden_intervals.size(); i++)
		{
			if (i == 0)
			{
				current_interval.first = forbidden_intervals.at(i).first;
				current_interval.second = forbidden_intervals.at(i).second;
			}
			else
			{
				double dis = forbidden_intervals.at(i).first - current_interval.second;
				//if (dis > thin_epsilon)
				if (dis > 0.001)
				{
					new_forbidden_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
					current_interval.first = forbidden_intervals.at(i).first;
					current_interval.second = forbidden_intervals.at(i).second;
				}
				else if (current_interval.second < forbidden_intervals.at(i).second)
				{
					current_interval.second = forbidden_intervals.at(i).second;
				}
			}

			if (i == forbidden_intervals.size() - 1)
				new_forbidden_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
		}
		forbidden_intervals = new_forbidden_intervals;


		for (int i = 0; i < forbidden_intervals.size(); i++)
		{
			double dis = forbidden_intervals.at(i).second - forbidden_intervals.at(i).first;
			if (dis > thickness)
			{
				if_interval_thick = true;
				break;
			}
		}
		if (if_interval_thick)
		{
			current_thin_epsilon *= 0.7;
			iter++;
		}
		else
		{
			break;
		}
	} while (iter < 4);

	// Get the open intervals
	std::vector<std::pair<double, double>> temp_open_intervals;
	double current_start = 0.0;
	for (int i = 0; i < forbidden_intervals.size(); i++)
	{
		if (forbidden_intervals.at(i).first == 0.0)
		{
			//current_start = forbidden_intervals.at(i).second + 0.1 * thin_epsilon;
			current_start = forbidden_intervals.at(i).second;
		}
		else
		{
			//double current_end = forbidden_intervals.at(i).first - 0.1 * thin_epsilon;
			double current_end = forbidden_intervals.at(i).first;
			std::pair<double, double> a_open_interval(current_start, current_end);
			temp_open_intervals.push_back(a_open_interval);

			//current_start = forbidden_intervals.at(i).second + 0.1 * thin_epsilon;
			current_start = forbidden_intervals.at(i).second;
		}
	}
	if (current_start < path_dis && (path_dis - current_start) > thin_epsilon)
	{
		std::pair<double, double> a_open_interval(current_start, path_dis);
		temp_open_intervals.push_back(a_open_interval);
	}

	// Solve overlapping
	std::vector<std::pair<double, double>> open_intervals;
	std::pair<double, double> current_interval(0, 0);
	int idx = 0;

	for (std::pair<double, double> elem : temp_open_intervals)
	{
		if (idx == 0)
		{
			current_interval.first = elem.first;
			current_interval.second = elem.second;
		}
		else
		{
			double dis = elem.first - current_interval.second;
			if (dis > 0.001)
			{
				open_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
				current_interval.first = elem.first;
				current_interval.second = elem.second;
			}
			else if (current_interval.second < elem.second)
			{
				current_interval.second = elem.second;
			}
		}

		if (idx == temp_open_intervals.size() - 1)
			open_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));

		idx++;
	}

	// Visualize the dangerous regions
	std::vector<bool> f_in_open_intervals(F.rows(), false);
	for (int f = 0; f < F.rows(); f++)
	{
		for (int i = 0; i < open_intervals.size(); i++)
		{
			double start = open_intervals.at(i).first;
			double end = open_intervals.at(i).second;

			Eigen::Vector3d f_centroid;
			get_tri_centroid(f, V, F, f_centroid);

			double dis = (f_centroid - near_hit_pos).dot(slice_dir);
			if (dis >= start && dis <= end)
			{
				f_in_open_intervals.at(f) = true;
				break;
			}
		}
	}

	std::string outname = basedir + "/" +
		std::to_string(block_idx) + "_" +
		modelname + "_" +
		std::to_string(dir_idx) + "_surface_seg.obj";
	std::string mtuname = modelname + "_surface_seg.mtl";
	std::string mtufilename = basedir + "/" + mtuname;
	
	if (print_debug_info)
	{
		FILE *file, *mtu_file;
		file = fopen(outname.c_str(), "w");
		mtu_file = fopen(mtufilename.c_str(), "w");

		if (file)
		{
			// Create MTU color map
			fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
			fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
			fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
			fprintf(mtu_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
			fclose(mtu_file);

			// Create OBJ mesh file
			fprintf(file, "mtllib %s\n", mtuname.c_str());

			// Write V
			for (int i = 0; i < (int)V.rows(); i++)
				fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

			// Write F
			for (int f = 0; f < (int)F.rows(); f++)
			{
				if (!is_cutting_face.at(f))
				{
					if (f_in_open_intervals.at(f))
						fprintf(file, "%s", "usemtl gray\n");
					else
						fprintf(file, "%s", "usemtl yellow\n");
				}
				else
					fprintf(file, "%s", "usemtl gray\n");

				fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
			}

			fclose(file);
		}
		else
			std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
	}


	int num_try = 0;
	int num_cuts = std::ceil(path_dis / thickness) - 1;
	

	bool if_find_cuts = false;
	bool if_extra_slice = true;
	std::vector<int> extra_slice_idx;
	
	while (!if_find_cuts && num_try < 30 && open_intervals.size() > 0 && if_extra_slice)
	{
		int current_num_cuts = num_cuts + num_try;
		printf("\n Try %d: #cuts %d\n", num_try, current_num_cuts);

		// Enumerations of all cuts
		int num_open_intervals = open_intervals.size();
		std::vector<std::vector<int>> cuts_in_each_open_intervals;
		enumerate_all_cuts(current_num_cuts, num_open_intervals, cuts_in_each_open_intervals);
		printf(" #combinations: %d\n", cuts_in_each_open_intervals.size());

		//if (if_extra_slice && extra_slice_idx.size() > 0)
		//{
		//	for (int s = 0; s < extra_slice_idx.size(); s++)
		//	{
		//		int interval_idx = extra_slice_idx.at(s);
		//
		//		open_intervals.at(interval_idx).first += current_thin_epsilon * 2.0;
		//		open_intervals.at(interval_idx).second -= current_thin_epsilon * 2.0;
		//	}
		//}



		BatchSlicingInputs batch_ins;
		batch_ins.extremes = {0.0, path_dis};
		batch_ins.b_min = current_thin_epsilon;
		batch_ins.b_max = thickness;
		batch_ins.allowed_intervals = open_intervals;
		batch_ins.num_cuts_per_interval = cuts_in_each_open_intervals;
		printOptimizationInput(batch_ins);

		BatchSlicingOutputs batch_out = getBatchOptimalSlicing(batch_ins);

		printf("\nOptimal Slicing Results\n");
		std::pair<int, double> best_cut = { -1, DBL_MAX };
		
		int num_feasible_sols = 0;
		for (int i = 0; i < batch_ins.num_cuts_per_interval.size(); ++i)
		{
			printf("    Run %d\n", i);
			printf("        IsOptimal: %s\n", batch_out.is_optimal.at(i) ? "true" : "false");
			printf("        Energy   : %f\n", batch_out.energy.at(i));

			if (batch_out.is_optimal.at(i) && batch_out.energy.at(i) < best_cut.second)
			{
				best_cut.first  = i;
				best_cut.second = batch_out.energy.at(i);
			}

			if (batch_out.is_optimal.at(i))
				num_feasible_sols++;
		}

		if (best_cut.first > -1)
		{
			printf("\n");
			printf("Best cut option\n");
			printf("    #Feasible Sols: %d\n", num_feasible_sols);
			printf("    Best Cut: %d\n", best_cut.first);
			printf("    Energy: %f\n", best_cut.second);
			printf("    All cuts\n");
			for (int x = 0; x < batch_out.slices.at(best_cut.first).size(); ++x)
				printf("        Slice %d: {%f, %f}\n", x, batch_out.slices.at(best_cut.first).at(x).first, batch_out.slices.at(best_cut.first).at(x).second);

			slice_intervals = batch_out.slices.at(best_cut.first);


			std::vector<Eigen::MatrixXd> vs;
			std::vector<Eigen::MatrixXi> fs;
			std::vector<std::vector<bool>> sub_cutting_faces;
			std::vector<int> slice_num_components;

			std::string new_modelname = modelname + "_opt";
			slice_by_interval(
				V, F,
				V_stock, F_stock,
				rot, near_hit_pos,
				slice_dir,
				slice_intervals,
				is_cutting_face,
				vs, fs, sub_cutting_faces, slice_num_components,
				block_idx, dir_idx,
				basedir, modelname);

			extra_slice_idx.clear();

			if (vs.size() > slice_intervals.size())
			{
				printf("#Cuts + 1 != #slices!");
				printf("#cuts: %d\n", current_num_cuts);
				printf("#slice: %d\n", vs.size());
				if_extra_slice = true;
				for (int s_c = 0; s_c < slice_num_components.size(); s_c++)
				{
					if (slice_num_components.at(s_c) > 1)
						extra_slice_idx.push_back(s_c);
				}
			}
			else
				if_extra_slice = false;
			

			if_find_cuts = true;
		}
		
		num_try++;
	}

	return if_find_cuts;
}



/// ==================================================================
/// Find thin parts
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
	std::string modelname)
{	
	double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);

	std::vector<bool> is_nearly_orthogonal_faces(F.rows(), false);

	/* 
	/* Find nearly orthogonal faces
	/* - either face normal
	/* - or one of vertice normal
	*/

	// If the face normal is within angle_threshold (default 12 degree)
	// Add this face and its neighbor faces to nearly orthogonal faces
	for (int f = 0; f < F.rows(); f++)
	{
		if (!is_cutting_face.at(f) && F_areas(f) != 0.0)
		{
			Eigen::Vector3d f_n = N_faces.row(f);
			double f_n_cos_angle = f_n.dot(slice_dir);

			if (f_n_cos_angle > cos(angle_threshold))
			{
				is_nearly_orthogonal_faces.at(f) = true;

				//for (int n_f = 0; n_f < 3; n_f++)
				//{
				//	int n_f_idx = adjTT(f, n_f);
				//	if (!is_cutting_face.at(n_f_idx) && F_areas(n_f_idx) != 0.0)
				//	{
				//		is_nearly_orthogonal_faces.at(n_f_idx) = true;
				//		printf("f_n_cos_angle > cos(angle) neighbor: %d\n", n_f_idx);
				//	}
				//}

				for (int i = 0; i < 3; i++)
				{
					int n_v_idx = F(f, i);
					for (int j = 0; j < adjVF.at(n_v_idx).size(); j++)
					{
						int n_v_f_idx = adjVF.at(n_v_idx).at(j);
						if (!is_cutting_face.at(n_v_f_idx) && F_areas(n_v_f_idx) != 0.0)
						{
							is_nearly_orthogonal_faces.at(n_v_f_idx) = true;
							//printf("f_n_cos_angle > cos(angle) neighbor: %d\n", n_v_f_idx);
						}
					}
				}
			}
			else if (f_n_cos_angle < cos(M_PI - angle_threshold))
			{
				is_nearly_orthogonal_faces.at(f) = true;
				//printf("f_n_cos_angle > cos(M_PI - angle): %d\n", f);

				//for (int n_f = 0; n_f < 3; n_f++)
				//{
				//	int n_f_idx = adjTT(f, n_f);
				//	if (!is_cutting_face.at(n_f_idx) && F_areas(n_f_idx) != 0.0)
				//	{
				//		is_nearly_orthogonal_faces.at(n_f_idx) = true;
				//		printf("f_n_cos_angle > cos(M_PI - angle) neighbor: %d\n", n_f_idx);
				//	}
				//}

				for (int i = 0; i < 3; i++)
				{
					int n_v_idx = F(f, i);
					for (int j = 0; j < adjVF.at(n_v_idx).size(); j++)
					{
						int n_v_f_idx = adjVF.at(n_v_idx).at(j);
						if (!is_cutting_face.at(n_v_f_idx) && F_areas(n_v_f_idx) != 0.0)
						{
							is_nearly_orthogonal_faces.at(n_v_f_idx) = true;
							//printf("f_n_cos_angle > cos(M_PI - angle) neighbor: %d\n", n_v_f_idx);
						}
					}
				}
			}
		}
	}

	
	// If the vertex normal is within angle_threshold (default 12 degree)
	// Add 2 rings around this vertex to nearly orthogonal faces
	for (int v = 0; v < V.rows(); v++)
	{
		Eigen::Vector3d v_n = N_vertices.row(v);
		double v_n_cos_angle = v_n.dot(slice_dir);

		// if the vertex is nearly orthogonal
		// add the ring around the vertex
		if (v_n_cos_angle > cos(angle_threshold))
		{
			std::set<int> neighbor_vs;

			for (int k = 0; k < adjVF.at(v).size(); k++)
			{
				int n_f_id = adjVF.at(v).at(k);
				if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
				{
					is_nearly_orthogonal_faces.at(n_f_id) = true;
					//printf("v_n_cos_angle > cos(angle) 1st ring: %d\n", n_f_id);

					for (int i = 0; i < 3; i++)
					{
						Eigen::Vector3i a_face = F.row(n_f_id);
						if (a_face(i) != v)
							neighbor_vs.insert(a_face(i));
					}
				}
			}

			// add 2nd ring
			for (int n_v_id: neighbor_vs)
			{
				for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
				{
					int n_f_id = adjVF.at(n_v_id).at(h);
					if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
					{
						is_nearly_orthogonal_faces.at(n_f_id) = true;
						//printf("v_n_cos_angle > cos(angle) 2nd ring: %d\n", n_f_id);
					}
				}
			}
		}
		else if (v_n_cos_angle < cos(M_PI - angle_threshold))
		{
			std::set<int> neighbor_vs;

			for (int k = 0; k < adjVF.at(v).size(); k++)
			{
				int n_f_id = adjVF.at(v).at(k);
				if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
				{
					is_nearly_orthogonal_faces.at(n_f_id) = true;
					//printf("v_n_cos_angle > cos(M_PI - angle) 1st ring: %d\n", n_f_id);

					for (int i = 0; i < 3; i++)
					{
						Eigen::Vector3i a_face = F.row(n_f_id);
						if (a_face(i) != v)
							neighbor_vs.insert(a_face(i));
					}
				}
			}

			// add 2nd ring
			for (int n_v_id : neighbor_vs)
			{
				for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
				{
					int n_f_id = adjVF.at(n_v_id).at(h);
					if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
					{
						is_nearly_orthogonal_faces.at(n_f_id) = true;
						//printf("v_n_cos_angle > cos(M_PI - angle) 2nd ring: %d\n", n_f_id);
					}
				}
			}
		}
		//check local maxima
		else if (v_n_cos_angle > cos(local_maxima_angle_threshold) || v_n_cos_angle < cos(M_PI - local_maxima_angle_threshold))
		{
			std::vector<int> adj_V = adjVV.at(v);

			bool is_local_maxima = true;
			
			Eigen::Vector3d v_coords = V.row(v);
			
			//double v_dis = (v_coords - near_hit_pos).dot(slice_dir);
			//
			//for (int i = 0; i < adj_V.size(); i++)
			//{
			//	int n_v_idx = adj_V.at(i);
			//
			//	Eigen::Vector3d n_v = V.row(n_v_idx);
			//	double n_v_dis = (n_v - near_hit_pos).dot(slice_dir);
			//
			//	if ((n_v_dis - v_dis) > 0)
			//	{
			//		if ((n_v_dis - v_dis) > 0.05 * avg_edge_len)
			//		{
			//			is_local_maxima = false;
			//			break;
			//		}
			//	}
			//}

			for (int i = 0; i < adj_V.size(); i++)
			{
				int n_v_idx = adj_V.at(i);
				Eigen::Vector3d n_v = V.row(n_v_idx);

				Eigen::Vector3d edge = n_v - v_coords;
				edge.normalize();

				double angle = edge.dot(slice_dir);
				if (angle > 0.1)
				{
					is_local_maxima = false;
					break;
				}
			}

			if (is_local_maxima)
			{
				std::set<int> neighbor_vs;

				for (int k = 0; k < adjVF.at(v).size(); k++)
				{
					int n_f_id = adjVF.at(v).at(k);
					if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
					{
						is_nearly_orthogonal_faces.at(n_f_id) = true;
						//printf("local maxima: %d\n", n_f_id);

						for (int i = 0; i < 3; i++)
						{
							Eigen::Vector3i a_face = F.row(n_f_id);
							if (a_face(i) != v)
								neighbor_vs.insert(a_face(i));
						}
					}
				}

				for (int n_v_id : neighbor_vs)
				{
					for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
					{
						int n_f_id = adjVF.at(n_v_id).at(h);
						if (!is_cutting_face.at(n_f_id) && F_areas(n_f_id) != 0.0)
						{
							is_nearly_orthogonal_faces.at(n_f_id) = true;
							//printf("local maxima 2nd ring: %d\n", n_f_id);
						}
					}
				}
			}
		}
	}

	std::vector<int> colored_tri;
	for (int i = 0; i < F.rows(); i++)
		if (is_nearly_orthogonal_faces.at(i))
			colored_tri.push_back(i);

	std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_"+ std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_potential_regions.obj";
	std::string mtuname = modelname + "_potential_region.mtl";
	std::string mtufile = basedir + "/" + mtuname;
	if (print_debug_info)
		export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);
	

	// Clean up the noise
	std::vector<int> nearly_orthogonal_faces;
	for (int i = 0; i < F.rows(); i++)
	{
		if (is_nearly_orthogonal_faces.at(i))
		{
			int count_neighbor_orthogonal_faces = 0;
			for (int j = 0; j < 3; j++)
			{
				if (is_nearly_orthogonal_faces.at(adjTT(i, j)))
				{
					count_neighbor_orthogonal_faces++;
				}
			}
			
			if (count_neighbor_orthogonal_faces >= 2)
				nearly_orthogonal_faces.push_back(i);
		}
	}

	Eigen::MatrixXi nearly_orthogonal_faces_M(nearly_orthogonal_faces.size(), 3);
	for (int i = 0; i < nearly_orthogonal_faces.size(); i++)
	{
		nearly_orthogonal_faces_M.row(i) = F.row(nearly_orthogonal_faces.at(i));
	}

	Eigen::VectorXi connected_components;
	igl::facet_components(nearly_orthogonal_faces_M, connected_components);
	int n_components = connected_components.rows() > 0 ? connected_components.maxCoeff() + 1 : 0;
	
	std::vector<std::vector<int>> components_faces(n_components);
	std::vector<double> potential_region_area(n_components);
	for (int i = 0; i < nearly_orthogonal_faces_M.rows(); i++)
	{
		int c_idx = connected_components(i);
		components_faces.at(c_idx).push_back(nearly_orthogonal_faces.at(i));
		potential_region_area.at(c_idx) += 0.5 * F_areas(nearly_orthogonal_faces.at(i));
	}


	// Defining a lambda comparison function to sort the intervals
	auto compFunct = [](const std::pair<double, double> & interval1, const std::pair<double, double> & interval2)
	{ return interval1.first < interval2.first; };
	
	std::multiset<std::pair<double, double>, decltype(compFunct)> dangerous_interval_set(compFunct);

	colored_tri.clear();

	for (int c_idx = 0; c_idx < n_components; c_idx++)
	{
		std::vector<int> component_faces = components_faces.at(c_idx);
		double component_area = potential_region_area.at(c_idx);

		if (component_area > 5 * avg_f_area)
		{
			double start = 1000.0;
			double end = -1000.0;

			for (int k = 0; k < component_faces.size(); k++)
			{
				Eigen::Vector3d f_centroid;
				get_tri_centroid(component_faces.at(k), V, F, f_centroid);

				Eigen::Vector3d f_normal = N_faces.row(component_faces.at(k));

				double dis = std::abs((f_centroid - near_hit_pos).dot(slice_dir));
				double s_start = dis;
				double s_end = dis;

				if (f_normal.dot(slice_dir) > 0)
					s_start -= thin_epsilon;
				else if (f_normal.dot(slice_dir) < 0)
					s_end += thin_epsilon;

				if (s_start < start)
					start = s_start;

				if (s_end > end)
					end = s_end;

				colored_tri.push_back(component_faces.at(k));
			}

			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
	}

	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_potential_regions_cleanup.obj";
	if (print_debug_info)
		export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);




	// Visualize the dangerous regions separately
	int interval_idx = 0;
	std::vector<bool> f_in_dangerous_intervals_visual(F.rows(), false);

	for (std::pair<double, double> elem : dangerous_interval_set)
	{
		//if (interval_idx == 0 || interval_idx == 1 || interval_idx == 2 || interval_idx == 3 || interval_idx == 4 || interval_idx == 14)
		//{
			double start = elem.first;
			double end = elem.second;

			f_in_dangerous_intervals_visual.clear();
			f_in_dangerous_intervals_visual.resize(F.rows(), false);

			for (int f = 0; f < F.rows(); f++)
			{
				Eigen::Vector3d f_centroid;
				get_tri_centroid(f, V, F, f_centroid);

				double dis = (f_centroid - near_hit_pos).dot(slice_dir);
				if (dis >= start && dis <= end)
				{
					f_in_dangerous_intervals_visual.at(f) = true;
				}
			}

			std::string outname = basedir + "/" +
				std::to_string(block_idx) + "_" +
				modelname + "_" +
				std::to_string(dir_idx) + "_surface_seg_" + std::to_string(interval_idx) + ".obj";
			std::string mtuname = modelname + "_surface_seg.mtl";
			std::string mtufilename = basedir + "/" + mtuname;

			if (print_debug_info)
			{
				FILE *file, *mtu_file;
				file = fopen(outname.c_str(), "w");
				mtu_file = fopen(mtufilename.c_str(), "w");

				if (file)
				{
					// Create MTU color map
					fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
					fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
					fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
					fprintf(mtu_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
					fclose(mtu_file);

					// Create OBJ mesh file
					fprintf(file, "mtllib %s\n", mtuname.c_str());

					// Write V
					for (int i = 0; i < (int)V.rows(); i++)
						fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

					// Write F
					for (int f = 0; f < (int)F.rows(); f++)
					{
						if (!is_cutting_face.at(f))
						{
							if (f_in_dangerous_intervals_visual.at(f))
								fprintf(file, "%s", "usemtl yellow\n");
							else
								fprintf(file, "%s", "usemtl gray\n");
						}
						else
							fprintf(file, "%s", "usemtl gray\n");

						fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
					}

					fclose(file);
				}
				else
					std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			}
		//}

		interval_idx++;

	}



	// Merge dangerous interval
	std::vector<std::pair<double, double>> merged_dangerous_interval;
	std::pair<double, double> current_interval(0, 0);
	int idx = 0;

	for (std::pair<double, double> elem : dangerous_interval_set)
	{
		if (idx == 0)
		{
			current_interval.first = elem.first;
			if (current_interval.first < thin_epsilon)
				current_interval.first = 0.0;

			current_interval.second = elem.second;
			idx++;
		}
		else
		{
			//if (idx == 1 || idx == 2 || idx == 3 || idx == 4 || idx == 14)
			//{
				double dis = elem.first - current_interval.second;
				if (dis > 0.0001)
				{
					merged_dangerous_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
					current_interval.first = elem.first;
					current_interval.second = elem.second;
				}
				else if (current_interval.second < elem.second)
				{
					current_interval.second = elem.second;
				}
			//}

			if (idx == dangerous_interval_set.size() - 1)
			{
				if (path_dis - current_interval.second < thin_epsilon)
					current_interval.second = path_dis;

				merged_dangerous_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
			}

			idx++;
		}
	}


	// Output intervals for debug
	//printf("\nBlocked intervals: \n");
	for (int i = 0; i < merged_dangerous_interval.size(); i++)
	{
		//printf("[%f, %f]\n", merged_dangerous_interval.at(i).first, merged_dangerous_interval.at(i).second);
		thin_intervals.push_back(merged_dangerous_interval.at(i));
	}
	
	// Visualize the dangerous regions
	std::vector<bool> f_in_dangerous_intervals(F.rows(), false);
	for (int f = 0; f < F.rows(); f++)
	{
		for (int i = 0; i < merged_dangerous_interval.size(); i++)
		{
			double start = merged_dangerous_interval.at(i).first;
			double end = merged_dangerous_interval.at(i).second;
			
			Eigen::Vector3d f_centroid;
			get_tri_centroid(f, V, F, f_centroid);
			
			double dis = (f_centroid - near_hit_pos).dot(slice_dir);
			if (dis >= start && dis <= end)
			{ 
				f_in_dangerous_intervals.at(f) = true;
				break;
			}
		}
	}
	
	outname = basedir + "/" +
			  std::to_string(block_idx) + "_" +
			  modelname + "_" +
			  std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_surface_seg_before.obj";
	mtuname = modelname + "_surface_seg.mtl";
	std::string mtufilename = basedir + "/" + mtuname;

	if (print_debug_info)
	{
		colored_tri.clear();

		export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);

		FILE *file, *mtu_file;
		file = fopen(outname.c_str(), "w");
		mtu_file = fopen(mtufilename.c_str(), "w");
		
		if (file)
		{
			// Create MTU color map
			fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
			fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
			fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
			fprintf(mtu_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
			fclose(mtu_file);
		
			// Create OBJ mesh file
			fprintf(file, "mtllib %s\n", mtuname.c_str());
		
			// Write V
			for (int i = 0; i < (int)V.rows(); i++)
				fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		
			// Write F
			for (int f = 0; f < (int)F.rows(); f++)
			{
				if (!is_cutting_face.at(f))
				{
					if (f_in_dangerous_intervals.at(f))
						fprintf(file, "%s", "usemtl yellow\n");
					else
						fprintf(file, "%s", "usemtl gray\n");
				}
				else
					fprintf(file, "%s", "usemtl gray\n");
		
				fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
			}
		
			fclose(file);
		}
		else
			std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
	}
}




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
	std::vector<int> & local_maximum_points,
	std::vector<int> & saddle_points,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname)
{
	std::vector<int> local_maximum;
	std::vector<int> saddles;


	// 0 -> the queue is from local maximum
	// 1 -> the queue is from saddle
	std::vector<int> queue_types;
	std::vector<std::list<int>> queues;
	std::vector<std::unordered_set<int>> visited_vs;
	std::vector<double> higheset_dis;
	

	// Get the distance priority queue
	auto comparator = [](std::pair<int, double> a, std::pair<int, double> b)
	{
		return a.second < b.second;
	};
	//std::priority_queue<std::pair<int, double>, std::vector<std::pair<int, double>>, decltype(comparator)> distance_priority_queue(comparator);

	std::multiset<std::pair<int, double>, decltype(comparator)> distance_set(comparator);
	
	std::map<int, double> distance_map;
	std::map<int, std::multiset<std::pair<int, double>>::iterator> distance_location;

	for (int i = 0; i < V.rows(); i++)
	{
		Eigen::Vector3d v_coord = V.row(i);
		Eigen::Vector3d v_vec = v_coord - start;
		double dis = v_vec.dot(slice_dir_vec);

		//distance_priority_queue.push(std::pair<int, double>(i, dis));
		
		distance_map.insert(std::pair<int, double>(i, dis));

		std::multiset<std::pair<int, double>>::iterator info = distance_set.insert(std::pair<int, double>(i, dis));
		distance_location.insert(std::pair<int, std::multiset<std::pair<int, double>>::iterator>(i, info));
	}
	
	//int start_point = distance_priority_queue.top().first;
	//double start_dis = distance_priority_queue.top().second;
	//distance_priority_queue.pop();

	int start_point = (*distance_set.begin()).first;
	double start_dis = (*distance_set.begin()).second;
	//printf("start point: %d (dis = %f)\n", start_point, start_dis);

	int last_point = (*distance_set.rbegin()).first;
	double last_dis = (*distance_set.rbegin()).second;
	//printf("last point: %d (dis = %f)\n", last_point, last_dis);

	distance_set.erase(distance_set.begin());
	distance_map.erase(start_point);

	local_maximum.push_back(start_point);

	std::list<int> queue;
	queue.push_back(start_point);
	queues.push_back(queue);

	queue_types.push_back(0);

	std::unordered_set<int> visited;
	visited.insert(start_point);
	visited_vs.push_back(visited);

	higheset_dis.push_back(start_dis);


	int total_visited_v = 1;
	int prev_visited_v = 0;

	// while not visit all vertices
	//while (total_visited_v < V.rows() && prev_visited_v != total_visited_v)
	while (total_visited_v < (V.rows() - internal_points.size()))
	{
		prev_visited_v = total_visited_v;

		std::vector<std::pair<int, int>> regions_need_merge;

		for (int i = 0; i < queues.size(); i++)
		{
			std::list<int> &cur_queue = queues.at(i);
			std::unordered_set<int> &cur_visited = visited_vs.at(i);

			int prev_queue_size = cur_queue.size();
			int processed_vs = 0;

			double cur_dis = higheset_dis.at(i);
			int cur_v_for_cur_dis = -1;

			while (processed_vs < prev_queue_size)
			{
				int cur_v = cur_queue.front();
				cur_queue.pop_front();

				processed_vs++;

				std::vector<int> neighbor_vs;
				find_neighbors(cur_v, adjVF, F, is_cutting_face, neighbor_vs);

				for (int j = 0; j < neighbor_vs.size(); j++)
				{
					int neighbor_v = neighbor_vs.at(j);

					if (cur_visited.find(neighbor_v) == cur_visited.end())
					{
						std::vector<int> cluster_idx;
						for (int k = 0; k < visited_vs.size(); k++)
						{
							if (k != i)
							{
								std::unordered_set<int> &other_visited = visited_vs.at(k);
								if (other_visited.find(neighbor_v) != other_visited.end())
								{
									cluster_idx.push_back(k);
								}
							}
						}

						if (cluster_idx.size() == 0)
						{
							cur_queue.push_back(neighbor_v);
							cur_visited.insert(neighbor_v);

							double neighbor_v_dis = distance_map.at(neighbor_v);
							if (neighbor_v_dis > cur_dis)
							{
								cur_dis = neighbor_v_dis;
								cur_v_for_cur_dis = neighbor_v;
							}
						}
						else
						{
							for (int h = 0; h < cluster_idx.size(); h++)
							{
								bool not_found = true;
								for (int l = 0; l < regions_need_merge.size(); l++)
								{
									std::pair<int, int> a_pair = regions_need_merge.at(l);
									if ((a_pair.first == i && a_pair.second == cluster_idx.at(h)) ||
										(a_pair.first == cluster_idx.at(h) && a_pair.second == i))
									{
										not_found = false;
									}
								}

								if (not_found)
								{
									if (queue_types.at(i) == queue_types.at(cluster_idx.at(h))) 
									{
										// 2 local maximum regions are meeting, it's a saddle
										if (queue_types.at(i) == 0)
											saddles.push_back(neighbor_v);
										// 2 saddle regions are meeting, it's a local maximum
										else if (queue_types.at(i) == 1)
											local_maximum.push_back(neighbor_v);
									}

									regions_need_merge.push_back(std::pair<int, int>(i, cluster_idx.at(h)));
								}
							}
						}
					}
				}
			}

			// update the height after growing
			higheset_dis.at(i) = cur_dis;
			//printf("queue id: %d -> furthest dis: %f (idx %d)\n", i, cur_dis, cur_v_for_cur_dis);
		}

		
		// Merge regions
		std::vector<std::unordered_set<int>> clean_regions_need_merge;
		std::unordered_set<int> merge_regions;

		if (regions_need_merge.size() > 0)
		{
			int num_regions = regions_need_merge.size();

			while (num_regions > 0)
			{
				std::vector<std::pair<int, int>> new_regions_need_merge;

				for (int i = 0; i < regions_need_merge.size(); i++)
				{
					std::pair<int, int> region_pair = regions_need_merge.at(i);
					merge_regions.insert(region_pair.first);
					merge_regions.insert(region_pair.second);

					int first_idx = -1;
					int second_idx = -1;

					for (int j = 0; j < clean_regions_need_merge.size(); j++)
					{
						std::unordered_set<int> region_vec = clean_regions_need_merge.at(j);
						if (region_vec.find(region_pair.first) != region_vec.end())
							first_idx = j;

						if (region_vec.find(region_pair.second) != region_vec.end())
							second_idx = j;
					}

					if (first_idx == -1 && second_idx == -1)
					{
						new_regions_need_merge.push_back(region_pair);
					}
					else if (first_idx == -1 || second_idx == -1)
					{
						int idx = first_idx != -1 ? first_idx : second_idx;
						clean_regions_need_merge.at(idx).insert(region_pair.first);
						clean_regions_need_merge.at(idx).insert(region_pair.second);
					}
					else if (first_idx != second_idx && first_idx != -1 && second_idx != -1)
					{
						int idx = first_idx < second_idx ? first_idx : second_idx;
						int delete_idx = first_idx < second_idx ? second_idx : first_idx;

						std::vector<std::unordered_set<int>> new_clean_regions_need_merge;
						for (int k = 0; k < clean_regions_need_merge.size(); k++)
						{
							if (k != idx && k != delete_idx)
							{
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == idx)
							{
								clean_regions_need_merge.at(idx).insert(region_pair.first);
								clean_regions_need_merge.at(idx).insert(region_pair.second);
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == delete_idx)
							{
								continue;
							}
						}

						clean_regions_need_merge = new_clean_regions_need_merge;
					}
				}

				if (regions_need_merge.size() == new_regions_need_merge.size())
				{
					std::unordered_set<int> new_region_merge;
					new_region_merge.insert(regions_need_merge.at(0).first);
					new_region_merge.insert(regions_need_merge.at(0).second);

					clean_regions_need_merge.push_back(new_region_merge);

					new_regions_need_merge.erase(new_regions_need_merge.begin());
				}

				num_regions = new_regions_need_merge.size();
				regions_need_merge = new_regions_need_merge;
			}
		}

		std::vector<int> non_merge_regions;
		for (int i = 0; i < queues.size(); i++)
		{
			if (merge_regions.find(i) == merge_regions.end())
				non_merge_regions.push_back(i);
		}

		std::vector<int> new_queue_types;
		std::vector<std::list<int>> new_queues;
		std::vector<std::unordered_set<int>> new_visited_vs;
		std::vector<double> new_higheset_dis;

		for (int i = 0; i < clean_regions_need_merge.size(); i++)
		{
			std::unordered_set<int> regions_merge = clean_regions_need_merge.at(i);

			std::unordered_set<int> merged_queue_set;
			std::unordered_set<int> merged_visited_vs;
			double merged_maximum_highese_dis = -1;

			for (int region_idx : regions_merge)
			{
				std::list<int> & maximum_queue = queues.at(region_idx);
				while (!maximum_queue.empty())
				{
					merged_queue_set.insert(maximum_queue.front());
					maximum_queue.pop_front();
				}

				std::unordered_set<int> & maximum_visited_vs = visited_vs.at(region_idx);
				for (int v_idx : maximum_visited_vs)
				{
					merged_visited_vs.insert(v_idx);
				}

				if (merged_maximum_highese_dis < higheset_dis.at(region_idx))
					merged_maximum_highese_dis = higheset_dis.at(region_idx);
			}

			std::list<int> merged_queue;
			for (int v_idx : merged_queue_set)
			{
				merged_queue.push_back(v_idx);
			}

			new_queue_types.push_back(0);
			new_queues.push_back(merged_queue);
			new_visited_vs.push_back(merged_visited_vs);
			new_higheset_dis.push_back(merged_maximum_highese_dis);
		}

		for (int i = 0; i < queues.size(); i++)
		{
			if (std::find(non_merge_regions.begin(), non_merge_regions.end(), i) != non_merge_regions.end())
			{
				new_queue_types.push_back(queue_types.at(i));
				new_queues.push_back(queues.at(i));
				new_visited_vs.push_back(visited_vs.at(i));
				new_higheset_dis.push_back(higheset_dis.at(i));
			}
		}

		queue_types = new_queue_types;
		queues = new_queues;
		visited_vs = new_visited_vs;
		higheset_dis = new_higheset_dis;

		// Update total visted v
		int new_total_vs = 0;
		std::unordered_set<int> total_visited_vs;

		// remove
		for (int i = 0; i < visited_vs.size(); i++)
		{
			new_total_vs += visited_vs.at(i).size();

			for (int v_idx : visited_vs.at(i))
			{
				total_visited_vs.insert(v_idx);

				// remove from queue
				if (distance_map.find(v_idx) != distance_map.end())
				{
					std::multiset<std::pair<int, double>>::iterator it = distance_location.at(v_idx);
					distance_map.erase(v_idx);
					distance_set.erase(it);
				}
			}
		}


		// Output the visited vs
		std::string debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(new_total_vs) + "_before.obj";
		//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs);

		std::vector<int> visited_vs_vec;
		for (int v_idx : total_visited_vs)
			visited_vs_vec.push_back(v_idx);

		std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(new_total_vs) + "_before.obj";
		if (print_debug_info)
		{
			//printf("visited points: %d\n", total_visited_vs.size());
			export_points2(outname, visited_vs_vec, V);
		}


		double furthest_dis = 0.0;
		for (int i = 0; i < higheset_dis.size(); i++)
		{
			if (furthest_dis < higheset_dis.at(i))
				furthest_dis = higheset_dis.at(i);
		}

		// Check if there are lower non_connected  maximum
		std::vector<std::pair<int, double>> vs_below_a_ring;
		while ((*distance_set.begin()).second <= furthest_dis && distance_set.size() > 0)
		{
			vs_below_a_ring.push_back(*(distance_set.begin()));
			distance_map.erase((*distance_set.begin()).first);
			distance_set.erase(distance_set.begin());
			new_total_vs++;
		}
		//printf("# vertices below a ring: %d\n", vs_below_a_ring.size());

		/// First loop: add to current regions
		int prev_size = 0;
		int cur_size = vs_below_a_ring.size();

		// Still can add next vertex to one of regions
		while (prev_size != cur_size && cur_size > 0)
		{
			prev_size = vs_below_a_ring.size();
			//printf("prev size: %d\n", prev_size);

			std::vector<std::pair<int, double>> new_vs_below_a_ring;

			for (int i = 0; i < vs_below_a_ring.size(); i++)
			{
				bool is_neighbor = false;

				int next_v_idx = vs_below_a_ring.at(i).first;

				int region_v_idx = -1; // record whose neighbor the next_v is
				int region_idx = -1;  // record which region the next_v belongs

				std::vector<int> regions_v_idxes;
				std::vector<int> regions_idxes;
				

				// Check if the vertex is neighbor
				for (int i = 0; i < queues.size(); i++)
				{
					std::list<int> cur_ring = queues.at(i);
					for (std::list<int>::iterator it = cur_ring.begin(); it != cur_ring.end(); ++it)
					{
						int cur_ring_v = *it;

						std::vector<int> neighbor_vs;
						find_neighbors(cur_ring_v, adjVF, F, is_cutting_face, neighbor_vs);

						for (int j = 0; j < neighbor_vs.size(); j++)
						{
							if (next_v_idx == neighbor_vs.at(j))
							{
								is_neighbor = true;
								region_v_idx = cur_ring_v;
								region_idx = i;

								if (std::find(regions_idxes.begin(), regions_idxes.end(), region_idx) == regions_idxes.end())
								{
									regions_v_idxes.push_back(region_v_idx);
									regions_idxes.push_back(region_idx);
								}
							}
						}
					}
				}

				// if this vertex is in a region
				// delete it from distance set, add it to visited v, add it to the queue for next growing
				if (is_neighbor)
				{
					std::list<int> & region_ring = queues.at(region_idx);
					std::unordered_set<int> & region_visited_vs = visited_vs.at(region_idx);

					// determine if delete its neighbor from the queue
					int num_neighbor_visited = 0;
					
					std::vector<int> neighbor_vs;
					find_neighbors(region_v_idx, adjVF, F, is_cutting_face, neighbor_vs);
					
					for (int i = 0; i < neighbor_vs.size(); i++)
					{
						if (region_visited_vs.find(neighbor_vs.at(i)) != region_visited_vs.end())
						{
							num_neighbor_visited++;
						}
					}

					if ((num_neighbor_visited + 1) == neighbor_vs.size())
					{
						// delete the neighbor vertex
						for (std::list<int>::iterator it = region_ring.begin(); it != region_ring.end(); it++)
						{
							if ((*it) == region_v_idx)
							{
								region_ring.erase(it);
								break;
							}
						}
					}

					// add to queue and visited v
					region_ring.push_back(next_v_idx);
					region_visited_vs.insert(next_v_idx);
				}
				else
				{
					new_vs_below_a_ring.push_back(vs_below_a_ring.at(i));
				}
			}

			cur_size = new_vs_below_a_ring.size();
			vs_below_a_ring = new_vs_below_a_ring;
			//printf("cur_size: %d\n", cur_size);
		}


		/// Second loop: create new regions
		/// Cannot add all vertices to current regions
		while (vs_below_a_ring.size() > 0)
		{

			std::vector<int> left_points;
			for (int i = 0; i < vs_below_a_ring.size(); i++)
				left_points.push_back(vs_below_a_ring.at(i).first);

			outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_left_points_" + std::to_string(new_total_vs) + ".obj";
			if (print_debug_info)
			{
				//printf("left points: %d\n", vs_below_a_ring.size());
				export_points2(outname, left_points, V);
			}



			// Add new region
			int next_v_idx = vs_below_a_ring.at(0).first;
			double next_v_dis = vs_below_a_ring.at(0).second;

			if (std::find(internal_points.begin(), internal_points.end(), next_v_idx) == internal_points.end())
			{
				bool is_boundary_point = false;
				for (int k = 0; k < adjVF.at(next_v_idx).size(); k++)
				{
					if (is_cutting_face.at(adjVF.at(next_v_idx).at(k)))
						is_boundary_point = true;
				}

				Eigen::Vector3d v_n = N_vertices.row(next_v_idx);

				if (v_n.dot(slice_dir_vec) < 0)
				{
					local_maximum.push_back(next_v_idx);

					queue_types.push_back(0);
				}
				else
				{
					if (is_boundary_point)
					{
						local_maximum.push_back(next_v_idx);

						queue_types.push_back(0);
					}
					else
					{
						saddles.push_back(next_v_idx);

						queue_types.push_back(1);
					}
				}

				std::list<int> new_queue;
				new_queue.push_back(next_v_idx);
				queues.push_back(new_queue);

				std::unordered_set<int> new_visited;
				new_visited.insert(next_v_idx);
				visited_vs.push_back(new_visited);

				higheset_dis.push_back(next_v_dis);

				vs_below_a_ring.erase(vs_below_a_ring.begin());

				if (vs_below_a_ring.size() > 0)
				{
					prev_size = 0;
					cur_size = vs_below_a_ring.size();

					while (prev_size != cur_size && cur_size > 0)
					{
						prev_size = vs_below_a_ring.size();
						//printf("prev size: %d\n", prev_size);

						std::vector<std::pair<int, double>> new_vs_below_a_ring;

						for (int i = 0; i < vs_below_a_ring.size(); i++)
						{
							bool is_neighbor = false;

							int next_v_idx = vs_below_a_ring.at(i).first;

							int region_v_idx = -1; // record whose neighbor the next_v is
							int region_idx = -1;

							std::vector<int> regions_v_idxes;
							std::vector<int> regions_idxes;

							// Check if the vertex is neighbor
							for (int i = 0; i < queues.size(); i++)
							{
								std::list<int> cur_ring = queues.at(i);
								for (std::list<int>::iterator it = cur_ring.begin(); it != cur_ring.end(); ++it)
								{
									int cur_ring_v = *it;

									std::vector<int> neighbor_vs;
									find_neighbors(cur_ring_v, adjVF, F, is_cutting_face, neighbor_vs);

									for (int j = 0; j < neighbor_vs.size(); j++)
									{
										if (next_v_idx == neighbor_vs.at(j))
										{
											is_neighbor = true;
											region_v_idx = cur_ring_v;
											region_idx = i;

											if (std::find(regions_idxes.begin(), regions_idxes.end(), region_idx) == regions_idxes.end())
											{
												regions_v_idxes.push_back(region_v_idx);
												regions_idxes.push_back(region_idx);
											}
										}
									}
								}
							}


							// if this vertex is in a region
							// delete it from distance set, add it to visited v, add it to the queue for next growing
							if (is_neighbor)
							{
								std::list<int> & region_ring = queues.at(region_idx);
								std::unordered_set<int> & region_visited_vs = visited_vs.at(region_idx);

								// determine if delete its neighbor from the queue
								int num_neighbor_visited = 0;

								std::vector<int> neighbor_vs;
								find_neighbors(region_v_idx, adjVF, F, is_cutting_face, neighbor_vs);

								for (int i = 0; i < neighbor_vs.size(); i++)
								{
									if (region_visited_vs.find(neighbor_vs.at(i)) != region_visited_vs.end())
									{
										num_neighbor_visited++;
									}
								}

								if ((num_neighbor_visited + 1) == neighbor_vs.size())
								{
									// delete the neighbor vertex
									for (std::list<int>::iterator it = region_ring.begin(); it != region_ring.end(); it++)
									{
										if ((*it) == region_v_idx)
										{
											region_ring.erase(it);
											break;
										}
									}
								}

								// add to queue and visited v
								region_ring.push_back(next_v_idx);
								region_visited_vs.insert(next_v_idx);
							}
							else
							{
								new_vs_below_a_ring.push_back(vs_below_a_ring.at(i));
							}
						}

						cur_size = new_vs_below_a_ring.size();
						//printf("cur_size: %d\n", cur_size);

						vs_below_a_ring = new_vs_below_a_ring;
					}
				}
			}
			else
			{
				vs_below_a_ring.erase(vs_below_a_ring.begin());
			}
		}


		// Update total visted v
		int new_total_vs_after = 0;
		std::unordered_set<int> total_visited_vs_after;
		for (int i = 0; i < visited_vs.size(); i++)
		{
			new_total_vs_after += visited_vs.at(i).size();
			for (int v_idx : visited_vs.at(i))
			{
				total_visited_vs_after.insert(v_idx);
			}
		}

		// Output the visited vs
		debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(new_total_vs) + "_after.obj";
		//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs_after);

		std::vector<int> visited_vs_vec_after;
		for (int v_idx : total_visited_vs_after)
			visited_vs_vec_after.push_back(v_idx);

		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(new_total_vs) + "_after.obj";
		if (print_debug_info)
		{
			//printf("visited points: %d\n", new_total_vs);
			//printf("visited points after: %d\n", new_total_vs_after);
			export_points2(outname, visited_vs_vec_after, V);
		}

		total_visited_v = new_total_vs_after;

		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_" + std::to_string(new_total_vs) + ".obj";
		if (print_debug_info)
		{
			printf("Local maximum points: %d\n", local_maximum.size());
			export_points2(outname, local_maximum, V);
		}


		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_" + std::to_string(new_total_vs) + ".obj";
		if (print_debug_info)
		{
			printf("Saddle points: %d\n", saddles.size());
			export_points2(outname, saddles, V);
		}
	}


	local_maximum_points.push_back(start_point);
	local_maximum_points.push_back(last_point);

	for (int i = 0; i < local_maximum.size(); i++)
	{
		bool is_valid = true;
		int p_idx = local_maximum.at(i);
		
		// if this point is at the boundary
		std::vector<int> adj_F = adjVF.at(p_idx);
		
		Eigen::Vector3d p_n = N_vertices.row(p_idx);
		
		p_n.normalize();
		double cos_angle = p_n.dot(slice_dir_vec);

		if (cos_angle > cos(radians(45)) || cos_angle < cos(radians(135)))
		{
			if (std::find(local_maximum_points.begin(), local_maximum_points.end(), p_idx) == local_maximum_points.end())
				local_maximum_points.push_back(p_idx);
		}
	}


	for (int i = 0; i < saddles.size(); i++)
	{
		int p_idx = saddles.at(i);

		// if this point is at the boundary
		std::vector<int> adj_F = adjVF.at(p_idx);

		Eigen::Vector3d p_n = N_vertices.row(p_idx);

		p_n.normalize();
		double cos_angle = p_n.dot(slice_dir_vec);

		if (cos_angle > cos(radians(45)) || cos_angle < cos(radians(135)))
		{
			if (std::find(saddle_points.begin(), saddle_points.end(), p_idx) == saddle_points.end())
				saddle_points.push_back(p_idx);
		}
	}



	std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Local maximum points: %d\n", local_maximum_points.size());
		//export_points2(outname, local_maximum, V);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Saddle points: %d\n", saddle_points.size());
		//export_points2(outname, saddles, V);
	}
}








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
	std::string modelname)
{
	std::vector<int> local_maximum;
	std::vector<int> saddles;

	auto comparator = [](std::pair<int, double> a, std::pair<int, double> b) {return a.second < b.second; };

	// 0 -> the queue is from local maximum
	// 1 -> the queue is from saddle
	std::vector<int> queue_types;
	std::vector<std::vector<distance_pair>> priority_queues;
	std::vector<std::unordered_set<int>> visited_vs;

	// Get the distance sorted queue
	std::multiset<std::pair<int, double>, decltype(comparator)> distance_set(comparator);

	std::map<int, double> distance_map;
	std::map<int, std::multiset<std::pair<int, double>>::iterator> distance_location;

	for (int i = 0; i < V.rows(); i++)
	{
		Eigen::Vector3d v_coord = V.row(i);
		Eigen::Vector3d v_vec = v_coord - start;
		double dis = v_vec.dot(slice_dir_vec);

		distance_map.insert(std::pair<int, double>(i, dis));

		std::multiset<std::pair<int, double>>::iterator info = distance_set.insert(std::pair<int, double>(i, dis));
		distance_location.insert(std::pair<int, std::multiset<std::pair<int, double>>::iterator>(i, info));
	}

	int start_point = (*distance_set.begin()).first;
	double start_dis = (*distance_set.begin()).second;
	//printf("start point: %d (dis = %f)\n", start_point, start_dis);

	int last_point = (*distance_set.rbegin()).first;
	double last_dis = (*distance_set.rbegin()).second;
	//printf("last point: %d (dis = %f)\n", last_point, last_dis);

	distance_set.erase(distance_set.begin());
	distance_map.erase(start_point);

	local_maximum.push_back(start_point);

	std::vector<distance_pair> queue;
	queue.push_back(std::pair<int, double>(start_point, start_dis));
	priority_queues.push_back(queue);

	queue_types.push_back(0);

	std::unordered_set<int> visited;
	visited.insert(start_point);
	visited_vs.push_back(visited);

	int total_visited_v = 1;

	// while not visit all vertices
	while (total_visited_v < V.rows())
	{
		std::vector<std::pair<int, int>> regions_need_merge;

		int next_point = (*distance_set.begin()).first;
		double next_dis = (*distance_set.begin()).second;

		// check if next_point is neighbor




		// Grow neighbors
		for (int i = 0; i < priority_queues.size(); i++)
		{
			std::vector<distance_pair> &cur_queue = priority_queues.at(i);
			std::make_heap(cur_queue.begin(), cur_queue.end(), greater1());

			std::unordered_set<int> &cur_visited = visited_vs.at(i);

			std::pop_heap(cur_queue.begin(), cur_queue.end(), greater1());
			auto cur_distance_pair = cur_queue.back();

			double cur_region_dis = cur_distance_pair.second;

			double dis_between_next_top = next_dis - cur_region_dis;
			double dis_between_next_top_after = 0.0;

			bool smallest_distance = 10000.0;

			while (dis_between_next_top_after < 1.1 * dis_between_next_top && !cur_queue.empty() && smallest_distance > 0.0)
			{
				int cur_v = cur_distance_pair.first;
				cur_queue.pop_back();

				std::vector<int> adj_V = adjVV.at(cur_v);

				for (int j = 0; j < adj_V.size(); j++)
				{
					int neighbor_v = adj_V.at(j);
					double neighbor_dis = distance_map.at(neighbor_v);
					
					double dis_between_neighbor = neighbor_dis - cur_region_dis;
					
					// with in the distance, add to the region
					if (dis_between_neighbor < 1.1 * dis_between_next_top)
					{
						if (cur_visited.find(neighbor_v) == cur_visited.end())
						{
							// Find if merge to other regions
							std::vector<int> cluster_idx;
							for (int k = 0; k < visited_vs.size(); k++)
							{
								if (k != i)
								{
									std::unordered_set<int> &other_visited = visited_vs.at(k);
									if (other_visited.find(neighbor_v) != other_visited.end())
									{
										cluster_idx.push_back(k);
									}
								}
							}

							if (cluster_idx.size() == 0)
							{
								distance_pair new_pair(neighbor_v, neighbor_dis);

								cur_queue.push_back(new_pair);
								std::push_heap(cur_queue.begin(), cur_queue.end(), greater1());

								cur_visited.insert(neighbor_v);
							}
							else
							{
								for (int h = 0; h < cluster_idx.size(); h++)
								{
									bool not_found = true;
									for (int l = 0; l < regions_need_merge.size(); l++)
									{
										std::pair<int, int> a_pair = regions_need_merge.at(l);
										if ((a_pair.first == i && a_pair.second == cluster_idx.at(h)) ||
											(a_pair.first == cluster_idx.at(h) && a_pair.second == i))
										{
											not_found = false;
										}
									}

									if (not_found)
									{
										if (queue_types.at(i) == queue_types.at(cluster_idx.at(h)))
										{
											// 2 local maximum regions are meeting, it's a saddle
											if (queue_types.at(i) == 0)
												saddles.push_back(neighbor_v);
											// 2 saddle regions are meeting, it's a local maximum
											else if (queue_types.at(i) == 1)
												local_maximum.push_back(neighbor_v);
										}

										regions_need_merge.push_back(std::pair<int, int>(i, cluster_idx.at(h)));
									}
								}
							}
						}
					}
					else 
					{
						// add to the queue
						distance_pair new_pair(neighbor_v, neighbor_dis);

						cur_queue.push_back(new_pair);
						std::push_heap(cur_queue.begin(), cur_queue.end(), greater1());
					}
				}

				std::sort(cur_queue.begin(), cur_queue.end(), greater1());
				std::make_heap(cur_queue.begin(), cur_queue.end(), greater1());

				//std::pop_heap(cur_queue.begin(), cur_queue.end(), greater1());
				//cur_distance_pair = cur_queue.back();

				cur_distance_pair = (*cur_queue.begin());
				cur_queue.erase(cur_queue.begin());

				double new_cur_region_dis = cur_distance_pair.second;
				dis_between_next_top_after = next_dis - new_cur_region_dis;
			}
		}


		// Merge regions
		std::vector<std::unordered_set<int>> clean_regions_need_merge;
		std::unordered_set<int> merge_regions;

		if (regions_need_merge.size() > 0)
		{
			int num_regions = regions_need_merge.size();

			while (num_regions > 0)
			{
				std::vector<std::pair<int, int>> new_regions_need_merge;

				for (int i = 0; i < regions_need_merge.size(); i++)
				{
					std::pair<int, int> region_pair = regions_need_merge.at(i);
					merge_regions.insert(region_pair.first);
					merge_regions.insert(region_pair.second);

					int first_idx = -1;
					int second_idx = -1;

					for (int j = 0; j < clean_regions_need_merge.size(); j++)
					{
						std::unordered_set<int> region_vec = clean_regions_need_merge.at(j);
						if (region_vec.find(region_pair.first) != region_vec.end())
							first_idx = j;

						if (region_vec.find(region_pair.second) != region_vec.end())
							second_idx = j;
					}

					if (first_idx == -1 && second_idx == -1)
					{
						new_regions_need_merge.push_back(region_pair);
					}
					else if (first_idx == -1 || second_idx == -1)
					{
						int idx = first_idx != -1 ? first_idx : second_idx;
						clean_regions_need_merge.at(idx).insert(region_pair.first);
						clean_regions_need_merge.at(idx).insert(region_pair.second);
					}
					else if (first_idx != second_idx && first_idx != -1 && second_idx != -1)
					{
						int idx = first_idx < second_idx ? first_idx : second_idx;
						int delete_idx = first_idx < second_idx ? second_idx : first_idx;

						std::vector<std::unordered_set<int>> new_clean_regions_need_merge;
						for (int k = 0; k < clean_regions_need_merge.size(); k++)
						{
							if (k != idx && k != delete_idx)
							{
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == idx)
							{
								clean_regions_need_merge.at(idx).insert(region_pair.first);
								clean_regions_need_merge.at(idx).insert(region_pair.second);
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == delete_idx)
							{
								continue;
							}
						}

						clean_regions_need_merge = new_clean_regions_need_merge;
					}
				}

				if (regions_need_merge.size() == new_regions_need_merge.size())
				{
					std::unordered_set<int> new_region_merge;
					new_region_merge.insert(regions_need_merge.at(0).first);
					new_region_merge.insert(regions_need_merge.at(0).second);

					clean_regions_need_merge.push_back(new_region_merge);

					new_regions_need_merge.erase(new_regions_need_merge.begin());
				}

				num_regions = new_regions_need_merge.size();
				regions_need_merge = new_regions_need_merge;
			}
		}

		std::vector<int> non_merge_regions;
		for (int i = 0; i < priority_queues.size(); i++)
		{
			if (merge_regions.find(i) == merge_regions.end())
				non_merge_regions.push_back(i);
		}

		std::vector<int> new_queue_types;
		std::vector<std::vector<distance_pair>> new_priority_queues;
		std::vector<std::unordered_set<int>> new_visited_vs;

		for (int i = 0; i < clean_regions_need_merge.size(); i++)
		{
			std::unordered_set<int> regions_merge = clean_regions_need_merge.at(i);

			std::unordered_set<int> merged_queue_set;
			std::vector<distance_pair> merged_priority_queue;

			std::unordered_set<int> merged_visited_vs;

			for (int region_idx : regions_merge)
			{
				std::vector<distance_pair> & queue = priority_queues.at(region_idx);
				for (distance_pair a_pair: queue)
				{
					int v_idx = a_pair.first;
					if (merged_queue_set.find(v_idx) == merged_queue_set.end())
					{
						merged_queue_set.insert(v_idx);
						merged_priority_queue.push_back(a_pair);
					}
				}

				std::unordered_set<int> & maximum_visited_vs = visited_vs.at(region_idx);
				for (int v_idx : maximum_visited_vs)
				{
					merged_visited_vs.insert(v_idx);
				}
			}

			new_queue_types.push_back(0);

			std::make_heap(merged_priority_queue.begin(), merged_priority_queue.end(), greater1());
			new_priority_queues.push_back(merged_priority_queue);

			new_visited_vs.push_back(merged_visited_vs);
		}

		
		for (int i = 0; i < priority_queues.size(); i++)
		{
			if (std::find(non_merge_regions.begin(), non_merge_regions.end(), i) != non_merge_regions.end())
			{
				new_queue_types.push_back(queue_types.at(i));
				new_priority_queues.push_back(priority_queues.at(i));
				new_visited_vs.push_back(visited_vs.at(i));
			}
		}

		queue_types = new_queue_types;
		priority_queues = new_priority_queues;
		visited_vs = new_visited_vs;


		// Update total visted v
		std::unordered_set<int> total_visited_vs;

		// remove
		for (int i = 0; i < visited_vs.size(); i++)
		{
			total_visited_v += visited_vs.at(i).size();
			for (int v_idx : visited_vs.at(i))
			{
				total_visited_vs.insert(v_idx);

				// remove from map
				if (distance_map.find(v_idx) != distance_map.end())
				{
					std::multiset<std::pair<int, double>>::iterator it = distance_location.at(v_idx);
					distance_map.erase(v_idx);
					distance_set.erase(it);
				}
			}
		}


		// Output the visited vs
		std::string debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(total_visited_v) + "_before.obj";
		//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs);

		std::vector<int> visited_vs_vec;
		for (int v_idx : total_visited_vs)
			visited_vs_vec.push_back(v_idx);

		std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(total_visited_v) + "_before.obj";
		if (print_debug_info)
		{
			//printf("visited points: %d\n", total_visited_vs.size());
			export_points2(outname, visited_vs_vec, V);
		}

		// check if the next points are already visited
		int new_next_point = (*distance_set.begin()).first;
		double new_next_dis = (*distance_set.begin()).second;

		if (next_point != new_next_point)
		{
			// Find another region
			local_maximum.push_back(new_next_point);

			std::vector<distance_pair> queue;
			queue.push_back(distance_pair(new_next_point, new_next_dis));
			std::make_heap(queue.begin(), queue.end(), greater1());
			priority_queues.push_back(queue);

			queue_types.push_back(0);

			std::unordered_set<int> visited;
			visited.insert(new_next_point);
			visited_vs.push_back(visited);

			distance_set.erase(distance_set.begin());
			distance_map.erase(new_next_point);
		}
		
		total_visited_v++;


		// Output the visited vs
		debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(total_visited_v) + "_after.obj";
		//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs_after);

		total_visited_vs.insert(new_next_point);
		std::vector<int> total_visited_vs_vec;
		for (int idx : total_visited_vs)
			total_visited_vs_vec.push_back(idx);

		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(total_visited_v) + "_after.obj";
		if (print_debug_info)
		{
			printf("visited points: %d\n", total_visited_v);
			export_points2(outname, total_visited_vs_vec, V);
		}


		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_" + std::to_string(total_visited_v) + ".obj";
		if (print_debug_info)
		{
			printf("Local maximum points: %d\n", local_maximum.size());
			export_points2(outname, local_maximum, V);
		}


		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_" + std::to_string(total_visited_v) + ".obj";
		if (print_debug_info)
		{
			printf("Saddle points: %d\n", saddles.size());
			export_points2(outname, saddles, V);
		}
	}


	local_maximum_points.push_back(start_point);
	local_maximum_points.push_back(last_point);


	std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Local maximum points: %d\n", local_maximum_points.size());
		export_points2(outname, local_maximum, V);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Saddle points: %d\n", saddle_points.size());
		export_points2(outname, saddles, V);
	}
}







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
	std::string modelname)
{
	std::vector<int> local_maximum;
	std::vector<int> saddles;


	// 0 -> the queue is from local maximum
	// 1 -> the queue is from saddle
	std::vector<int> queue_types;
	std::vector<std::list<int>> queues;
	std::vector<std::unordered_set<int>> visited_vs;
	std::vector<std::unordered_set<int>> cutting_face_vs;
	std::vector<double> higheset_dis;


	// Get the distance priority queue
	auto comparator = [](std::pair<int, double> a, std::pair<int, double> b)
	{
		return a.second < b.second;
	};

	std::multiset<std::pair<int, double>, decltype(comparator)> distance_set(comparator);

	std::map<int, double> distance_map;
	std::map<int, std::multiset<std::pair<int, double>>::iterator> distance_location;

	for (int i = 0; i < V.rows(); i++)
	{
		Eigen::Vector3d v_coord = V.row(i);
		Eigen::Vector3d v_vec = v_coord - start;
		double dis = v_vec.dot(slice_dir_vec);

		distance_map.insert(std::pair<int, double>(i, dis));

		std::multiset<std::pair<int, double>>::iterator info = distance_set.insert(std::pair<int, double>(i, dis));
		distance_location.insert(std::pair<int, std::multiset<std::pair<int, double>>::iterator>(i, info));
	}

	int start_point = (*distance_set.begin()).first;
	double start_dis = (*distance_set.begin()).second;
	//printf("start point: %d (dis = %f)\n", start_point, start_dis);

	int last_point = (*distance_set.rbegin()).first;
	double last_dis = (*distance_set.rbegin()).second;
	//printf("last point: %d (dis = %f)\n", last_point, last_dis);

	distance_set.erase(distance_set.begin());
	distance_map.erase(start_point);

	local_maximum.push_back(start_point);

	std::list<int> queue;
	queue.push_back(start_point);
	queues.push_back(queue);

	queue_types.push_back(0);

	std::unordered_set<int> visited;
	visited.insert(start_point);
	visited_vs.push_back(visited);

	std::unordered_set<int> cutting_neighbors;
	std::vector<int> neighbor_vs;
	find_neighbors(start_point, adjVF, F, is_cutting_face, neighbor_vs);
	for (int n = 0; n < adjVV.at(start_point).size(); n++)
	{
		// not find in the surface neighbor
		if (std::find(neighbor_vs.begin(), neighbor_vs.end(), adjVV.at(start_point).at(n)) == neighbor_vs.end())
		{
			cutting_neighbors.insert(adjVV.at(start_point).at(n));
		}
	}
	cutting_face_vs.push_back(cutting_neighbors);

	higheset_dis.push_back(start_dis);

	int total_visited_v = 1;

	int prev_visited_v = 0;

	// while not visit all vertices
	while (total_visited_v < (V.rows() - internal_points.size()) && prev_visited_v != total_visited_v)
	{
		prev_visited_v = total_visited_v;

		std::vector<std::pair<int, int>> regions_need_merge;

		for (int i = 0; i < queues.size(); i++)
		{
			std::list<int> &cur_queue = queues.at(i);
			std::unordered_set<int> &cur_visited = visited_vs.at(i);
			std::unordered_set<int> &cur_cutting_neighbors = cutting_face_vs.at(i);

			int prev_queue_size = cur_queue.size();
			int processed_vs = 0;

			double cur_dis = higheset_dis.at(i);
			int cur_v_for_cur_dis = -1;

			while (processed_vs < prev_queue_size)
			{
				int cur_v = cur_queue.front();
				cur_queue.pop_front();

				processed_vs++;

				std::vector<int> neighbor_vs;
				find_neighbors(cur_v, adjVF, F, is_cutting_face, neighbor_vs);

				std::vector<int> adj_V = adjVV.at(cur_v);

				for (int j = 0; j < adj_V.size(); j++)
				{
					int neighbor_v = adj_V.at(j);

					if (std::find(neighbor_vs.begin(), neighbor_vs.end(), neighbor_v) == neighbor_vs.end())
					{
						cur_cutting_neighbors.insert(neighbor_v);
					}
					else
					{
						if (cur_visited.find(neighbor_v) == cur_visited.end())
						{
							std::vector<int> cluster_idx;
							for (int k = 0; k < visited_vs.size(); k++)
							{
								if (k != i)
								{
									std::unordered_set<int> &other_visited = visited_vs.at(k);
									if (other_visited.find(neighbor_v) != other_visited.end())
									{
										cluster_idx.push_back(k);
									}
								}
							}

							if (cluster_idx.size() == 0)
							{
								cur_queue.push_back(neighbor_v);
								cur_visited.insert(neighbor_v);

								std::vector<int> neighbor_neighbor_vs;
								find_neighbors(neighbor_v, adjVF, F, is_cutting_face, neighbor_neighbor_vs);
								for (int n = 0; n < adjVV.at(neighbor_v).size(); n++)
								{
									if (std::find(neighbor_neighbor_vs.begin(), neighbor_neighbor_vs.end(), adjVV.at(neighbor_v).at(n)) == neighbor_vs.end())
									{
										cur_cutting_neighbors.insert(adjVV.at(neighbor_v).at(n));
									}
								}

								double neighbor_v_dis = distance_map.at(neighbor_v);
								if (neighbor_v_dis > cur_dis)
								{
									cur_dis = neighbor_v_dis;
									cur_v_for_cur_dis = neighbor_v;
								}
							}
							else
							{
								for (int h = 0; h < cluster_idx.size(); h++)
								{
									bool not_found = true;
									for (int l = 0; l < regions_need_merge.size(); l++)
									{
										std::pair<int, int> a_pair = regions_need_merge.at(l);
										if ((a_pair.first == i && a_pair.second == cluster_idx.at(h)) ||
											(a_pair.first == cluster_idx.at(h) && a_pair.second == i))
										{
											not_found = false;
										}
									}

									if (not_found)
									{
										// check if it's connected by cutting faces
										bool is_connected = false;
										
										/// TODO: check if the points that to be added is actually valid
										/// If it's connecting to other regions by cutting faces

										if (!is_connected)
										{
											if (queue_types.at(i) == queue_types.at(cluster_idx.at(h)))
											{
												// 2 local maximum regions are meeting, it's a saddle
												if (queue_types.at(i) == 0)
													saddles.push_back(neighbor_v);
												// 2 saddle regions are meeting, it's a local maximum
												else if (queue_types.at(i) == 1)
													local_maximum.push_back(neighbor_v);
											}
										}

										regions_need_merge.push_back(std::pair<int, int>(i, cluster_idx.at(h)));
									}
								}
							}
						}
					}
				}
			}

			// update the height after growing
			higheset_dis.at(i) = cur_dis;
			//printf("queue id: %d -> furthest dis: %f (idx %d)\n", i, cur_dis, cur_v_for_cur_dis);
		}


		// Merge regions
		std::vector<std::unordered_set<int>> clean_regions_need_merge;
		std::unordered_set<int> merge_regions;

		if (regions_need_merge.size() > 0)
		{
			int num_regions = regions_need_merge.size();

			while (num_regions > 0)
			{
				std::vector<std::pair<int, int>> new_regions_need_merge;

				for (int i = 0; i < regions_need_merge.size(); i++)
				{
					std::pair<int, int> region_pair = regions_need_merge.at(i);
					merge_regions.insert(region_pair.first);
					merge_regions.insert(region_pair.second);

					int first_idx = -1;
					int second_idx = -1;

					for (int j = 0; j < clean_regions_need_merge.size(); j++)
					{
						std::unordered_set<int> region_vec = clean_regions_need_merge.at(j);
						if (region_vec.find(region_pair.first) != region_vec.end())
							first_idx = j;

						if (region_vec.find(region_pair.second) != region_vec.end())
							second_idx = j;
					}

					if (first_idx == -1 && second_idx == -1)
					{
						new_regions_need_merge.push_back(region_pair);
					}
					else if (first_idx == -1 || second_idx == -1)
					{
						int idx = first_idx != -1 ? first_idx : second_idx;
						clean_regions_need_merge.at(idx).insert(region_pair.first);
						clean_regions_need_merge.at(idx).insert(region_pair.second);
					}
					else if (first_idx != second_idx && first_idx != -1 && second_idx != -1)
					{
						int idx = first_idx < second_idx ? first_idx : second_idx;
						int delete_idx = first_idx < second_idx ? second_idx : first_idx;

						std::vector<std::unordered_set<int>> new_clean_regions_need_merge;
						for (int k = 0; k < clean_regions_need_merge.size(); k++)
						{
							if (k != idx && k != delete_idx)
							{
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == idx)
							{
								clean_regions_need_merge.at(idx).insert(region_pair.first);
								clean_regions_need_merge.at(idx).insert(region_pair.second);
								new_clean_regions_need_merge.push_back(clean_regions_need_merge.at(k));
							}
							else if (k == delete_idx)
							{
								continue;
							}
						}

						clean_regions_need_merge = new_clean_regions_need_merge;
					}
				}

				if (regions_need_merge.size() == new_regions_need_merge.size())
				{
					std::unordered_set<int> new_region_merge;
					new_region_merge.insert(regions_need_merge.at(0).first);
					new_region_merge.insert(regions_need_merge.at(0).second);

					clean_regions_need_merge.push_back(new_region_merge);

					new_regions_need_merge.erase(new_regions_need_merge.begin());
				}

				num_regions = new_regions_need_merge.size();
				regions_need_merge = new_regions_need_merge;
			}
		}

		std::vector<int> non_merge_regions;
		for (int i = 0; i < queues.size(); i++)
		{
			if (merge_regions.find(i) == merge_regions.end())
				non_merge_regions.push_back(i);
		}

		std::vector<int> new_queue_types;
		std::vector<std::list<int>> new_queues;
		std::vector<std::unordered_set<int>> new_visited_vs;
		std::vector<std::unordered_set<int>> new_cutting_vs;
		std::vector<double> new_higheset_dis;

		for (int i = 0; i < clean_regions_need_merge.size(); i++)
		{
			std::unordered_set<int> regions_merge = clean_regions_need_merge.at(i);

			std::unordered_set<int> merged_queue_set;
			std::unordered_set<int> merged_visited_vs;
			std::unordered_set<int> merged_cutting_neighbors;

			double merged_maximum_highese_dis = -1;

			for (int region_idx : regions_merge)
			{
				std::list<int> & maximum_queue = queues.at(region_idx);
				while (!maximum_queue.empty())
				{
					merged_queue_set.insert(maximum_queue.front());
					maximum_queue.pop_front();
				}

				std::unordered_set<int> & maximum_visited_vs = visited_vs.at(region_idx);
				for (int v_idx : maximum_visited_vs)
				{
					merged_visited_vs.insert(v_idx);
				}

				std::unordered_set<int> & maximum_cutting_neighbors = cutting_face_vs.at(region_idx);
				for (int v_idx: maximum_cutting_neighbors)
				{
					maximum_cutting_neighbors.insert(v_idx);
				}

				if (merged_maximum_highese_dis < higheset_dis.at(region_idx))
					merged_maximum_highese_dis = higheset_dis.at(region_idx);
			}

			std::list<int> merged_queue;
			for (int v_idx : merged_queue_set)
			{
				merged_queue.push_back(v_idx);
			}

			new_queue_types.push_back(0);
			new_queues.push_back(merged_queue);
			new_visited_vs.push_back(merged_visited_vs);
			new_cutting_vs.push_back(merged_cutting_neighbors);
			new_higheset_dis.push_back(merged_maximum_highese_dis);
		}

		for (int i = 0; i < queues.size(); i++)
		{
			if (std::find(non_merge_regions.begin(), non_merge_regions.end(), i) != non_merge_regions.end())
			{
				new_queue_types.push_back(queue_types.at(i));
				new_queues.push_back(queues.at(i));
				new_visited_vs.push_back(visited_vs.at(i));
				new_cutting_vs.push_back(cutting_face_vs.at(i));
				new_higheset_dis.push_back(higheset_dis.at(i));
			}
		}

		queue_types = new_queue_types;
		queues = new_queues;
		visited_vs = new_visited_vs;
		cutting_face_vs = new_cutting_vs;
		higheset_dis = new_higheset_dis;

		// Update total visted v
		int new_total_vs = 0;
		std::unordered_set<int> total_visited_vs;

		// remove
		for (int i = 0; i < visited_vs.size(); i++)
		{
			new_total_vs += visited_vs.at(i).size();

			for (int v_idx : visited_vs.at(i))
			{
				total_visited_vs.insert(v_idx);

				// remove from queue
				if (distance_map.find(v_idx) != distance_map.end())
				{
					std::multiset<std::pair<int, double>>::iterator it = distance_location.at(v_idx);
					distance_map.erase(v_idx);
					distance_set.erase(it);
				}
			}
		}


		// Output the visited vs
		std::string debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(new_total_vs) + "_before.obj";
		if (print_debug_info)
		{
			//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs);
		}

		std::vector<int> visited_vs_vec;
		for (int v_idx : total_visited_vs)
			visited_vs_vec.push_back(v_idx);

		std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(new_total_vs) + "_before.obj";
		if (print_debug_info)
		{
			//printf("visited points: %d\n", total_visited_vs.size());
			//export_points2(outname, visited_vs_vec, V);
		}


		double furthest_dis = 0.0;
		for (int i = 0; i < higheset_dis.size(); i++)
		{
			if (furthest_dis < higheset_dis.at(i))
				furthest_dis = higheset_dis.at(i);
		}

		// Check if there are lower non_connected  maximum
		std::vector<std::pair<int, double>> vs_below_a_ring;
		while ((*distance_set.begin()).second <= furthest_dis && distance_set.size() > 0)
		{
			vs_below_a_ring.push_back(*(distance_set.begin()));
			distance_map.erase((*distance_set.begin()).first);
			distance_set.erase(distance_set.begin());
			new_total_vs++;
		}
		//printf("# vertices below a ring: %d\n", vs_below_a_ring.size());

		/// First loop: add to current regions
		int prev_size = 0;
		int cur_size = vs_below_a_ring.size();

		// Still can add next vertex to one of regions
		while (prev_size != cur_size && cur_size > 0)
		{
			prev_size = vs_below_a_ring.size();
			//printf("prev size: %d\n", prev_size);

			std::vector<std::pair<int, double>> new_vs_below_a_ring;

			for (int i = 0; i < vs_below_a_ring.size(); i++)
			{
				bool is_neighbor = false;

				int next_v_idx = vs_below_a_ring.at(i).first;

				int region_v_idx = -1; // record whose neighbor the next_v is
				int region_idx = -1;  // record which region the next_v belongs

				std::vector<int> regions_v_idxes;
				std::vector<int> regions_idxes;


				// Check if the vertex is neighbor
				for (int i = 0; i < queues.size(); i++)
				{
					std::list<int> cur_ring = queues.at(i);
					for (std::list<int>::iterator it = cur_ring.begin(); it != cur_ring.end(); ++it)
					{
						int cur_ring_v = *it;

						std::vector<int> neighbor_vs;
						find_neighbors(cur_ring_v, adjVF, F, is_cutting_face, neighbor_vs);

						for (int j = 0; j < neighbor_vs.size(); j++)
						{
							if (next_v_idx == neighbor_vs.at(j))
							{
								is_neighbor = true;
								region_v_idx = cur_ring_v;
								region_idx = i;

								if (std::find(regions_idxes.begin(), regions_idxes.end(), region_idx) == regions_idxes.end())
								{
									regions_v_idxes.push_back(region_v_idx);
									regions_idxes.push_back(region_idx);
								}
							}
						}
					}
				}

				// if this vertex is in a region
				// delete it from distance set, add it to visited v, add it to the queue for next growing
				if (is_neighbor)
				{
					std::list<int> & region_ring = queues.at(region_idx);
					std::unordered_set<int> & region_visited_vs = visited_vs.at(region_idx);
					std::unordered_set<int> & region_cutting_neighbors = cutting_face_vs.at(region_idx);

					// determine if delete its neighbor from the queue
					int num_neighbor_visited = 0;

					std::vector<int> neighbor_vs;
					find_neighbors(region_v_idx, adjVF, F, is_cutting_face, neighbor_vs);

					for (int i = 0; i < neighbor_vs.size(); i++)
					{
						if (region_visited_vs.find(neighbor_vs.at(i)) != region_visited_vs.end())
						{
							num_neighbor_visited++;
						}
					}

					if ((num_neighbor_visited + 1) == neighbor_vs.size())
					{
						// delete the neighbor vertex
						for (std::list<int>::iterator it = region_ring.begin(); it != region_ring.end(); it++)
						{
							if ((*it) == region_v_idx)
							{
								region_ring.erase(it);
								break;
							}
						}
					}

					// add to queue and visited v
					region_ring.push_back(next_v_idx);
					region_visited_vs.insert(next_v_idx);

					// add cutting neighbors
					std::vector<int> next_v_neighbor_vs;
					find_neighbors(next_v_idx, adjVF, F, is_cutting_face, next_v_neighbor_vs);

					// check if it's connected by cutting faces
					std::vector<int> adj_V = adjVV.at(next_v_idx);
					for (int m = 0; m < adj_V.size(); m++)
					{
						if (std::find(next_v_neighbor_vs.begin(), next_v_neighbor_vs.end(), adj_V.at(m)) == next_v_neighbor_vs.end())
						{
							cutting_neighbors.insert(adj_V.at(m));
						}
					}
				}
				else
				{
					new_vs_below_a_ring.push_back(vs_below_a_ring.at(i));
				}
			}

			cur_size = new_vs_below_a_ring.size();
			vs_below_a_ring = new_vs_below_a_ring;
			//printf("cur_size: %d\n", cur_size);
		}


		/// Second loop: create new regions
		/// Cannot add all vertices to current regions
		while (vs_below_a_ring.size() > 0)
		{

			std::vector<int> left_points;
			for (int i = 0; i < vs_below_a_ring.size(); i++)
				left_points.push_back(vs_below_a_ring.at(i).first);

			outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_left_points_" + std::to_string(new_total_vs) + ".obj";
			if (print_debug_info)
			{
				//printf("left points: %d\n", vs_below_a_ring.size());
				//export_points2(outname, left_points, V);
			}

			// Add new region
			int new_v_id = vs_below_a_ring.at(0).first;
			double new_v_dis = vs_below_a_ring.at(0).second;


			if (std::find(internal_points.begin(), internal_points.end(), new_v_id) == internal_points.end())
			{
				// check if it's connected by cutting faces
				std::vector<int> adj_V = adjVV.at(new_v_id);
				
				bool is_connected = false;
				int connected_region = -1;
				for (int m = 0; m < adj_V.size(); m++)
				{
					for (int n = 0; n < cutting_face_vs.size(); n++)
					{
						std::unordered_set<int> &cutting_neighbors = cutting_face_vs.at(n);
						if (cutting_neighbors.find(adj_V.at(m)) != cutting_neighbors.end())
						{
							is_connected = true;
							connected_region = n;
						}
					}
				}

				if (is_connected)
				{
					visited_vs.at(connected_region).insert(new_v_id);
					queues.at(connected_region).push_back(new_v_id);

					double region_dis = higheset_dis.at(connected_region);
					if (new_v_dis > region_dis)
						higheset_dis.at(connected_region) = new_v_dis;

					std::vector<int> neighbor_vs;
					find_neighbors(new_v_id, adjVF, F, is_cutting_face, neighbor_vs);
					for (int n = 0; n < adjVV.at(new_v_id).size(); n++)
					{
						if (std::find(neighbor_vs.begin(), neighbor_vs.end(), adjVV.at(new_v_id).at(n)) == neighbor_vs.end())
						{
							cutting_face_vs.at(connected_region).insert(adjVV.at(new_v_id).at(n));
						}
					}

					vs_below_a_ring.erase(vs_below_a_ring.begin());

					// check if now are connected to previous regions
					if (vs_below_a_ring.size() > 0)
					{
						prev_size = 0;
						cur_size = vs_below_a_ring.size();

						while (prev_size != cur_size && cur_size > 0)
						{
							prev_size = vs_below_a_ring.size();
							//printf("prev size: %d\n", prev_size);

							std::vector<std::pair<int, double>> new_vs_below_a_ring;

							for (int i = 0; i < vs_below_a_ring.size(); i++)
							{
								bool is_neighbor = false;

								int next_v_idx = vs_below_a_ring.at(i).first;

								int region_v_idx = -1; // record whose neighbor the next_v is
								int region_idx = -1;

								std::vector<int> regions_v_idxes;
								std::vector<int> regions_idxes;

								// Check if the vertex is neighbor
								for (int i = 0; i < queues.size(); i++)
								{
									std::list<int> cur_ring = queues.at(i);
									for (std::list<int>::iterator it = cur_ring.begin(); it != cur_ring.end(); ++it)
									{
										int cur_ring_v = *it;

										std::vector<int> neighbor_vs;
										find_neighbors(cur_ring_v, adjVF, F, is_cutting_face, neighbor_vs);

										for (int j = 0; j < neighbor_vs.size(); j++)
										{
											if (next_v_idx == neighbor_vs.at(j))
											{
												is_neighbor = true;
												region_v_idx = cur_ring_v;
												region_idx = i;

												if (std::find(regions_idxes.begin(), regions_idxes.end(), region_idx) == regions_idxes.end())
												{
													regions_v_idxes.push_back(region_v_idx);
													regions_idxes.push_back(region_idx);
												}
											}
										}
									}
								}


								// if this vertex is in a region
								// delete it from distance set, add it to visited v, add it to the queue for next growing
								if (is_neighbor)
								{
									std::list<int> & region_ring = queues.at(region_idx);
									std::unordered_set<int> & region_visited_vs = visited_vs.at(region_idx);

									// determine if delete its neighbor from the queue
									int num_neighbor_visited = 0;

									std::vector<int> neighbor_vs;
									find_neighbors(region_v_idx, adjVF, F, is_cutting_face, neighbor_vs);

									for (int i = 0; i < neighbor_vs.size(); i++)
									{
										if (region_visited_vs.find(neighbor_vs.at(i)) != region_visited_vs.end())
										{
											num_neighbor_visited++;
										}
									}

									if ((num_neighbor_visited + 1) == neighbor_vs.size())
									{
										// delete the neighbor vertex
										for (std::list<int>::iterator it = region_ring.begin(); it != region_ring.end(); it++)
										{
											if ((*it) == region_v_idx)
											{
												region_ring.erase(it);
												break;
											}
										}
									}

									// add to queue and visited v
									region_ring.push_back(next_v_idx);
									region_visited_vs.insert(next_v_idx);
								}
								else
								{
									new_vs_below_a_ring.push_back(vs_below_a_ring.at(i));
								}
							}

							cur_size = new_vs_below_a_ring.size();
							//printf("cur_size: %d\n", cur_size);

							vs_below_a_ring = new_vs_below_a_ring;
						}
					}
				}
				else
				{
					bool is_boundary_point = false;
					for (int k = 0; k < adjVF.at(new_v_id).size(); k++)
					{
						if (is_cutting_face.at(adjVF.at(new_v_id).at(k)))
							is_boundary_point = true;
					}

					Eigen::Vector3d v_n = N_vertices.row(new_v_id);

					if (v_n.dot(slice_dir_vec) < 0)
					{
						local_maximum.push_back(new_v_id);

						queue_types.push_back(0);
					}
					else
					{
						if (is_boundary_point)
						{
							local_maximum.push_back(new_v_id);

							queue_types.push_back(0);
						}
						else
						{
							saddles.push_back(new_v_id);

							queue_types.push_back(1);
						}
					}

					std::list<int> new_queue;
					new_queue.push_back(new_v_id);
					queues.push_back(new_queue);

					std::unordered_set<int> new_visited;
					new_visited.insert(new_v_id);
					visited_vs.push_back(new_visited);

					std::unordered_set<int> new_cutting_vs;
					std::vector<int> neighbor_vs;
					find_neighbors(new_v_id, adjVF, F, is_cutting_face, neighbor_vs);
					for (int n = 0; n < adjVV.at(new_v_id).size(); n++)
					{
						if (std::find(neighbor_vs.begin(), neighbor_vs.end(), adjVV.at(new_v_id).at(n)) == neighbor_vs.end())
						{
							new_cutting_vs.insert(adjVV.at(new_v_id).at(n));
						}
					}
					cutting_face_vs.push_back(new_cutting_vs);

					higheset_dis.push_back(new_v_dis);

					vs_below_a_ring.erase(vs_below_a_ring.begin());

					if (vs_below_a_ring.size() > 0)
					{
						prev_size = 0;
						cur_size = vs_below_a_ring.size();

						while (prev_size != cur_size && cur_size > 0)
						{
							prev_size = vs_below_a_ring.size();
							//printf("prev size: %d\n", prev_size);

							std::vector<std::pair<int, double>> new_vs_below_a_ring;

							for (int i = 0; i < vs_below_a_ring.size(); i++)
							{
								bool is_neighbor = false;

								int next_v_idx = vs_below_a_ring.at(i).first;

								int region_v_idx = -1; // record whose neighbor the next_v is
								int region_idx = -1;

								std::vector<int> regions_v_idxes;
								std::vector<int> regions_idxes;

								// Check if the vertex is neighbor
								for (int i = 0; i < queues.size(); i++)
								{
									std::list<int> cur_ring = queues.at(i);
									for (std::list<int>::iterator it = cur_ring.begin(); it != cur_ring.end(); ++it)
									{
										int cur_ring_v = *it;

										std::vector<int> neighbor_vs;
										find_neighbors(cur_ring_v, adjVF, F, is_cutting_face, neighbor_vs);

										for (int j = 0; j < neighbor_vs.size(); j++)
										{
											if (next_v_idx == neighbor_vs.at(j))
											{
												is_neighbor = true;
												region_v_idx = cur_ring_v;
												region_idx = i;

												if (std::find(regions_idxes.begin(), regions_idxes.end(), region_idx) == regions_idxes.end())
												{
													regions_v_idxes.push_back(region_v_idx);
													regions_idxes.push_back(region_idx);
												}
											}
										}
									}
								}


								// if this vertex is in a region
								// delete it from distance set, add it to visited v, add it to the queue for next growing
								if (is_neighbor)
								{
									std::list<int> & region_ring = queues.at(region_idx);
									std::unordered_set<int> & region_visited_vs = visited_vs.at(region_idx);

									// determine if delete its neighbor from the queue
									int num_neighbor_visited = 0;

									std::vector<int> neighbor_vs;
									find_neighbors(region_v_idx, adjVF, F, is_cutting_face, neighbor_vs);

									for (int i = 0; i < neighbor_vs.size(); i++)
									{
										if (region_visited_vs.find(neighbor_vs.at(i)) != region_visited_vs.end())
										{
											num_neighbor_visited++;
										}
									}

									if ((num_neighbor_visited + 1) == neighbor_vs.size())
									{
										// delete the neighbor vertex
										for (std::list<int>::iterator it = region_ring.begin(); it != region_ring.end(); it++)
										{
											if ((*it) == region_v_idx)
											{
												region_ring.erase(it);
												break;
											}
										}
									}

									// add to queue and visited v
									region_ring.push_back(next_v_idx);
									region_visited_vs.insert(next_v_idx);
								}
								else
								{
									new_vs_below_a_ring.push_back(vs_below_a_ring.at(i));
								}
							}

							cur_size = new_vs_below_a_ring.size();
							//printf("cur_size: %d\n", cur_size);

							vs_below_a_ring = new_vs_below_a_ring;
						}
					}
				}
			}
			else
			{
				vs_below_a_ring.erase(vs_below_a_ring.begin());
			}
		}


		// Update total visted v
		int new_total_vs_after = 0;
		std::unordered_set<int> total_visited_vs_after;
		for (int i = 0; i < visited_vs.size(); i++)
		{
			new_total_vs_after += visited_vs.at(i).size();
			for (int v_idx : visited_vs.at(i))
			{
				total_visited_vs_after.insert(v_idx);
			}
		}

		// Output the visited vs
		debug_filename = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_debug_file_" + std::to_string(new_total_vs) + "_after.obj";
		if (print_debug_info)
		{
			//simple_export_to_OBJ_point_color(debug_filename, V, F, total_visited_vs_after);
		}

		std::vector<int> visited_vs_vec_after;
		for (int v_idx : total_visited_vs_after)
			visited_vs_vec_after.push_back(v_idx);

		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_visited_points_" + std::to_string(new_total_vs) + "_after.obj";
		if (print_debug_info)
		{
			//printf("visited points after: %d\n", visited_vs_vec_after.size());
			//export_points2(outname, visited_vs_vec_after, V);
		}

		total_visited_v = new_total_vs_after;

		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_" + std::to_string(new_total_vs) + ".obj";
		if (print_debug_info)
		{
			//printf("Local maximum points: %d\n", local_maximum.size());
			//export_points2(outname, local_maximum, V);
		}


		outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_" + std::to_string(new_total_vs) + ".obj";
		if (print_debug_info)
		{
			//printf("Saddle points: %d\n", saddles.size());
			//export_points2(outname, saddles, V);
		}
	}


	local_maximum_points.push_back(start_point);
	local_maximum_points.push_back(last_point);


	for (int i = 0; i < local_maximum.size(); i++)
	{
		int p_idx = local_maximum.at(i);
		if (std::find(local_maximum_points.begin(), local_maximum_points.end(), p_idx) == local_maximum_points.end())
			local_maximum_points.push_back(p_idx);
	}


	for (int i = 0; i < saddles.size(); i++)
	{
		int p_idx = saddles.at(i);
		if (std::find(saddle_points.begin(), saddle_points.end(), p_idx) == saddle_points.end())
			saddle_points.push_back(p_idx);
	}


	std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Local maximum points: %d\n", local_maximum_points.size());
		export_points2(outname, local_maximum, V);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points_final.obj";
	if (print_debug_info)
	{
		printf("Final Saddle points: %d\n", saddle_points.size());
		export_points2(outname, saddles, V);
	}
}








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
	Eigen::Vector3d & near_hit_pos,
	Eigen::Vector3d & far_hit_pos,
	Eigen::Vector3d & slice_dir,
	std::vector<std::pair<double, double>> & thin_intervals,
	int dir_idx,
	int block_idx,
	int iteration,
	std::string basedir,
	std::string modelname)
{
	double path_dis = (far_hit_pos - near_hit_pos).dot(slice_dir);

	std::vector<int> internal_points;
	
	std::vector<Eigen::VectorXd> surface_vs;
	std::unordered_map<int, int> old_v_2_new_v_idx;
	std::unordered_map<int, int> new_v_2_old_v_idx;
	for (int i = 0; i < V.rows(); i++)
	{
		std::vector<int> adj_F = adjVF.at(i);
		bool has_non_cutting_face = false;
		for (int j = 0; j < adj_F.size(); j++)
		{
			if (!is_cutting_face.at(adj_F.at(j)))
			{
				has_non_cutting_face = true;
			}
		}
		if (!has_non_cutting_face)
		{
			internal_points.push_back(i);
		}
		else
		{
			surface_vs.push_back(V.row(i).transpose());
			old_v_2_new_v_idx.insert(std::pair<int, int>(i, surface_vs.size() - 1));
			new_v_2_old_v_idx.insert(std::pair<int, int>(surface_vs.size() - 1, i));
		}
	}
	printf("\n# Internal point: %d\n", internal_points.size());

	//std::vector<Eigen::VectorXi> surface_fs;
	//for (int f = 0; f < F.rows(); f++)
	//{
	//	if (!is_cutting_face.at(f))
	//	{
	//		Eigen::VectorXi new_face(3);
	//		new_face(0) = old_v_2_new_v_idx.at(F(f, 0));
	//		new_face(1) = old_v_2_new_v_idx.at(F(f, 1));
	//		new_face(2) = old_v_2_new_v_idx.at(F(f, 2));
	//		surface_fs.push_back(new_face);
	//	}
	//}
	//
	//Eigen::MatrixXd surface_V;
	//Eigen::MatrixXi surface_F;
	//convert_to_Eigen(surface_vs, surface_V);
	//convert_to_Eigen(surface_fs, surface_F);
	//
	//Eigen::MatrixXd surface_N;
	//igl::per_vertex_normals(surface_V, surface_F, surface_N);
	//
	//std::vector<std::vector<int>> surface_adjVV;
	//igl::adjacency_list(surface_F, surface_adjVV);
	//
	//Eigen::MatrixXi surface_adjFF, surface_adjFFi;
	//igl::triangle_triangle_adjacency(surface_F, surface_adjFF, surface_adjFFi);
	//
	//std::vector<std::vector<int>> surface_adjVF;
	//std::vector<std::vector<int>> surface_adjVI;
	//igl::vertex_triangle_adjacency(surface_V.rows(), surface_F, surface_adjVF, surface_adjVI);
	//
	//std::vector<int> surface_is_cutting_face(surface_F.rows(), false);

	// From near side
	std::string outname = modelname + "_near";
	std::vector<int> local_maximum_points_near;
	std::vector<int> saddle_points_near;
	
	find_special_points3(
		V, F, N_vertices, internal_points,
		adjVV, adjVF, adjTT, is_cutting_face, 
		slice_dir, near_hit_pos,
		local_maximum_points_near, saddle_points_near,
		dir_idx, block_idx, iteration, basedir, outname);

	// From far side
	outname = modelname + "_far";
	std::vector<int> local_maximum_points_far;
	std::vector<int> saddle_points_far;
	Eigen::Vector3d slice_dir_reverse = -1.0 * slice_dir;

	find_special_points3(
		V, F, N_vertices, internal_points,
		adjVV, adjVF, adjTT, is_cutting_face,
		slice_dir_reverse, far_hit_pos,
		local_maximum_points_far, saddle_points_far,
		dir_idx, block_idx, iteration, basedir, outname);


	//find_special_points(
	//	surface_V, surface_F, surface_N,
	//	surface_adjVV, surface_adjVF, surface_adjFF, is_cutting_face,
	//	slice_dir_reverse, far_hit_pos,
	//	local_maximum_points_near, saddle_points_near,
	//	dir_idx, block_idx, iteration, basedir, outname);


	std::vector<int> local_maximum_points;
	std::vector<int> saddle_points;
	for (int i = 0; i < local_maximum_points_near.size(); i++)
	{
		//int v_idx = new_v_2_old_v_idx.at(local_maximum_points_near.at(i));
		int v_idx = local_maximum_points_near.at(i);
		if (std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
			local_maximum_points.push_back(v_idx);
	}
	for (int i = 0; i < saddle_points_near.size(); i++)
	{
		//int v_idx = new_v_2_old_v_idx.at(saddle_points_near.at(i));
		int v_idx = saddle_points_near.at(i);
		if (std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
			saddle_points.push_back(v_idx);
	}

	for (int i = 0; i < local_maximum_points_far.size(); i++)
	{
		//int v_idx = new_v_2_old_v_idx.at(local_maximum_points_far.at(i));
		int v_idx = local_maximum_points_far.at(i);
		if (std::find(local_maximum_points.begin(), local_maximum_points.end(), v_idx ) == local_maximum_points.end() &&
			std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
			local_maximum_points.push_back(v_idx);
	}
	for (int i = 0; i < saddle_points_far.size(); i++)
	{
		//int v_idx = new_v_2_old_v_idx.at(saddle_points_far.at(i));
		int v_idx = saddle_points_far.at(i);
		if (std::find(saddle_points.begin(), saddle_points.end(), v_idx) == saddle_points.end() &&
			std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
			saddle_points.push_back(v_idx);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points.obj";
	if (print_debug_info)
	{
		printf("Local maximum points: %d\n", local_maximum_points.size());
		export_points2(outname, local_maximum_points, V);
	}

	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points.obj";
	if (print_debug_info)
	{
		printf("Saddle points: %d\n", saddle_points.size());
		export_points2(outname, saddle_points, V);
	}


	/// Old version
	/*
	std::vector<int> local_maximum_points;
	std::vector<int> local_minimum_points;

	std::vector<int> potential_saddle_points;

	// Identify the local maximum
	for (int v = 0; v < V.rows(); v++)
	{
		Eigen::Vector3d v_coord = V.row(v);
		Eigen::Vector3d v_n = N_vertices.row(v);

		// When the point is facing the correct way
		if (v_n.dot(slice_dir) > std::cos(radians(45)) || v_n.dot(slice_dir) < std::cos(radians(135)))
		{
			// Exclude neighbors that are on cutting face
			std::vector<int> neighbor_vs;
			//int num_cutting_faces = find_neighbors(v, adjVF, F, is_cutting_face, neighbor_vs);
			int num_cutting_faces = find_2nd_neighbors(v, adjVF, F, is_cutting_face, neighbor_vs);

			// If the vertex is internal vertex
			if (num_cutting_faces == adjVF.at(v).size())
				continue;


			int num_below = 0;
			int num_above = 0;
			int num_equal = 0;


			std::unordered_map<int, int> neighbor_signs;
			for (int i = 0; i <neighbor_vs.size(); i++)
			{
				int n_v_idx = neighbor_vs.at(i);

				if (v_n.dot(slice_dir) > 0)
				{
					//Eigen::Vector3d v_d = v_coord - near_hit_pos;
					//double v_dis = v_d.dot(slice_dir);
					double v_dis = smoothed_distance(v, adjVF, V, F, is_cutting_face, near_hit_pos, slice_dir);

					// Smooth the neighbor distance
					double n_v_dis = smoothed_distance(n_v_idx, adjVF, V, F, is_cutting_face, near_hit_pos, slice_dir);

					double diff = v_dis - n_v_dis;
					//printf("dis diff: %f\n", diff);

					if (diff > 0.0001)
					{
						num_below++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 0));
					}
					else if (diff < -0.0001)
					{
						num_above++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 1));
					}
					else
					{
						num_equal++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 2));
					}
				}
				else
				{
					Eigen::Vector3d slice_dir_reverse = -1.0 * slice_dir;

					//Eigen::Vector3d v_d_reverse = v_coord - far_hit_pos;
					//double v_dis_reverse = v_d_reverse.dot(slice_dir_reverse);
					double v_dis_reverse = smoothed_distance(v, adjVF, V, F, is_cutting_face, far_hit_pos, slice_dir_reverse);

					// Smooth the neighbor distance
					double n_v_dis_reverse = smoothed_distance(n_v_idx, adjVF, V, F, is_cutting_face, far_hit_pos, slice_dir_reverse);

					double diff = v_dis_reverse - n_v_dis_reverse;
					//printf("dis diff: %f\n", diff);

					if (diff > 0.0001)
					{
						num_below++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 0));
					}
					else if (diff < -0.0001)
					{
						num_above++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 1));
					}
					else
					{
						num_equal++;
						neighbor_signs.insert(std::pair<int, int>(n_v_idx, 2));
					}

				}
			}

			if (num_below == neighbor_vs.size())
			{
				local_maximum_points.push_back(v);
			}

			if (num_above == neighbor_vs.size())
			{
				local_minimum_points.push_back(v);
			}


			std::vector<int> oriented_first_ring_f;
			std::vector<int> oriented_first_ring_v;

			std::vector<int> oriented_second_ring_f;
			std::vector<int> oriented_second_ring_v;

			get_oriented_neighbor(v, adjVV, adjVF, adjTT, F, is_cutting_face, oriented_first_ring_f, oriented_first_ring_v);
			
			//get_oriented_2nd_neighbor(v, adjVV, adjVF, adjTT, F, is_cutting_face, oriented_second_ring_f, oriented_second_ring_v);

			int prev_sign = -1;
			int sign_change = 0;

			for (int i = 0; i < oriented_first_ring_v.size(); i++)
			{
				int n_v_id = oriented_first_ring_v.at(i);
				if (std::find(neighbor_vs.begin(), neighbor_vs.end(), n_v_id) != neighbor_vs.end())
				{
					int sign = neighbor_signs.at(n_v_id);
					if (prev_sign == -1)
						prev_sign = sign;
					else if (sign != 2 && prev_sign != sign)
					{
						sign_change++;
						prev_sign = sign;
					}
				}
			}

			if (neighbor_vs.size() == oriented_first_ring_v.size())
			{
				if (sign_change > 2)
				{
					potential_saddle_points.push_back(v);
				}
			}
			else
			{
				if (sign_change > 1)
				{
					potential_saddle_points.push_back(v);
				}
			}
		}
	}

	std::vector<int> saddle_points;
	for (int i = 0; i < potential_saddle_points.size(); i++)
	{
		int v_idx = potential_saddle_points.at(i);
		std::vector<int> adj_F = adjVF.at(v_idx);
		
		int total_face = 0;
		int num_valid_face = 0;
		bool has_cutting_face = false;

		for (int j = 0; j < adj_F.size(); j++)
		{
			int f_idx = adj_F.at(j);
			Eigen::Vector3d f_n = N_faces.row(f_idx);

			if (!is_cutting_face.at(f_idx))
			{
				total_face++;
				if (f_n.dot(slice_dir) > std::cos(radians(20)) || f_n.dot(slice_dir) < std::cos(radians(160)))
					num_valid_face++;
			}
			else
			{
				has_cutting_face = true;
			}
		}

		if (num_valid_face == total_face || has_cutting_face)
			saddle_points.push_back(v_idx);
	}



	std::string outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_maximum_points.obj";
	if (print_debug_info)
	{
		printf("Local maximum points: %d\n", local_maximum_points.size());
		export_points2(outname, local_maximum_points, V);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_local_minimum_points.obj";
	if (print_debug_info)
	{
		printf("Local minimum points: %d\n", local_minimum_points.size());
		export_points2(outname, local_minimum_points, V);
	}


	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_potential_saddle_points.obj";
	if (print_debug_info)
	{
		printf("Potential Saddle points: %d\n", potential_saddle_points.size());
		export_points2(outname, potential_saddle_points, V);
	}

	outname = basedir + "/" + std::to_string(block_idx) + "_" + modelname + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_saddle_points.obj";
	if (print_debug_info)
	{
		printf("Saddle points: %d\n", saddle_points.size());
		export_points2(outname, saddle_points, V);
	}
	*/


	// Defining a lambda comparison function to sort the intervals
	auto compFunct = [](const std::pair<double, double> & interval1, const std::pair<double, double> & interval2)
	{ return interval1.first < interval2.first; };

	std::multiset<std::pair<double, double>, decltype(compFunct)> dangerous_interval_set(compFunct);

	double forbidden_interval_dis = thin_epsilon * 1.5;
	//double forbidden_interval_dis = thin_epsilon * 1.0;


	/// Old version
	/*
	for (int i = 0; i < local_maximum_points.size(); i++)
	{
		int v_id = local_maximum_points.at(i);

		Eigen::Vector3d v_coord = V.row(v_id);
		Eigen::Vector3d v_n = N_vertices.row(v_id);

		double closest_dis = 10000.0;
		int closest_idx = -1;

		std::list<int> queue;
		std::unordered_set<int> visited;

		visited.insert(v_id);

		std::vector<int> adj_T = adjVF.at(v_id);
		for (int w = 0; w < adj_T.size(); w++)
		{
			int f_idx = adj_T.at(w);
			Eigen::Vector3i f = F.row(f_idx);

			if (!is_cutting_face.at(f_idx))
			{
				for (int j = 0; j < 3; j++)
				{
					if (f(j) != v_id)
					{
						if (visited.find(f(j)) == visited.end())
						{
							queue.push_back(f(j));
							visited.insert(f(j));
						}
					}
				}
			}
		}

		while (!queue.empty())
		{
			int cur_v = queue.front();
			queue.pop_front();

			Eigen::Vector3d cur_v_coord = V.row(cur_v);
			Eigen::Vector3d dis_vec = v_coord - cur_v_coord;
			double dis = -1.0;
			
			if (v_n.dot(slice_dir) > 0)
				dis = dis_vec.dot(slice_dir);
			else
				dis = dis_vec.dot(-1.0 * slice_dir);

			if (dis <= forbidden_interval_dis && dis > 0)
			{
				//if (std::find(local_minimum_points.begin(), local_minimum_points.end(), cur_v) != local_minimum_points.end())
				if (std::find(saddle_points.begin(), saddle_points.end(), cur_v) != saddle_points.end())
				{
					if (closest_dis > dis)
					{
						closest_dis = dis;
						closest_idx = cur_v;
					}
				}
			}

			std::vector<int> cur_v_adj_F = adjVF.at(cur_v);
			for (int w = 0; w < cur_v_adj_F.size(); w++)
			{
				int cur_v_n_f_idx = cur_v_adj_F.at(w);
				Eigen::Vector3i cur_v_n_f = F.row(cur_v_n_f_idx);

				if (!is_cutting_face.at(cur_v_n_f_idx))
				{
					for (int j = 0; j < 3; j++)
					{
						int cur_v_n = cur_v_n_f(j);
						if (cur_v_n != cur_v)
						{
							if (visited.find(cur_v_n) == visited.end())
							{
								Eigen::Vector3d cur_v_n_coord = V.row(cur_v_n);
								Eigen::Vector3d cur_v_n_dis_vec = v_coord - cur_v_n_coord;

								double cur_v_n_dis = -1.0;

								if (v_n.dot(slice_dir) > 0)
									cur_v_n_dis = cur_v_n_dis_vec.dot(slice_dir);
								else
									cur_v_n_dis = cur_v_n_dis_vec.dot(-1.0 * slice_dir);
								
								if (cur_v_n_dis <= forbidden_interval_dis && cur_v_n_dis > 0)
								{
									queue.push_back(cur_v_n);
									visited.insert(cur_v_n);
								}
							}
						}
					}
				}
			}
		}


		//// Find the closest interval
		//for (int j = 0; j < local_minimum_points.size(); j++)
		//{
		//	int n_v_id = local_minimum_points.at(j);
		//	Eigen::Vector3d n_v_coord = V.row(n_v_id);
		//
		//	Eigen::Vector3d dis_vec = v_coord - n_v_coord;
		//
		//	if (v_n.dot(slice_dir) > 0)
		//	{
		//		double dis = dis_vec.dot(slice_dir);
		//		if (closest_dis > dis && dis > 0)
		//		{
		//			closest_dis = dis;
		//			closest_idx = n_v_id;
		//		}
		//	}
		//	else
		//	{
		//		Eigen::Vector3d slice_dir_reverse = -1.0 * slice_dir;
		//		double dis = dis_vec.dot(slice_dir_reverse);
		//		if (closest_dis > dis && dis > 0)
		//		{
		//			closest_dis = dis;
		//			closest_idx = n_v_id;
		//		}
		//	}
		//}

		//printf("closest dis: %f\n", closest_dis);
		//printf("closest idx: %d\n", closest_idx);

		Eigen::Vector3d n_v_coord = V.row(closest_idx);

		if (closest_dis < forbidden_interval_dis)
		{
			if (v_n.dot(slice_dir) > 0)
			{
				double end = (v_coord - near_hit_pos).dot(slice_dir);
				double start = (n_v_coord - near_hit_pos).dot(slice_dir);
				
				start -= 0.2 * forbidden_interval_dis;
				end += 0.2 * forbidden_interval_dis;

				std::pair<double, double> a_interval(start, end);
				dangerous_interval_set.insert(a_interval);
			}
			else
			{
				double start = (v_coord - near_hit_pos).dot(slice_dir);
				double end = (n_v_coord - near_hit_pos).dot(slice_dir);

				start -= 0.2 * forbidden_interval_dis;
				end += 0.2 * forbidden_interval_dis;

				std::pair<double, double> a_interval(start, end);
				dangerous_interval_set.insert(a_interval);
			}
		}
		else
		{
			if (v_n.dot(slice_dir) > 0)
			{
				double end = (v_coord - near_hit_pos).dot(slice_dir);
				double start = end - forbidden_interval_dis;

				end += 0.2 * forbidden_interval_dis;

				std::pair<double, double> a_interval(start, end);
				dangerous_interval_set.insert(a_interval);
			}
			else
			{
				double start = (v_coord - near_hit_pos).dot(slice_dir);
				double end = start + forbidden_interval_dis;

				start -= 0.2 * forbidden_interval_dis;

				std::pair<double, double> a_interval(start, end);
				dangerous_interval_set.insert(a_interval);

			}
		}
	}
	

	/// Also expand the saddle points
	for (int i = 0; i < saddle_points.size(); i++)
	{
		Eigen::Vector3d v_coord = V.row(saddle_points.at(i));
		Eigen::Vector3d v_n = N_vertices.row(saddle_points.at(i));

		if (v_n.dot(slice_dir) > 0)
		{
			//double end = (v_coord - near_hit_pos).dot(slice_dir);
			//double start = end - forbidden_interval_dis;
			//end += 0.1 * forbidden_interval_dis;

			double start = (v_coord - near_hit_pos).dot(slice_dir);
			double end = start + forbidden_interval_dis;
			start -= 0.2 * forbidden_interval_dis;

			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
		else
		{
			//double start = (v_coord - near_hit_pos).dot(slice_dir);
			//double end = start + forbidden_interval_dis;
			//start -= 0.1 * forbidden_interval_dis;

			double end = (v_coord - near_hit_pos).dot(slice_dir);
			double start = end - forbidden_interval_dis;
			end += 0.2 * forbidden_interval_dis;

			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
	}
	*/



	for (int i = 0; i < local_maximum_points.size(); i++)
	{
		int v_id = local_maximum_points.at(i);

		Eigen::Vector3d v_coord = V.row(v_id);
		Eigen::Vector3d v_n = N_vertices.row(v_id);

		if (v_n.dot(slice_dir) > 0)
		{
			double end = (v_coord - near_hit_pos).dot(slice_dir);
			double start = end - forbidden_interval_dis;

			end += 0.1 * forbidden_interval_dis;

			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
		else
		{
			double start = (v_coord - near_hit_pos).dot(slice_dir);
			double end = start + forbidden_interval_dis;

			start -= 0.1 * forbidden_interval_dis;

			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
	}
	
	//forbidden_interval_dis *= 1.5;

	for (int i = 0; i < saddle_points.size(); i++)
	{
		Eigen::Vector3d v_coord = V.row(saddle_points.at(i));
		Eigen::Vector3d v_n = N_vertices.row(saddle_points.at(i));
	
		if (v_n.dot(slice_dir) > 0)
		{
			//// below
			//double end = (v_coord - near_hit_pos).dot(slice_dir);
			//double start = end - forbidden_interval_dis;
			//end += 0.1 * forbidden_interval_dis;

			// above
			double start = (v_coord - near_hit_pos).dot(slice_dir);
			double end = start + forbidden_interval_dis;
			start -= 0.1 * forbidden_interval_dis;
	
			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
		else
		{
			//// below
			//double start = (v_coord - near_hit_pos).dot(slice_dir);
			//double end = start + forbidden_interval_dis;
			//start -= 0.1 * forbidden_interval_dis;

			// above
			double end = (v_coord - near_hit_pos).dot(slice_dir);
			double start = end - forbidden_interval_dis;
			end += 0.1 * forbidden_interval_dis;
	
			std::pair<double, double> a_interval(start, end);
			dangerous_interval_set.insert(a_interval);
		}
	}


	// Merge dangerous interval
	std::vector<std::pair<double, double>> merged_dangerous_interval;
	std::pair<double, double> current_interval(0, 0);
	int idx = 0;

	for (std::pair<double, double> elem : dangerous_interval_set)
	{
		if (idx == 0)
		{
			current_interval.first = elem.first;
			if (current_interval.first < thin_epsilon)
				current_interval.first = 0.0;

			current_interval.second = elem.second;
			idx++;
		}
		else
		{
			double dis = elem.first - current_interval.second;
			if (dis > 0.0001)
			{
				merged_dangerous_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
				current_interval.first = elem.first;
				current_interval.second = elem.second;
			}
			else if (current_interval.second < elem.second)
			{
				current_interval.second = elem.second;
			}

			if (idx == dangerous_interval_set.size() - 1)
			{
				if (path_dis - current_interval.second < thin_epsilon)
					current_interval.second = path_dis;

				merged_dangerous_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
			}

			idx++;
		}
	}

	// Visualize the dangerous regions
	std::vector<bool> f_in_dangerous_intervals(F.rows(), false);
	for (int f = 0; f < F.rows(); f++)
	{
		for (int i = 0; i < merged_dangerous_interval.size(); i++)
		{
			double start = merged_dangerous_interval.at(i).first;
			double end = merged_dangerous_interval.at(i).second;

			Eigen::Vector3d f_centroid;
			get_tri_centroid(f, V, F, f_centroid);

			double dis = (f_centroid - near_hit_pos).dot(slice_dir);
			if (dis >= start && dis <= end)
			{
				f_in_dangerous_intervals.at(f) = true;
				break;
			}
		}
	}

	std::vector<int> colored_tri;

	outname  = basedir + "/" +
		std::to_string(block_idx) + "_" +
		modelname + "_" +
		std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_surface_seg.obj";
	std::string mtuname = modelname + "_surface_seg.mtl";
	std::string mtufile = basedir + "/" + mtuname;

	if (print_debug_info)
	{
		colored_tri.clear();

		export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);

		FILE *file, *mtu_file;
		file = fopen(outname.c_str(), "w");
		mtu_file = fopen(mtufile.c_str(), "w");

		if (file)
		{
			// Create MTU color map
			fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
			fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
			fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
			fprintf(mtu_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
			fclose(mtu_file);

			// Create OBJ mesh file
			fprintf(file, "mtllib %s\n", mtuname.c_str());

			// Write V
			for (int i = 0; i < (int)V.rows(); i++)
				fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

			// Write F
			for (int f = 0; f < (int)F.rows(); f++)
			{
				if (!is_cutting_face.at(f))
				{
					if (f_in_dangerous_intervals.at(f))
						fprintf(file, "%s", "usemtl yellow\n");
					else
						fprintf(file, "%s", "usemtl gray\n");
				}
				else
					fprintf(file, "%s", "usemtl gray\n");

				fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
			}

			fclose(file);
		}
		else
			std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
	}


	for (int i = 0; i < merged_dangerous_interval.size(); i++)
	{
		//printf("[%f, %f]\n", merged_dangerous_interval.at(i).first, merged_dangerous_interval.at(i).second);
		thin_intervals.push_back(merged_dangerous_interval.at(i));
	}
}



void enumerate_all_cuts(
	int num_cuts,
	int num_open_intervals,
	std::vector<std::vector<int>> & num_cuts_in_interval)
{
	if(num_open_intervals == 1)
	{
		num_cuts_in_interval.emplace_back(std::initializer_list<int>{num_cuts});
		return;
	}

	CombinationGenerator gen(num_cuts + num_open_intervals - 1, num_open_intervals - 1);

	std::vector<int> combination;
	while (gen.next(combination))
	{
		//for (int i = 0; i < combination.size(); ++i)
		//	printf("%d ", combination.at(i));
		//printf("\n");

		std::vector<int> left(combination.size() + 1);
		std::vector<int> right(combination.size() + 1);

		left.at(0) = -1;
		std::copy(combination.begin(), combination.end(), left.begin() + 1);

		right.at(combination.size()) = num_cuts + num_open_intervals - 1;
		std::copy(combination.begin(), combination.end(), right.begin());

		const int tuple_size = combination.size() + 1;
		std::vector<int> tuple(tuple_size);
		for (int i = 0; i < tuple_size; ++i)
			tuple.at(i) = right.at(i) - left.at(i) - 1;

		num_cuts_in_interval.push_back(tuple);
	}
}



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
	std::string & modelname)
{

	std::vector<std::pair<double, double>> temp_slice_intervals;
	temp_slice_intervals = slice_intervals;

	std::vector<std::pair<bool, bool>> is_intervals_skinny;
	std::vector<std::pair<double, double>> intervals_skinny_min_dis;
	std::vector<std::pair<double, double>> intervals_skinny_max_dis;

	std::vector<std::pair<int, int>> interval_change_dir_from_last_step; // if current slice is shortened before, don't go back
	for (int i = 0; i < temp_slice_intervals.size(); i++)
	{
		std::pair<int, int> a_interval_change(-1, -1);
		interval_change_dir_from_last_step.push_back(a_interval_change);
	}

	bool change = false;

	std::vector<std::pair<double, double>> best_intervals;
	int best_num_non_skinny_slices = -1000;
	double max_near_dis = -1000.0;
	double max_far_dis = -1000.0;


	int iteration = 0;
	do
	{
		//printf("Adjusting offset iter: %d\n", iteration);
		is_thin_slice2(
			slice_dir,
			thin_epsilon,
			hit_pos,
			temp_slice_intervals,
			V_block, F_block, F_block_areas,
			cutting_face,
			is_intervals_skinny,
			intervals_skinny_min_dis,
			intervals_skinny_max_dis,
			debug_folder, 
			modelname);

		int current_non_skinny_slices = 0;
		double current_near_dis = 1000.0;
		double current_far_dis = 1000.0;
		for (int i = 0; i < temp_slice_intervals.size(); i++)
		{
			if (!is_intervals_skinny.at(i).first && !is_intervals_skinny.at(i).second)
				current_non_skinny_slices++;
			else
			{
				if (intervals_skinny_min_dis.at(i).first < current_near_dis)
					current_near_dis = intervals_skinny_max_dis.at(i).first;

				if (intervals_skinny_min_dis.at(i).second < current_far_dis)
					current_far_dis = intervals_skinny_max_dis.at(i).second;
			}
		}

		if (current_non_skinny_slices > best_num_non_skinny_slices)
		{
			best_intervals = temp_slice_intervals;
			best_num_non_skinny_slices = current_non_skinny_slices;
		}
		else
		{
			if (current_near_dis > max_near_dis && current_far_dis > max_far_dis)
			{
				best_intervals = temp_slice_intervals;
				max_near_dis = current_near_dis;
				max_far_dis = current_far_dis;
			}
		}


		std::vector<std::pair<double, double>> new_slice_intervals;
		std::vector<std::pair<int, int>> new_interval_change_dir_from_last_step;
		change = grow_skinny_slice2(
			thin_epsilon, 
			thickness,
			temp_slice_intervals,
			new_slice_intervals,
			is_intervals_skinny,
			intervals_skinny_min_dis,
			intervals_skinny_max_dis,
			interval_change_dir_from_last_step,
			new_interval_change_dir_from_last_step,
			debug_folder, 
			modelname);


		if (change)
		{
			temp_slice_intervals = new_slice_intervals;
			interval_change_dir_from_last_step = new_interval_change_dir_from_last_step;
		}


		// Get rid of last thick slice
		int num_slice = temp_slice_intervals.size();

		double last_start = temp_slice_intervals.at(num_slice - 1).first;
		double last_end = temp_slice_intervals.at(num_slice - 1).second;

		//if ((last_end - last_start) < thin_epsilon)
		if ((last_end - last_start) < 0.25 * thickness)
		{
			double last_dis = last_end - last_start;
			double new_last_dis = 2.0 * last_dis;

			double last_second_end = last_end - new_last_dis;

			//double last_second_start = temp_slice_intervals.at(num_slice - 2).first;
			//double thick = (last_end - last_second_start) * 0.5;
			//temp_slice_intervals.at(num_slice - 2).second = last_second_start + thick;
			//temp_slice_intervals.at(num_slice - 1).first = last_second_start + thick;

			temp_slice_intervals.at(num_slice - 2).second = last_second_end;
			temp_slice_intervals.at(num_slice - 1).first = last_second_end;
		}

		iteration++;

	} while (change && iteration < 50);


	if (iteration == 50)
	{
		printf("Could find the best slicing solution, choose the best one so far!\n\n");
		temp_slice_intervals= best_intervals;
	}

	slice_intervals = temp_slice_intervals;

	//for (int i = 0; i < temp_slice_intervals.size(); i++)
	//{
	//	double start = temp_slice_intervals.at(i).first;
	//	double end = temp_slice_intervals.at(i).second;
	//
	//	if ((end - start) < 0.2 * thickness)
	//	{
	//		bool prev = false;
	//		bool next = false;
	//
	//		double prev_start, prev_end, prev_dis;
	//		double next_start, next_end, next_dis;
	//
	//		if (i == 0)
	//			next = true;
	//		else
	//		{
	//			prev_start = temp_slice_intervals.at(i - 1).first;
	//			prev_end = temp_slice_intervals.at(i - 1).second;
	//			prev_dis = prev_end - prev_start;
	//
	//			next_start = temp_slice_intervals.at(i + 1).first;
	//			next_end = temp_slice_intervals.at(i + 1).second;
	//			next_dis = next_end - next_start;
	//
	//			if (prev_dis > next_dis)
	//				prev = true;
	//			else if (prev_dis < next_dis)
	//				prev = true;
	//			else
	//				prev = true;
	//		}
	//
	//		if (prev)
	//		{
	//			double dis = 0.25 * prev_dis;
	//			temp_slice_intervals.at(i - 1).second = prev_end - dis;
	//			temp_slice_intervals.at(i).first = prev_end - dis;
	//		}
	//		else if (next)
	//		{
	//			double dis = 0.25 * next_dis;
	//			temp_slice_intervals.at(i).second = next_start + dis;
	//			temp_slice_intervals.at(i + 1).first = next_start + dis;
	//		}
	//	}
	//}

}