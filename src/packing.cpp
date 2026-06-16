#include <igl/point_mesh_squared_distance.h>
#include <igl/bounding_box_diagonal.h>
#include <igl/triangle_triangle_adjacency.h>
#include <igl/edge_topology.h>
#include <igl/avg_edge_length.h>
#include <algorithm>
#include <igl/avg_edge_length.h>
#include <igl/is_edge_manifold.h>

#include <registration/utils/filesystem_utils.h>

#include "packing.h"
#include "graphcut_wrapper.h"

#define SORTED_PAIR(i, j) {std::min(i, j), std::max(i, j)}

namespace gc_params
{
    const double SAME_LABEL_COST = 0.1;
    const double DIFF_LABEL_COST = 100.0;
    const double SAME_REGION_COS_ANGLE_TOL = cos(radians(75.0));
};

struct SmoothCostData
{
    SmoothCostData(const Eigen::MatrixXd &V,
                   const Eigen::MatrixXi &F,
                   const Eigen::MatrixXi &FF)
    : V(V)
    , F(F)
    , FF(FF)
    {
    
    }

    const Eigen::MatrixXd &V;
    const Eigen::MatrixXi &F;
    const Eigen::MatrixXi &FF;
};
static double SmoothCostFnExtra(int s1, int s2, int l1, int l2, void *data)
{
    const SmoothCostData *smoothData = (const SmoothCostData*) data;

    if(l1 == l2)
        return 0.0;
    else
    {
        double cost = 5.0;

			  Eigen::Vector3d n1;
			  get_tri_normal(s1, smoothData->V, smoothData->F, n1);

			  Eigen::Vector3d n2;
			  get_tri_normal(s2, smoothData->V, smoothData->F, n2);

        const double dot = n1.dot(n2);
        if(dot < 0.5)
            cost = 4;//*= 0.8;

        return cost;
    }
}

void exportAccessibilityOBJ(/*const*/ Eigen::MatrixXd &V,
                            /*const*/ Eigen::MatrixXi &F,
                            /*const*/ std::vector<ACCESSIBLE> &accessibility,
                            const int block_idx,
                            const int slice_idx,
                            /*const*/ std::string &base_dir,
                            const std::string &model_name,
                            const std::string &suffix)
{
	std::string mtuname = model_name + "_block_" + std::to_string(block_idx) + "_slice_" + std::to_string(slice_idx) + "_" + suffix;
	std::string outname = mtuname;
	simple_export_to_OBJ(base_dir, mtuname, outname, V, F, accessibility);
}

extern bool print_debug_info;

// Read slice info from .txt file
void read_slice_info_file(
	std::string final_slices_info,
	std::vector<std::string> & filenames)
{
	FILE *f;
	f = fopen(final_slices_info.c_str(), "r");
	if (!f)
	{
		printf("Could not find file: %s\n", final_slices_info.c_str());
		return;
	}

	char line[2048];
	while (fgets(line, 2048, f) != NULL)
	{
		std::string filename(line);
		filename = filename.substr(0, filename.length() - 1);
		filenames.push_back(filename);
	}
}



// Read slice obj file
void read_slices(
	std::vector<std::string> & filenames,
	std::string basedir,
	std::vector<Eigen::Vector3d> & slicing_dirs,
	std::vector<Eigen::MatrixXd> & slices_V, 
	std::vector<Eigen::MatrixXi> & slices_F,
	std::vector<std::vector<bool>> & slices_cutting_faces,
	bool if_rotate)
{
	slices_V.resize(filenames.size());
	slices_F.resize(filenames.size());
	slices_cutting_faces.resize(filenames.size());
	std::cout << "Total slices: " << std::to_string(slices_V.size()) << std::endl;

	for (int s = 0; s < filenames.size(); s++)
	{
		std::string file = filenames.at(s);
		std::size_t idx_s;
		std::size_t idx_e;

		std::size_t idx = file.find("_");
		int cnt = 1;
		while (cnt < 4)
		{
			idx = file.find("_", idx + 1);
			if (idx == std::string::npos)
				idx_s = std::string::npos;
			cnt++;
			if (cnt == 2)
				idx_s = idx;
			if (cnt == 3)
				idx_e = idx;
		}

		int dir_idx = -1;

		if (idx_s == std::string::npos)
		{
			std::cout << "Cannot find idx of directions from filename: " << filenames.at(s) << std::endl;
		}
		else
		{
			//std::cout << file.substr(idx_s + 1, idx_e - idx_s - 1) << std::endl;
			dir_idx = stoi(file.substr(idx_s + 1, idx_e - idx_s - 1));
		}

		Eigen::MatrixXd s_V;
		Eigen::MatrixXi s_F;
		std::vector<bool> s_cutting_face;
		//std::string material = "material_0";
		std::string material = "gray";

		read_obj_file_with_mtu(file, basedir, dir_idx, s_V, s_F, s_cutting_face, material);
		slices_cutting_faces.at(s) = s_cutting_face;

		//igl::readOBJ(file, s_V, s_F);

		if (if_rotate && dir_idx > -1)
		{
			Eigen::Vector3d direction = slicing_dirs.at(dir_idx);
			Eigen::Vector3d pole(0.0, 0.0, 1.0);
			Eigen::Vector3d u = pole.cross(direction);
			u.normalize();
			double theta = acos(pole.dot(direction));

			Eigen::Matrix3d rot;
			if (direction == pole || direction == -pole)
				rot = Eigen::Matrix3d::Identity();
			else
				get_rotation_m(u, theta, rot);

			// Rotate the slice 
			s_V = s_V * rot;

			// Move the slice to z-plane
			Eigen::Vector3d slice_bb_min = s_V.colwise().minCoeff();
			s_V = s_V.rowwise() - Eigen::RowVector3d(0.0, 0.0, slice_bb_min.z());
		}

		slices_V.at(s) = s_V;
		slices_F.at(s) = s_F;
	}

	//// Check rotation
	//for (int i = 0; i < slices_V.size(); i++)
	//{ 
	//	std::string file = filenames.at(i);
	//	file = file.substr(0, file.length() - 5);
	//	std::string filename = basedir + "/" + file + "_packed.obj";
	//	igl::writeOBJ(filename, slices_V.at(i), slices_F.at(i));
	//}
}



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
	std::unordered_map<int, std::vector<int>> & candidate_regions)
{
	std::vector<std::vector<ACCESSIBLE>> all_F_accessibility;
	all_F_accessibility.resize(slices_V.size());

	for (int obj_idx = 0; obj_idx < slices_V.size(); obj_idx++)
	{
		Eigen::MatrixXd obj_V = slices_V.at(obj_idx);
		Eigen::MatrixXi obj_F = slices_F.at(obj_idx);

		// Occlusion test
		std::vector<ACCESSIBLE> F_accessibility;
		Eigen::Vector3d milling_dir(0.0, 0.0, 1.0);
		occlusion_test(milling_dir, obj_V, obj_F, slice_thickness, offset, degree_radia_epsilon, area_epsilon, n_samples_per_area_unit, F_accessibility);
		all_F_accessibility.at(obj_idx) = F_accessibility;

		int n_f_positive = 0;
		int n_f_negative = 0;
		for (int f = 0; f < obj_F.rows(); f++)
		{
			Eigen::Vector3d n;
			get_tri_normal(f, obj_V, obj_F, n);

			// Eliminate intersection faces
			double dot_product = milling_dir.dot(n);
			if (dot_product <= 0.999 && dot_product >= -0.999)
			{
				if (F_accessibility.at(f) == POSITIVE)
					n_f_positive++;

				if (F_accessibility.at(f) == NEGATIVE)
					n_f_negative++;
			}
		}

		if (n_f_negative <= 10 || n_f_positive <= 10)
			single_milling.push_back(obj_idx);
		else
			double_milling.push_back(obj_idx);
	}


	for (int i = 0; i < double_milling.size(); i++)
	{
		int obj_idx = double_milling.at(i);

		Eigen::MatrixXd obj_V = slices_V.at(obj_idx);
		Eigen::MatrixXi obj_F = slices_F.at(obj_idx);

		// Find the candidate regions
		// Find the edge information to construct a graph
		Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
		Eigen::MatrixXi FE;  // face -> edge: #F x 3
		Eigen::MatrixXi EF;  // edge -> face: #E x 2
		igl::edge_topology(obj_V, obj_F, EV, FE, EF);

		std::vector<int> candidate_region;
		for (int f = 0; f < obj_F.rows(); f++)
		{
			Eigen::Vector3i edges = FE.row(f);
			for (int e = 0; e < 3; e++)
			{
				int f1 = EF(edges(e), 0);
				int f2 = EF(edges(e), 1);

				if (std::find(candidate_region.begin(), candidate_region.end(), f1) == candidate_region.end() &&
					std::find(candidate_region.begin(), candidate_region.end(), f2) == candidate_region.end())
				{
					std::vector<ACCESSIBLE> obj_F_accessibility = all_F_accessibility.at(obj_idx);

					if ((obj_F_accessibility.at(f1) != NEITHER && obj_F_accessibility.at(f2) != NEITHER && obj_F_accessibility.at(f1) != obj_F_accessibility.at(f2)) ||
						(obj_F_accessibility.at(f1) == BOTH && obj_F_accessibility.at(f2) == BOTH))
					{
						candidate_region.push_back(f1);
						candidate_region.push_back(f2);
					}
				}
			}
		}

		std::pair<int, std::vector<int>> pair;
		pair.first = obj_idx;
		pair.second = candidate_region;
		candidate_regions.insert(pair);
	}
}



// Pack slices
void packing(
	std::vector<int> & slices,
	std::vector<Eigen::MatrixXd> & slices_V, 
	std::vector<Eigen::MatrixXi> & slices_F, 
	double distance, 
	double canvas_width, 
	double canvas_height, 
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> & packed_slices)
{
	std::set<int> slices_to_pack;
	for (int s = 0; s < slices.size(); s++)
		slices_to_pack.insert(slices.at(s));

	// Packing
	int previous_size = 0;
	while (slices_to_pack.size() > 0 && previous_size != slices_to_pack.size())
	{
		previous_size = slices_to_pack.size();
		std::vector<std::pair<int, Eigen::Vector3d>> packed;

		BinPack2D::ContentAccumulator<int> inputContent;

		for (int s : slices_to_pack)
		{
			Eigen::Vector3d slice_bb_min = slices_V.at(s).colwise().minCoeff();
			Eigen::Vector3d slice_bb_max = slices_V.at(s).colwise().maxCoeff();

			//int width = std::ceil(slice_bb_max.x() - slice_bb_min.x()) + distance;
			//int height = std::ceil(slice_bb_max.y() - slice_bb_min.y()) + distance;
			double width = slice_bb_max.x() - slice_bb_min.x() + distance;
			double height = slice_bb_max.y() - slice_bb_min.y() + distance;

			int content_id = s;

			inputContent += BinPack2D::Content<int>(content_id, BinPack2D::Coord(), BinPack2D::Size(width, height), false);
		}

		inputContent.Sort();

		// Create some bins!
		BinPack2D::CanvasArray<int> canvasArray = BinPack2D::UniformCanvasArrayBuilder<int>(canvas_width, canvas_height, 1).Build();

		// A place to store content that didnt fit into the canvas array.
		BinPack2D::ContentAccumulator<int> remainder;

		// try to pack content into the bins.
		canvasArray.Place(inputContent, remainder);

		// A place to store packed content.
		BinPack2D::ContentAccumulator<int> outputContent;

		// Read all placed content.
		canvasArray.CollectContent(outputContent);

		// parse output.
		typedef BinPack2D::Content<int>::Vector::iterator binpack2d_iterator;
		printf("Packed:\n");

		for (binpack2d_iterator itor = outputContent.Get().begin(); itor != outputContent.Get().end(); itor++) 
		{
			const BinPack2D::Content<int> &content = *itor;

			// retreive your data
			const int &slice_id = content.content;

			slices_to_pack.erase(slice_id);

			Eigen::Vector3d pos((double)content.coord.x, (double)content.coord.y, (double)content.coord.z);

			std::pair<int, Eigen::Vector3d> pair;
			pair.first = content.rotated? -slice_id : slice_id;
			pair.second = pos;
			packed.push_back(pair);

			printf("\t%d of size %3dx%3d at position %3d,%3d,%2d rotated=%s\n",
				slice_id,
				content.size.w,
				content.size.h,
				content.coord.x,
				content.coord.y,
				content.coord.z,
				(content.rotated ? "yes" : " no"));
		}
		packed_slices.push_back(packed);

		printf("NOT Packed:\n");
		for (binpack2d_iterator itor = remainder.Get().begin(); itor != remainder.Get().end(); itor++) 
		{

			const BinPack2D::Content<int> &content = *itor;

			const int &slice_id = content.content;

			printf("\t%d of size %3dx%3d\n",
				slice_id,
				content.size.w,
				content.size.h);
		}
	}

	if (slices_to_pack.size() != 0)
		std::cerr << "Some pieces cannot be putted on a pack with the given sizes\n";
}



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
	std::vector<Eigen::MatrixXi> & connectors_F)
{
	Eigen::Vector3d canvas_min(0, 0, 0), canvas_max(0, 0, 0);

	for (int i = 0; i < packed_meshes_V.size(); i++)
	{
		Eigen::Vector3d bb_min = packed_meshes_V.at(i).colwise().minCoeff();
		Eigen::Vector3d bb_max = packed_meshes_V.at(i).colwise().maxCoeff();

		canvas_min.x() = std::min(canvas_min.x(), bb_min.x());
		canvas_min.y() = std::min(canvas_min.y(), bb_min.y());
		canvas_min.z() = std::min(canvas_min.z(), bb_min.z());

		canvas_max.x() = std::max(canvas_max.x(), bb_max.x());
		canvas_max.y() = std::max(canvas_max.y(), bb_max.y());
		canvas_max.z() = std::max(canvas_max.z(), bb_max.z());
	}

	double width = canvas_max.x() - canvas_min.x();
	double height = canvas_max.y() - canvas_min.y();

	packing_dirs.at(2).y() = height + 20.0;
	packing_dirs.at(3).x() = width + 20.0;


	// First connect the outter layer to frame
	// Then connect inner models to the outter layer
	// Peeling process
	std::vector<int> peeling;
	std::vector<std::vector<int>> peeled_layer;
	std::vector<std::vector<int>> unblocked_directions;
	unblocked_directions.resize(packed_meshes_V.size());

	while (peeling.size() < packed_meshes_V.size())
	{
		std::vector<int> peeled;
		for (int i = 0; i < packed_meshes_V.size(); i++)
		{
			if (std::find(peeling.begin(), peeling.end(), i) == peeling.end())
			{
				std::vector<int> unblocked_direction;
				if (!is_blocked(i, packed_meshes_V.at(i), packed_meshes_V, peeling, unblocked_direction))
				{
					peeled.push_back(i);
				}

				unblocked_directions.at(i) = unblocked_direction;
			}
		}
		for (int j = 0; j < peeled.size(); j++)
			peeling.push_back(peeled.at(j));

		peeled_layer.push_back(peeled);
	}


	// Create frame structure
	Eigen::Vector3d min_corner, max_corner;
	Eigen::MatrixXd V_frame;
	Eigen::MatrixXi F_frame;

	min_corner = Eigen::Vector3d(-20.0, -20.0 - 5.0, 0.0);
	max_corner = Eigen::Vector3d(width + 20.0, -20.0, slice_thickness + 10.0);
	create_box_geometry(min_corner, max_corner, V_frame, F_frame);
	connectors_V.push_back(V_frame);
	connectors_F.push_back(F_frame);

	min_corner = Eigen::Vector3d(-20.0 - 5.0, -20.0 - 5.0, 0.0);
	max_corner = Eigen::Vector3d(-20.0, height + 20.0 + 5.0, slice_thickness + 10.0);
	create_box_geometry(min_corner, max_corner, V_frame, F_frame);
	connectors_V.push_back(V_frame);
	connectors_F.push_back(F_frame);

	min_corner = Eigen::Vector3d(-20.0, height + 20.0, 0.0);
	max_corner = Eigen::Vector3d(width + 20.0, height + 20.0 + 5.0, slice_thickness + 10.0);
	create_box_geometry(min_corner, max_corner, V_frame, F_frame);
	connectors_V.push_back(V_frame);
	connectors_F.push_back(F_frame);

	min_corner = Eigen::Vector3d(width + 20.0, -20.0 - 5.0, 0.0);
	max_corner = Eigen::Vector3d(width + 20.0 + 5.0, height + 20.0 + 5.0, slice_thickness + 10.0);
	create_box_geometry(min_corner, max_corner, V_frame, F_frame);
	connectors_V.push_back(V_frame);
	connectors_F.push_back(F_frame);

	std::vector<int> connected;
	
	bool first = true;
	//	Only connect objects to previous layer
	for (int i = 0; i < peeled_layer.size(); i++)
	{
		std::vector<int> previous_layer, current_layer;
		if (i > 0)
		{
			first = false;
			previous_layer = peeled_layer.at(i - 1);
		}

		current_layer = peeled_layer.at(i);

		std::vector<int> move_to_next_layer;
		for (int j = 0; j < current_layer.size(); j++)
		{
			// If cannot be connected 
			// Move to the next layer
			int obj_idx = current_layer.at(j);

			if (!if_connected(obj_idx, first, connector_thickness, previous_layer, candidate_regions, unblocked_directions, packed_meshes_V, packed_meshes_F, connectors_V, connectors_F))
				move_to_next_layer.push_back(obj_idx);
			else
				connected.push_back(obj_idx);
		}

		if (move_to_next_layer.size() > 0)
		{
			if ((i + 1) >= peeled_layer.size())
			{
				std::vector<int> new_peeled_layer;
				peeled_layer.push_back(new_peeled_layer);
			}
		
			for (int k = 0; k < move_to_next_layer.size(); k++)
			{
				int obj_idx = move_to_next_layer.at(k);
				std::vector<int> unblocked_direction = unblocked_directions.at(obj_idx);
				is_blocked(obj_idx, packed_meshes_V.at(obj_idx), packed_meshes_V, connected, unblocked_direction);
		
				peeled_layer.at(i + 1).push_back(obj_idx);
			}
		}
	}
}





//// Pack slices directly from slicing operation
//void pack_slices(
//	std::vector<Eigen::Vector3d>& slicing_dirs, 
//	std::vector<std::tuple<int, int, int, int, int>>& final_slices, 
//	double distance, 
//	double canvas_width, 
//	double canvas_height,
//	std::string basedir,
//	std::string modelname,
//	std::vector<Eigen::MatrixXd> & slices_V,
//	std::vector<Eigen::MatrixXi> & slices_F)
//{
//	slices_V.resize(final_slices.size());
//	slices_F.resize(final_slices.size());
//
//	std::vector<std::string> filenames;
//
//	for (int s = 0; s < final_slices.size(); s++)
//	{
//		std::string slice_filename = std::to_string(std::get<0>(final_slices.at(s))) + "_" +
//									 std::to_string(std::get<1>(final_slices.at(s))) + "_" +
//									 std::to_string(std::get<2>(final_slices.at(s))) + "_" +
//									 modelname + "_slice_" +
//									 std::to_string(std::get<3>(final_slices.at(s))) + "_" +
//									 std::to_string(std::get<4>(final_slices.at(s))) + ".obj";
//
//		filenames.push_back(slice_filename);
//	}
//
//	//read_slices(filenames, basedir, slicing_dirs, slices_V, slices_F, true);
//}



// Get the new meshes after packing
// Translated to new locations
void get_packed_mesh(
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> & packed_slices,
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::vector<std::vector<bool>> & slices_cutting_face,
	std::vector<std::string> & slices_filenames,
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::vector<std::vector<std::vector<bool>>> & packed_meshes_cutting_face,
	std::vector<std::vector<std::string>> & packed_meshes_filename)
{
	packed_meshes_V.resize(packed_slices.size());
	packed_meshes_F.resize(packed_slices.size());
	packed_meshes_cutting_face.resize(packed_slices.size());
	packed_meshes_filename.resize(packed_slices.size());

	for (unsigned int i = 0; i < packed_slices.size(); i++) 
	{
		std::vector<Eigen::MatrixXd> one_pack_slices_V;
		std::vector<Eigen::MatrixXi> one_pack_slices_F;
		std::vector<std::vector<bool>> one_pack_slices_cutting_face;
		std::vector<std::string> one_pack_slices_filenames;

		one_pack_slices_V.resize(packed_slices.at(i).size());
		one_pack_slices_F.resize(packed_slices.at(i).size());
		one_pack_slices_cutting_face.resize(packed_slices.at(i).size());
		one_pack_slices_filenames.resize(packed_slices.at(i).size());

		for (unsigned int j = 0; j < packed_slices.at(i).size(); j++) 
		{
			std::pair<int, Eigen::Vector3d> pair = packed_slices[i][j];
			Eigen::MatrixXd s_V;
			Eigen::MatrixXi s_F;

			int id;
			if (pair.first < 0) {
				id = (-pair.first);
				s_V = slices_V.at(id);
				s_F = slices_F.at(id);

				Eigen::Matrix3d rot;
				get_rotation_m(Eigen::Vector3d(0, 0, 1), M_PI / 2, rot);
				s_V = s_V * rot;
			}
			else {
				id = pair.first;
				s_V = slices_V.at(id);
				s_F = slices_F.at(id);
			}

			Eigen::Vector3d bb_min = s_V.colwise().minCoeff();
			s_V = s_V.rowwise() - bb_min.transpose();
			s_V = s_V.rowwise() + pair.second.transpose();

			one_pack_slices_V.at(j) = s_V;
			one_pack_slices_F.at(j) = s_F;
			one_pack_slices_cutting_face.at(j) = slices_cutting_face.at(id);
			one_pack_slices_filenames.at(j) = slices_filenames.at(id);
		}

		packed_meshes_V.at(i) = one_pack_slices_V;
		packed_meshes_F.at(i) = one_pack_slices_F;
		packed_meshes_cutting_face.at(i) = one_pack_slices_cutting_face;
		packed_meshes_filename.at(i) = one_pack_slices_filenames;
	}
}




// Get the new meshes after packing
// Translated to new locations
// And find the regions where could be placed the connectors
void get_packed_mesh_with_candidate_regions(
	std::vector<std::vector<std::pair<int, Eigen::Vector3d>>> & packed_slices, 
	std::vector<Eigen::MatrixXd> & slices_V,
	std::vector<Eigen::MatrixXi> & slices_F,
	std::unordered_map<int, std::vector<int>> & candidate_regions_map,
	std::vector<Eigen::MatrixXd> & packed_meshes_V,
	std::vector<Eigen::MatrixXi> & packed_meshes_F,
	std::vector<std::vector<int>> & candidate_regions)
{
	int count = 0;

	for (unsigned int i = 0; i < packed_slices.size(); i++) {
		for (unsigned int j = 0; j < packed_slices.at(i).size(); j++) {
			std::pair<int, Eigen::Vector3d> pair = packed_slices[i][j];
			Eigen::MatrixXd s_V;
			Eigen::MatrixXi s_F;

			int id;
			if (pair.first < 0) {
				id = (-pair.first);
				s_V = slices_V.at(id);
				s_F = slices_F.at(id);

				Eigen::Matrix3d rot;
				s_V = s_V * rot;
			}
			else {
				id = pair.first;
				s_V = slices_V.at(id);
				s_F = slices_F.at(id);
			}

			Eigen::Vector3d bb_min = s_V.colwise().minCoeff();
			s_V = s_V.rowwise() - bb_min.transpose();
			s_V = s_V.rowwise() + pair.second.transpose();
			
			packed_meshes_V.at(count) = s_V;
			packed_meshes_F.at(count) = s_F;

			candidate_regions.push_back(candidate_regions_map.at(id));

			count++;
		}
	}
}



// Export all packed meshes to one single file
void export_packed_mesh(
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::string basedir, 
	std::string modelname)
{
	for (int i = 0; i < packed_meshes_V.size(); i++)
	{
		std::string filename = basedir + "/" + modelname + "_packed" + std::to_string(i) +".obj";
		FILE *file = fopen(filename.c_str(), "w");

		if (file)
		{
			int v_count = 0;

			for (int m = 0; m < packed_meshes_V.at(i).size(); m++)
			{
				Eigen::MatrixXd V = packed_meshes_V.at(i).at(m);
				Eigen::MatrixXi F = packed_meshes_F.at(i).at(m);

				// Write V
				for (int i = 0; i < (int)V.rows(); i++)
					fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

				// Write F
				for (int i = 0; i < (int)F.rows(); i++)
					fprintf(file, "f %d %d %d\n", F(i, 0) + v_count + 1, F(i, 1) + v_count + 1, F(i, 2) + v_count + 1);

				v_count += V.rows();
			}
		}

		fclose(file);
	}
}






// Export packed meshes separately
void export_packed_mesh_separately(
	std::vector<std::vector<Eigen::MatrixXd>> & packed_meshes_V,
	std::vector<std::vector<Eigen::MatrixXi>> & packed_meshes_F,
	std::vector<std::vector<std::vector<bool>>> & packed_meshes_cutting_face,
	std::vector<std::vector<std::string>> & packed_meshes_filenames,
	std::string basedir,
	std::string modelname)
{
	for (int i = 0; i < packed_meshes_V.size(); i++)
	{
		
		for (int m = 0; m < packed_meshes_V.at(i).size(); m++)
		{
			std::string filename = basedir + "/" + packed_meshes_filenames.at(i).at(m);

			std::string objname = packed_meshes_filenames.at(i).at(m).substr(0, packed_meshes_filenames.at(i).at(m).length() - 4);
			std::cout << objname << std::endl;
			std::string mtuname = objname + ".mtl";
			//std::string mtuname = objname + ".mtu";

			FILE *file = fopen(filename.c_str(), "w");

			Eigen::MatrixXd V = packed_meshes_V.at(i).at(m);
			Eigen::MatrixXi F = packed_meshes_F.at(i).at(m);
			std::vector<bool> cutting_face = packed_meshes_cutting_face.at(i).at(m);

			std::vector<int> colored_tris;
			for (int f = 0; f < F.rows(); f++)
			{
				if (cutting_face.size() > 0 && cutting_face.at(f))
					colored_tris.push_back(f);
			}

			file = fopen(filename.c_str(), "w");

			if (file)
			{
				// Create OBJ mesh file
				fprintf(file, "mtllib %s\n", mtuname.c_str());
				//fprintf(file, "usemtl COLOR0\n");

				// Write V
				for (int i = 0; i < (int)V.rows(); i++)
					fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

				// Write F
				for (int i = 0; i < (int)F.rows(); i++)
				{
					if (std::find(colored_tris.begin(), colored_tris.end(), i) != colored_tris.end())
						fprintf(file, "%s", "usemtl gray\n");
					else
						fprintf(file, "%s", "usemtl other\n");
						//fprintf(file, "%s", "usemtl color\n");

					fprintf(file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
				}

				fclose(file);
			}
			else
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
		}
	}
}






// Create connector geometry
void create_box_geometry(
	Eigen::Vector3d & min_corner,
	Eigen::Vector3d & max_corner, 
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F)
{
	V = (Eigen::MatrixXd(8, 3) <<
		min_corner.x(), min_corner.y(), min_corner.z(),
		max_corner.x(), min_corner.y(), min_corner.z(),
		max_corner.x(), min_corner.y(), max_corner.z(),
		min_corner.x(), min_corner.y(), max_corner.z(),
		min_corner.x(), max_corner.y(), min_corner.z(),
		max_corner.x(), max_corner.y(), min_corner.z(),
		max_corner.x(), max_corner.y(), max_corner.z(),
		min_corner.x(), max_corner.y(), max_corner.z()).finished();

	
	F = (Eigen::MatrixXi(12, 3) <<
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



// Find the directions that are not blocked
bool is_blocked(
	int idx,
	Eigen::MatrixXd & V, 
	std::vector<Eigen::MatrixXd> & all_V,
	std::vector<int> & connected,
	std::vector<int> & unblocked_directions)
{
	Eigen::Vector3d bb_min = V.colwise().minCoeff();
	Eigen::Vector3d bb_max = V.colwise().maxCoeff();

	bool blocked0 = false;
	bool blocked1 = false;
	bool blocked2 = false;
	bool blocked3 = false;

	for (int i = 0; i < all_V.size(); i++)
	{
		if (i != idx && std::find(connected.begin(), connected.end(), i) == connected.end())
		{
			Eigen::Vector3d min_corner = all_V.at(i).colwise().minCoeff();
			Eigen::Vector3d max_corner = all_V.at(i).colwise().maxCoeff();

			if (max_corner.y() < bb_min.y() && line_overlap(bb_min.x(), bb_max.x(), min_corner.x(), max_corner.x()))
				blocked0 = true;
			
			if (max_corner.x() < bb_min.x() && line_overlap(bb_min.y(), bb_max.y(), min_corner.y(), max_corner.y()))
				blocked1 = true;

			if (min_corner.y() > bb_max.y() && line_overlap(bb_min.x(), bb_max.x(), min_corner.x(), max_corner.x()))
				blocked2 = true;

			if (min_corner.x() > bb_max.x() && line_overlap(bb_min.y(), bb_max.y(), min_corner.y(), max_corner.y()))
				blocked3 = true;
		}
	}

	if (!blocked0) unblocked_directions.push_back(0);
	if (!blocked1) unblocked_directions.push_back(1);
	if (!blocked2) unblocked_directions.push_back(2);
	if (!blocked3) unblocked_directions.push_back(3);


	return blocked0 && blocked1 && blocked2 && blocked3;
}



// Test if other_obj blocks obj at direction dir_idx
bool is_blocked2(
	int dir_idx, 
	Eigen::MatrixXd & obj_V, 
	Eigen::MatrixXd & other_obj_V)
{
	Eigen::Vector3d bb_min = obj_V.colwise().minCoeff();
	Eigen::Vector3d bb_max = obj_V.colwise().maxCoeff();

	Eigen::Vector3d min_corner = other_obj_V.colwise().minCoeff();
	Eigen::Vector3d max_corner = other_obj_V.colwise().maxCoeff();

	if (dir_idx == 0)
		if (max_corner.y() < bb_min.y())
			return true;
	
	if (dir_idx == 1)
		if (max_corner.x() < bb_min.x())
			return true;

	if (dir_idx == 2)
		if (min_corner.y() > bb_max.y())
			return true;

	if (dir_idx == 3)
		if (min_corner.x() > bb_max.x())
			return true;

	return false;
}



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
	std::vector<Eigen::MatrixXi> & connector_F)
{
	// If it's the first layer, connect to the rectangle frame
	if (first)
	{
		Eigen::MatrixXd obj_V = packed_meshes_V.at(obj_idx);
		Eigen::MatrixXi obj_F = packed_meshes_F.at(obj_idx);

		std::vector<int> unblocked_dirs = unblocked_directions.at(obj_idx);
		std::vector<int> candidate_region = candidate_regions.at(obj_idx);

		double shortest_len = 10000.0;
		Eigen::MatrixXd V_conn;
		Eigen::MatrixXi F_conn;

		// Create connectors
		for (int d = 0; d < unblocked_dirs.size(); d++)
		{
			int d_idx = unblocked_dirs.at(d);
			Eigen::Vector3d packing_dir = packing_dirs.at(d_idx);

			for (int r = 0; r < candidate_region.size(); r++)
			{
				int f_id = candidate_region.at(r);

				Eigen::Vector3d tri_centroid;
				Eigen::Vector3d tri_normal;
				get_tri_centroid(f_id, obj_V, obj_F, tri_centroid);
				get_tri_normal(f_id, obj_V, obj_F, tri_normal);

				if (tri_normal.dot(packing_dir.normalized()) < 0.5)
					continue;
				else
				{
					double len = 0.0;
					Eigen::Vector3d distance;
					if (d_idx == 0 || d_idx == 2)
						distance = Eigen::Vector3d(0.0, tri_centroid.y(), 0.0) - packing_dir;
					else
						distance = Eigen::Vector3d(tri_centroid.x(), 0.0, 0.0) - packing_dir;	

					len = distance.norm();
					Eigen::Vector3d end_point = tri_centroid - distance;
					
					if (len < shortest_len)
					{
						shortest_len = len;

						Eigen::Vector3d min_corner;
						Eigen::Vector3d max_corner;

						if (end_point.x() < tri_centroid.x() || end_point.y() < tri_centroid.y() || end_point.z() < tri_centroid.z())
						{
							min_corner = end_point;
							max_corner = tri_centroid;
						}
						else
						{
							min_corner = tri_centroid;
							max_corner = end_point;
						}

						min_corner = min_corner - Eigen::Vector3d(connector_thickness / 2.0, connector_thickness / 2.0, connector_thickness / 2.0);
						max_corner = max_corner + Eigen::Vector3d(connector_thickness / 2.0, connector_thickness / 2.0, connector_thickness / 2.0);

						create_box_geometry(min_corner, max_corner, V_conn, F_conn);
					}
				}
			}
		}

		if (shortest_len < 10000.0)
		{
			connector_V.push_back(V_conn);
			connector_F.push_back(F_conn);

			return true;
		}

		return false;
	}
	// Else, connect to obj of previous layer
	else
	{
		// Try to find the find previous-layer object to connect to
		Eigen::MatrixXd obj_V = packed_meshes_V.at(obj_idx);
		Eigen::MatrixXi obj_F = packed_meshes_F.at(obj_idx);

		std::vector<int> obj_unblocked_dirs = unblocked_directions.at(obj_idx);
		std::vector<int> obj_candidate_region = candidate_regions.at(obj_idx);

		double shortest_len = 10000.0;
		Eigen::MatrixXd V_conn;
		Eigen::MatrixXi F_conn;
		

		for (int d = 0; d < obj_unblocked_dirs.size(); d++)
		{
			for (int i = 0; i < previous_layer.size(); i++)
			{
				int frame_idx = previous_layer.at(i);

				Eigen::MatrixXd frame_V = packed_meshes_V.at(frame_idx);
				Eigen::MatrixXi frame_F = packed_meshes_F.at(frame_idx);

				// Check if the previous object is along unblocked_dirs
				if (is_blocked2(obj_unblocked_dirs.at(d), obj_V, frame_V))
				{
					std::vector<int> frame_candidate_region = candidate_regions.at(frame_idx);
					
					for (int r1 = 0; r1 < obj_candidate_region.size(); r1++)
					{
						for (int r2 = 0; r2 < frame_candidate_region.size(); r2++)
						{
							int f_id1 = obj_candidate_region.at(r1);
							int f_id2 = frame_candidate_region.at(r2);

							Eigen::Vector3d tri_centroid1, tri_centroid2;
							Eigen::Vector3d tri_normal1, tri_normal2;
							get_tri_centroid(f_id1, obj_V, obj_F, tri_centroid1);
							get_tri_normal(f_id1, obj_V, obj_F, tri_normal1);
							get_tri_centroid(f_id2, frame_V, frame_F, tri_centroid2);
							get_tri_normal(f_id2, frame_V, frame_F, tri_normal2);

							// If the normals of those triangles are pointing to each other, then it's possible
							if (tri_normal1.dot(tri_normal2) > -0.5)
								continue;
							else
							{
								double len = 0.0;
								Eigen::Vector3d bar = tri_centroid1 - tri_centroid2;
								len = bar.norm();

								if (len < shortest_len)
								{
									shortest_len = len;

									Eigen::Vector3d min_corner(-connector_thickness / 2.0, -connector_thickness / 2.0, -len / 2.0);
									Eigen::Vector3d max_corner(connector_thickness / 2.0, connector_thickness / 2.0, len / 2.0);

									Eigen::MatrixXd bar_V;
									create_box_geometry(min_corner, max_corner, bar_V, F_conn);

									// Translate and rotate the bar
									Eigen::Vector3d pole(0.0, 0.0, 1.0);
									Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
									double dot_product = bar.dot(pole);
									
									if (dot_product != 1.0 && dot_product != -1.0)
									{
										Eigen::Vector3d u = bar.cross(pole);
										u.normalize();

										double theta_cos = bar.normalized().dot(pole);

										get_rotation_m2(u, theta_cos, rotation);
									}

									V_conn = bar_V * rotation;
									Eigen::Vector3d translation = 0.5 * (tri_centroid1 + tri_centroid2);
									V_conn = V_conn.rowwise() + translation.transpose();
								}
							}
						}
					}
				}
			}
		}

		if (shortest_len < 10000.0)
		{
			connector_V.push_back(V_conn);
			connector_F.push_back(F_conn);

			return true;
		}

	}

	return false;
}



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
	std::vector<int> & candidate_region)
{
	// Occlusion test
	Eigen::Vector3d milling_dir(0.0, 0.0, 1.0);
	occlusion_test(milling_dir, V, F, thickness, offset, degree_epsilon, area_epsilon, n_samples_per_area_unit, F_accessibility);


	// Find the edge information to construct a graph
	Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
	Eigen::MatrixXi FE;  // face -> edge: #F x 3
	Eigen::MatrixXi EF;  // edge -> face: #E x 2
	igl::edge_topology(V, F, EV, FE, EF);

	for (int f = 0; f < F.rows(); f++)
	{
		Eigen::Vector3i edges = FE.row(f);
		for (int e = 0; e < 3; e++)
		{
			int f1 = EF(edges(e), 0);
			int f2 = EF(edges(e), 1);

			if (std::find(candidate_region.begin(), candidate_region.end(), f1) == candidate_region.end() &&
				std::find(candidate_region.begin(), candidate_region.end(), f2) == candidate_region.end())
			{
				if ((F_accessibility.at(f1) != NEITHER && F_accessibility.at(f2) != NEITHER && F_accessibility.at(f1) != F_accessibility.at(f2)) ||
					(F_accessibility.at(f1) == BOTH && F_accessibility.at(f2) == BOTH))
				{
					candidate_region.push_back(f1);
					candidate_region.push_back(f2);
				}
			}
		}
	}
}



// Find the contour of a obj
void get_contour(
	Eigen::Vector3d & view_vector,
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F, 
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & projected_points,
	Eigen::MatrixXi & contour_edges)
{
	std::vector<Eigen::VectorXd> projected_points_vec;
	std::vector<Eigen::VectorXd> original_points_vec;

	std::vector<Eigen::VectorXi> contour_edges_vec;

	// Find the edge information to construct a graph
	Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
	Eigen::MatrixXi FE;  // face -> edge: #F x 3
	Eigen::MatrixXi EF;  // edge -> face: #E x 2
	igl::edge_topology(V, F, EV, FE, EF);

	Eigen::MatrixXd F_N;
	igl::per_face_normals(V, F, F_N);

	std::vector<Eigen::Vector2i> contour_edges_with_old_idx;

	for (int e = 0; e < EF.rows(); e++)
	{
		int f1 = EF(e, 0);
		int f2 = EF(e, 1);

		Eigen::Vector3d n1 = F_N.row(f1);
		Eigen::Vector3d n2 = F_N.row(f2);
		
		if ((n1.dot(view_vector) * n2.dot(view_vector)) <= 0)
			contour_edges_with_old_idx.push_back(EV.row(e));
	}

	std::map<int, int> v_idx_map;

	// Project silhouette edges to a plane
	for (int e = 0; e < contour_edges_with_old_idx.size(); e++)
	{
		Eigen::Vector2i edge = contour_edges_with_old_idx.at(e);
		int v0_idx = edge(0); 
		int v1_idx = edge(1);

		int v0_new_idx;
		int v1_new_idx;
		
		if (v_idx_map.find(v0_idx) == v_idx_map.end())
		{
			v0_new_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v0_idx, v0_new_idx));

			Eigen::Vector3d v0 = V.row(v0_idx);
			original_points_vec.push_back(v0);

			Eigen::Vector3d v0_projected;
			project_point_along_dir(view_vector, v0, v0_projected);
			
			Eigen::Vector2d v0_projected_2d(v0_projected.x(), v0_projected.y());
			projected_points_vec.push_back(v0_projected_2d);
		}
		else
		{
			v0_new_idx = v_idx_map.at(v0_idx);
		}

		if (v_idx_map.find(v1_idx) == v_idx_map.end())
		{
			v1_new_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v1_idx, v1_new_idx));

			Eigen::Vector3d v1 = V.row(v1_idx);
			original_points_vec.push_back(v1);

			Eigen::Vector3d v1_projected;
			project_point_along_dir(view_vector, v1, v1_projected);

			Eigen::Vector2d v1_projected_2d(v1_projected.x(), v1_projected.y());
			projected_points_vec.push_back(v1_projected_2d);
		}
		else
		{
			v1_new_idx = v_idx_map.at(v1_idx);
		}

		Eigen::Vector2i edge_new_idx(v0_new_idx, v1_new_idx);
		contour_edges_vec.push_back(edge_new_idx);
	}

	convert_to_Eigen(projected_points_vec, projected_points);
	convert_to_Eigen(contour_edges_vec, contour_edges);

	Eigen::MatrixXd original_points;
	convert_to_Eigen(original_points_vec, original_points);

	//// Export silhouette edges
	//std::string outname = basedir + "/" + modelname + "_contour_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//export_line(outname, projected_points, contour_edges);	
	//
	//outname = basedir + "/" + modelname + "_contour_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + "_3d.obj";
	//export_line(outname, original_points, contour_edges);
}



void get_base_face(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname,
	int packed_level,
	int slice_idx,
	Eigen::MatrixXd & base_points,
	Eigen::MatrixXi & base_edges)
{

	std::vector<Eigen::VectorXd> original_points_vec;
	std::vector<Eigen::VectorXd> base_points_vec;
	std::vector<Eigen::VectorXi> base_edges_vec;

	// Find the edge information to construct a graph
	Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
	Eigen::MatrixXi FE;  // face -> edge: #F x 3
	Eigen::MatrixXi EF;  // edge -> face: #E x 2
	igl::edge_topology(V, F, EV, FE, EF);

	std::vector<Eigen::Vector2i> base_edges_with_old_idx;

	for (int e = 0; e < EV.rows(); e++)
	{
		int v1 = EV(e, 0);
		int v2 = EV(e, 1);

		if (abs(V(v1, 2) - V(v2, 2)) < 1e-3 && abs(V(v1, 2) - 0.0) < 1e-3)
			base_edges_with_old_idx.push_back(EV.row(e));
	}

	std::map<int, int> v_idx_map;

	// Project silhouette edges to a plane
	for (int e = 0; e < base_edges_with_old_idx.size(); e++)
	{
		Eigen::Vector2i edge = base_edges_with_old_idx.at(e);
		int v0_idx = edge(0);
		int v1_idx = edge(1);

		int v0_new_idx;
		int v1_new_idx;

		if (v_idx_map.find(v0_idx) == v_idx_map.end())
		{
			v0_new_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v0_idx, v0_new_idx));

			Eigen::Vector3d v0 = V.row(v0_idx);
			original_points_vec.push_back(v0);

			Eigen::Vector2d v0_2d(v0.x(), v0.y());
			base_points_vec.push_back(v0_2d);
		}
		else
		{
			v0_new_idx = v_idx_map.at(v0_idx);
		}

		if (v_idx_map.find(v1_idx) == v_idx_map.end())
		{
			v1_new_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v1_idx, v1_new_idx));

			Eigen::Vector3d v1 = V.row(v1_idx);
			original_points_vec.push_back(v1);

			Eigen::Vector2d v1_2d(v1.x(), v1.y());
			base_points_vec.push_back(v1_2d);
		}
		else
		{
			v1_new_idx = v_idx_map.at(v1_idx);
		}

		Eigen::Vector2i edge_new_idx(v0_new_idx, v1_new_idx);
		base_edges_vec.push_back(edge_new_idx);
	}

	convert_to_Eigen(base_points_vec, base_points);
	convert_to_Eigen(base_edges_vec, base_edges);

	//Eigen::MatrixXd original_points;
	//convert_to_Eigen(original_points_vec, original_points);

	//cleanup_edges(base_points_vec_m, base_points, base_edges);

	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << 0, 0;

	// Triangulate 2D contour
	Eigen::MatrixXd V_tri;
	Eigen::MatrixXi F_tri;
	igl::triangle::triangulate(base_points, base_edges, H, "", V_tri, F_tri);

	Eigen::MatrixXd V_tri_3d;
	V_tri_3d.resize(V_tri.rows(), 3);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		V_tri_3d(i, 0) = V_tri(i, 0);
		V_tri_3d(i, 1) = V_tri(i, 1);
		V_tri_3d(i, 2) = 0.0;
	}
	std::string outname = basedir + "/" + modelname + "_contour_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	igl::writeOBJ(outname, V_tri_3d, F_tri);


	// avoid non-manifold edges
	Eigen::VectorXi components_id;
	igl::facet_components(F_tri, components_id);
	int n_components = components_id.maxCoeff() + 1;
	if (n_components > 1)
	{
		// divide
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;

		component_Vs.clear();
		component_Vs.resize(n_components);

		component_Fs.clear();
		component_Fs.resize(n_components);

		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < components_id.size(); f++)
		{
			int c_idx = components_id(f);
			component_faces.at(c_idx).push_back(F_tri.row(f));
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces.at(c);

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector2d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector2d v0 = V_tri.row(old_v0_idx);
				Eigen::Vector2d v1 = V_tri.row(old_v1_idx);
				Eigen::Vector2d v2 = V_tri.row(old_v2_idx);

				int new_v0_idx, new_v1_idx, new_v2_idx;

				if (v_idx_map.find(old_v0_idx) == v_idx_map.end())
				{
					vertices.push_back(v0);
					new_v0_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v0_idx, new_v0_idx));
				}
				else
					new_v0_idx = v_idx_map.at(old_v0_idx);

				if (v_idx_map.find(old_v1_idx) == v_idx_map.end())
				{
					vertices.push_back(v1);
					new_v1_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}
				else
					new_v1_idx = v_idx_map.at(old_v1_idx);

				if (v_idx_map.find(old_v2_idx) == v_idx_map.end())
				{
					vertices.push_back(v2);
					new_v2_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}
				else
					new_v2_idx = v_idx_map.at(old_v2_idx);

				Eigen::Vector3i new_f(new_v0_idx, new_v1_idx, new_v2_idx);
				F_compo.row(f) = new_f;
			}

			V_compo.resize(vertices.size(), 2);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}

		int biggest_compo_idx = 0;
		for (int i = 1; i < component_Vs.size(); i++)
		{
			if (component_Fs.at(i).rows() > component_Fs.at(biggest_compo_idx).rows())
				biggest_compo_idx = i;
		}

		V_tri = component_Vs.at(biggest_compo_idx);
		F_tri = component_Fs.at(biggest_compo_idx);
	}



	// Get the clean boundary
	// eliminate intersection edges etc.
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(F_tri, boundary_loops);

	int max_v = 0;
	int boundary_idx = -1;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		if (max_v < boundary_loops.at(i).size())
		{
			max_v = boundary_loops.at(i).size();
			boundary_idx = i;
		}
	}

	std::map<int, int> v_idx_map2;
	std::vector<Eigen::VectorXd> silhouette_V_vec;
	std::vector<Eigen::VectorXi> silhouette_edges_vec;

	std::vector<int> boundaries = boundary_loops[boundary_idx];
	for (int i = 0; i < boundaries.size(); i++)
	{
		int v0_idx, v1_idx;
		int new_v0_idx, new_v1_idx;

		if (i == boundaries.size() - 1)
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(0);
		}
		else
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(i + 1);
		}

		if (v_idx_map2.find(v0_idx) == v_idx_map2.end())
		{
			new_v0_idx = v_idx_map2.size();
			v_idx_map2.insert(std::pair<int, int>(v0_idx, new_v0_idx));
			silhouette_V_vec.push_back(V_tri.row(v0_idx));
		}
		else
			new_v0_idx = v_idx_map2.at(v0_idx);

		if (v_idx_map2.find(v1_idx) == v_idx_map2.end())
		{
			new_v1_idx = v_idx_map.size();
			v_idx_map2.insert(std::pair<int, int>(v1_idx, new_v1_idx));
			silhouette_V_vec.push_back(V_tri.row(v1_idx));
		}
		else
			new_v1_idx = v_idx_map2.at(v1_idx);

		Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
		silhouette_edges_vec.push_back(silhouette_edge);
	}

	Eigen::MatrixXd Hole;
	Hole.resize(1, 2);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		if (std::find(boundaries.begin(), boundaries.end(), i) == boundaries.end())
		{
			Hole(0, 0) = V_tri(i, 0);
			Hole(0, 1) = V_tri(i, 1);
			//std::cout << i << ": " << Hole << std::endl;
			break;
		}
	}

	base_points.resize(0, 3);
	base_edges.resize(0, 3);

	Eigen::MatrixXd pre_silhouette_V;
	convert_to_Eigen(silhouette_V_vec, pre_silhouette_V);
	cleanup_edges(pre_silhouette_V, base_points, base_edges);

	//convert_to_Eigen(silhouette_V_vec, silhouette_V);
	//convert_to_Eigen(silhouette_edges_vec, silhouette_edges);

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		export_line(outname, base_points, base_edges);
	}

}





void project_to_plane(
	Eigen::Vector3d & view_vector,
	std::vector<Eigen::Vector3d> & smoothed_coordinates,
	std::vector<Eigen::Vector3d> & projected_coordinates,
	Eigen::MatrixXd & triangulated_waterline_V,
	Eigen::MatrixXi & triangulated_waterline_F,
	std::string basedir,
	std::string modelname,
	int pack_idx,
	int slice_idx)
{
	projected_coordinates.resize(smoothed_coordinates.size());

	for (int i = 0; i < smoothed_coordinates.size(); i++)
	{
		Eigen::Vector3d vertex = smoothed_coordinates.at(i);
		Eigen::Vector3d v_projected;
		project_point_along_dir(view_vector, vertex, v_projected);
		projected_coordinates.at(i) = v_projected;
	}

	Eigen::MatrixXd projected_points(projected_coordinates.size(), 2);
	Eigen::MatrixXi projected_edges(projected_coordinates.size(), 2);
	for (int i = 0; i < projected_coordinates.size(); i++)
	{
		projected_points(i, 0) = projected_coordinates.at(i).x();
		projected_points(i, 1) = projected_coordinates.at(i).y();
		
		Eigen::Vector2i edge;
		if (i == projected_coordinates.size() - 1)
			edge = Eigen::Vector2i(i, 0);
		else
			edge = Eigen::Vector2i(i, i + 1);
		projected_edges.row(i) = edge;
	}
	

	// Export silhouette edges
	{
		//std::string outname = basedir + "/" + modelname + "_contour_" + std::to_string(pack_idx) + "_" + std::to_string(slice_idx) + ".obj";
		//export_line(outname, projected_points, projected_edges);
	}

	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << 0, 0;

	// Triangulate 2D contour
	igl::triangle::triangulate(projected_points, projected_edges, H, "a0.5q", triangulated_waterline_V, triangulated_waterline_F);
	
	{
		//// export triangulation
		//Eigen::MatrixXd V_tri_3d;
		//V_tri_3d.resize(triangulated_waterline_V.rows(), 3);
		//for (int i = 0; i < triangulated_waterline_V.rows(); i++)
		//{
		//	V_tri_3d(i, 0) = triangulated_waterline_V(i, 0);
		//	V_tri_3d(i, 1) = triangulated_waterline_V(i, 1);
		//	V_tri_3d(i, 2) = 0.0;
		//}
		//std::string outname = basedir + "/" + modelname + "_contour_triangulate_" + std::to_string(pack_idx) + "_" + std::to_string(slice_idx) + ".obj";
		//igl::writeOBJ(outname, V_tri_3d, triangulated_waterline_F);
	}
}


// Clean up the edges
// - Collapase straight edges
// - Fix the small cut 
void cleanup_edges(
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXd & new_silhouette_V,
	Eigen::MatrixXi & new_silhouette_edges)
{
	// Collapse straight edges
	std::vector<Eigen::VectorXd> new_silhouette_V_vec;
	std::vector<Eigen::VectorXi> new_silhouette_edges_vec;

	new_silhouette_V_vec.push_back(silhouette_V.row(0));
	for (int i = 1; i < silhouette_V.rows() - 1; i++)
	{
		Eigen::VectorXd e1 = silhouette_V.row(i) - silhouette_V.row(i - 1);
		Eigen::VectorXd e2 = silhouette_V.row(i + 1) - silhouette_V.row(i);
		e1.normalize();
		e2.normalize();

		if (e1.dot(e2) < 0.9999)
		{
			new_silhouette_V_vec.push_back(silhouette_V.row(i));
		}
	}
	//for (int i = 0; i < new_silhouette_V_vec.size(); i++)
	//{
	//	int v0_idx = i, v1_idx = i + 1;
	//	if (i == new_silhouette_V_vec.size() - 1)
	//		v1_idx = 0;
	//	Eigen::Vector2i silhouette_edge(v0_idx, v1_idx);
	//	new_silhouette_edges_vec.push_back(silhouette_edge);
	//}

	// Eliminate small z-shape boundary
	int num_skip = -1;
	bool skip_one = false;
	std::vector<Eigen::VectorXd> new_silhouette_V_vec2;
	while (num_skip != 0)
	{
		skip_one = false;
		num_skip = 0;
		new_silhouette_V_vec2.clear();

		for (int i = 0; i < new_silhouette_V_vec.size(); i++)
		{
			int v0_idx = i - 1, v1_idx = i, v2_idx = i + 1;
			if (i == 0)
				v0_idx = new_silhouette_V_vec.size() - 1;
			if (i == new_silhouette_V_vec.size() - 1)
				v2_idx = 0;

			Eigen::VectorXd v0, v1, v2;
			v0 = new_silhouette_V_vec.at(v0_idx);
			v1 = new_silhouette_V_vec.at(v1_idx);
			v2 = new_silhouette_V_vec.at(v2_idx);

			Eigen::VectorXd e1 = v1 - v0;
			Eigen::VectorXd e2 = v2 - v1;
			e1.normalize();
			e2.normalize();

			if (e1.dot(e2) < -0.8)
			{
				if (skip_one)
				{
					new_silhouette_V_vec2.push_back(v1);
					skip_one = false;
				}
				else
				{
					skip_one = true;
					num_skip++;
				}
			}
			else
			{
				new_silhouette_V_vec2.push_back(v1);
				skip_one = false;
			}
		}
		new_silhouette_V_vec = new_silhouette_V_vec2;
	}

	for (int i = 0; i < new_silhouette_V_vec2.size(); i++)
	{
		int v0_idx = i, v1_idx = i + 1;
		if (i == new_silhouette_V_vec2.size() - 1)
			v1_idx = 0;
		Eigen::Vector2i silhouette_edge(v0_idx, v1_idx);
		new_silhouette_edges_vec.push_back(silhouette_edge);
	}

	convert_to_Eigen(new_silhouette_V_vec2, new_silhouette_V);
	convert_to_Eigen(new_silhouette_edges_vec, new_silhouette_edges);
}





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
	Eigen::MatrixXi & stock_F)
{

	// Get the contour
	// and project to z-plane
	// could have intersections
	//Eigen::MatrixXd projected_points;
	//Eigen::MatrixXi contour_edges;
	//get_contour(view_vector, V, F, basedir, modelname, packed_level, slice_idx, projected_points, contour_edges);


	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << 0, 0;

	// Triangulate 2D contour
	Eigen::MatrixXd V_tri;
	Eigen::MatrixXi F_tri;
	//igl::triangle::triangulate(projected_points, contour_edges, H, "a0.5q", V_tri, F_tri);
	igl::triangle::triangulate(waterline_V, waterline_edges, H, "a0.5q", V_tri, F_tri);

	Eigen::MatrixXd V_tri_3d;
	V_tri_3d.resize(V_tri.rows(), 3);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		V_tri_3d(i, 0) = V_tri(i, 0);
		V_tri_3d(i, 1) = V_tri(i, 1);
		V_tri_3d(i, 2) = 0.0;
	}
	std::string outname = basedir + "/" + modelname + "_contour_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//igl::writeOBJ(outname, V_tri_3d, F_tri);


	// avoid non-manifold edges
	Eigen::VectorXi components_id;
	igl::facet_components(F_tri, components_id);
	int n_components = components_id.maxCoeff() + 1;
	if (n_components > 1)
	{
		// divide
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;

		component_Vs.clear();
		component_Vs.resize(n_components);

		component_Fs.clear();
		component_Fs.resize(n_components);

		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < components_id.size(); f++)
		{
			int c_idx = components_id(f);
			component_faces.at(c_idx).push_back(F_tri.row(f));
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces.at(c);

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector2d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector2d v0 = V_tri.row(old_v0_idx);
				Eigen::Vector2d v1 = V_tri.row(old_v1_idx);
				Eigen::Vector2d v2 = V_tri.row(old_v2_idx);

				int new_v0_idx, new_v1_idx, new_v2_idx;

				if (v_idx_map.find(old_v0_idx) == v_idx_map.end())
				{
					vertices.push_back(v0);
					new_v0_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v0_idx, new_v0_idx));
				}
				else
					new_v0_idx = v_idx_map.at(old_v0_idx);

				if (v_idx_map.find(old_v1_idx) == v_idx_map.end())
				{
					vertices.push_back(v1);
					new_v1_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}
				else
					new_v1_idx = v_idx_map.at(old_v1_idx);

				if (v_idx_map.find(old_v2_idx) == v_idx_map.end())
				{
					vertices.push_back(v2);
					new_v2_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}
				else
					new_v2_idx = v_idx_map.at(old_v2_idx);

				Eigen::Vector3i new_f(new_v0_idx, new_v1_idx, new_v2_idx);
				F_compo.row(f) = new_f;
			}

			V_compo.resize(vertices.size(), 2);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}


		for (int i = 0; i < component_Vs.size(); i++)
		{
			Eigen::MatrixXd component_v = component_Vs.at(i);
			Eigen::MatrixXd V_tri_3d;
			V_tri_3d.resize(component_v.rows(), 3);
			for (int i = 0; i < component_v.rows(); i++)
			{
				V_tri_3d(i, 0) = component_v(i, 0);
				V_tri_3d(i, 1) = component_v(i, 1);
				V_tri_3d(i, 2) = 0.0;
			}

			bool is_valid = igl::is_edge_manifold(component_Fs.at(i));
			if (is_valid)
			{
				std::string outname = basedir + "/" + modelname + "_component_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + "_" + std::to_string(i) + ".obj";
				//igl::writeOBJ(outname, V_tri_3d, component_Fs.at(i));
			}
		}

		int biggest_compo_idx = 0;
		if (slice_idx == 6)
		{
			biggest_compo_idx = 1;
		}
		else
		{
			for (int i = 1; i < component_Vs.size(); i++)
			{
				if (component_Fs.at(i).rows() > component_Fs.at(biggest_compo_idx).rows())
					biggest_compo_idx = i;
			}
		}

		V_tri = component_Vs.at(biggest_compo_idx);
		F_tri = component_Fs.at(biggest_compo_idx);
	}


	// Get the clean boundary
	// eliminate intersection edges etc.
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(F_tri, boundary_loops);
	
	int max_v = 0;
	int boundary_idx = -1;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		if (max_v < boundary_loops.at(i).size())
		{
			max_v = boundary_loops.at(i).size();
			boundary_idx = i;
		}
	}
	
	std::map<int, int> v_idx_map;
	std::vector<Eigen::VectorXd> silhouette_V_vec;
	std::vector<Eigen::VectorXi> silhouette_edges_vec;
	
	std::vector<int> boundaries = boundary_loops[boundary_idx];
	for (int i = 0; i < boundaries.size(); i++)
	{
		int v0_idx, v1_idx;
		int new_v0_idx, new_v1_idx;
	
		if (i == boundaries.size() - 1)
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(0);
		}
		else
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(i + 1);
		}
	
		if (v_idx_map.find(v0_idx) == v_idx_map.end())
		{
			new_v0_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
			silhouette_V_vec.push_back(V_tri.row(v0_idx));
		}
		else
			new_v0_idx = v_idx_map.at(v0_idx);
	
		if (v_idx_map.find(v1_idx) == v_idx_map.end())
		{
			new_v1_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
			silhouette_V_vec.push_back(V_tri.row(v1_idx));
		}
		else
			new_v1_idx = v_idx_map.at(v1_idx);
	
		Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
		silhouette_edges_vec.push_back(silhouette_edge);
	}
	
	Hole.resize(1, 2);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		if (std::find(boundaries.begin(), boundaries.end(), i) == boundaries.end())
		{
			Hole(0, 0) = V_tri(i, 0);
			Hole(0, 1) = V_tri(i, 1);
			//std::cout << i << ": " << Hole << std::endl;
			break;
		}
	}
	
	
	Eigen::MatrixXd pre_silhouette_V;
	convert_to_Eigen(silhouette_V_vec, pre_silhouette_V);
	cleanup_edges(pre_silhouette_V, silhouette_V, silhouette_edges);

	//convert_to_Eigen(silhouette_V_vec, silhouette_V);
	//convert_to_Eigen(silhouette_edges_vec, silhouette_edges);
	
	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		export_line(outname, silhouette_V, silhouette_edges);
	}
}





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
	Eigen::MatrixXi & silhouette_edges)
{
	// Get the contour
	// and project to z-plane
	// could have intersections
	Eigen::MatrixXd projected_points;
	Eigen::MatrixXi contour_edges;
	get_contour(view_vector, V, F, basedir, modelname, packed_level, slice_idx, projected_points, contour_edges);


	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << 0, 0;

	// Triangulate 2D contour
	Eigen::MatrixXd V_tri;
	Eigen::MatrixXi F_tri;
	igl::triangle::triangulate(projected_points, contour_edges, H, "a0.5q", V_tri, F_tri);

	//Eigen::MatrixXd V_tri_3d;
	//V_tri_3d.resize(V_tri.rows(), 3);
	//for (int i = 0; i < V_tri.rows(); i++)
	//{
	//	V_tri_3d(i, 0) = V_tri(i, 0);
	//	V_tri_3d(i, 1) = V_tri(i, 1);
	//	V_tri_3d(i, 2) = 0.0;
	//}
	//std::string outname = basedir + "/" + modelname + "_contour_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//igl::writeOBJ(outname, V_tri_3d, F_tri);


	// avoid non-manifold edges
	Eigen::VectorXi components_id;
	igl::facet_components(F_tri, components_id);
	int n_components = components_id.maxCoeff() + 1;
	if (n_components > 1)
	{
		// divide
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;

		component_Vs.clear();
		component_Vs.resize(n_components);

		component_Fs.clear();
		component_Fs.resize(n_components);

		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < components_id.size(); f++)
		{
			int c_idx = components_id(f);
			component_faces.at(c_idx).push_back(F_tri.row(f));
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces.at(c);

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector2d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector2d v0 = V_tri.row(old_v0_idx);
				Eigen::Vector2d v1 = V_tri.row(old_v1_idx);
				Eigen::Vector2d v2 = V_tri.row(old_v2_idx);

				int new_v0_idx, new_v1_idx, new_v2_idx;

				if (v_idx_map.find(old_v0_idx) == v_idx_map.end())
				{
					vertices.push_back(v0);
					new_v0_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v0_idx, new_v0_idx));
				}
				else
					new_v0_idx = v_idx_map.at(old_v0_idx);

				if (v_idx_map.find(old_v1_idx) == v_idx_map.end())
				{
					vertices.push_back(v1);
					new_v1_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}
				else
					new_v1_idx = v_idx_map.at(old_v1_idx);

				if (v_idx_map.find(old_v2_idx) == v_idx_map.end())
				{
					vertices.push_back(v2);
					new_v2_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}
				else
					new_v2_idx = v_idx_map.at(old_v2_idx);

				Eigen::Vector3i new_f(new_v0_idx, new_v1_idx, new_v2_idx);
				F_compo.row(f) = new_f;
			}

			V_compo.resize(vertices.size(), 2);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}

		int biggest_compo_idx = 0;
		for (int i = 1; i < component_Vs.size(); i++)
		{
			if (component_Fs.at(i).rows() > component_Fs.at(biggest_compo_idx).rows())
				biggest_compo_idx = i;
		}

		V_tri = component_Vs.at(biggest_compo_idx);
		F_tri = component_Fs.at(biggest_compo_idx);
	}



	// Get the clean boundary
	// eliminate intersection edges etc.
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(F_tri, boundary_loops);

	int max_v = 0;
	int boundary_idx = -1;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		if (max_v < boundary_loops.at(i).size())
		{
			max_v = boundary_loops.at(i).size();
			boundary_idx = i;
		}
	}

	std::map<int, int> v_idx_map;
	std::vector<Eigen::VectorXd> silhouette_V_vec;
	std::vector<Eigen::VectorXi> silhouette_edges_vec;

	std::vector<int> boundaries = boundary_loops[boundary_idx];
	for (int i = 0; i < boundaries.size(); i++)
	{
		int v0_idx, v1_idx;
		int new_v0_idx, new_v1_idx;

		if (i == boundaries.size() - 1)
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(0);
		}
		else
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(i + 1);
		}

		if (v_idx_map.find(v0_idx) == v_idx_map.end())
		{
			new_v0_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
			silhouette_V_vec.push_back(V_tri.row(v0_idx));
		}
		else
			new_v0_idx = v_idx_map.at(v0_idx);

		if (v_idx_map.find(v1_idx) == v_idx_map.end())
		{
			new_v1_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
			silhouette_V_vec.push_back(V_tri.row(v1_idx));
		}
		else
			new_v1_idx = v_idx_map.at(v1_idx);

		Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
		silhouette_edges_vec.push_back(silhouette_edge);
	}

	Hole.resize(1, 2);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		if (std::find(boundaries.begin(), boundaries.end(), i) == boundaries.end())
		{
			Hole(0, 0) = V_tri(i, 0);
			Hole(0, 1) = V_tri(i, 1);
			//std::cout << i << ": " << Hole << std::endl;
			break;
		}
	}


	Eigen::MatrixXd pre_silhouette_V;
	convert_to_Eigen(silhouette_V_vec, pre_silhouette_V);
	cleanup_edges(pre_silhouette_V, silhouette_V, silhouette_edges);

	//convert_to_Eigen(silhouette_V_vec, silhouette_V);
	//convert_to_Eigen(silhouette_edges_vec, silhouette_edges);

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		export_line(outname, silhouette_V, silhouette_edges);
	}
}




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
	Eigen::MatrixXi & expand_silhouette_edges)
{
	std::vector<Eigen::VectorXd> expand_silhouette;

	//std::string outname = basedir + "/" + modelname + "_silhouette_expand_directions_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//FILE *f = fopen(outname.c_str(), "w");

	for (int i = 0; i < silhouette_V.rows(); i++)
	{
		Eigen::VectorXd v_0, v_1, v_2;
		
		if (i == 0)
			v_0 = silhouette_V.row(silhouette_V.rows() - 1);
		else
			v_0 = silhouette_V.row(i - 1);

		v_1 = silhouette_V.row(i);

		if (i == silhouette_V.rows() - 1)
			v_2 = silhouette_V.row(0);
		else
			v_2 = silhouette_V.row(i + 1);

		Eigen::Vector3d pole(0, 0, 1.0);
		Eigen::Vector3d e0(v_1.x() - v_0.x(), v_1.y() - v_0.y(), 0.0);
		Eigen::Vector3d e1(v_2.x() - v_1.x(), v_2.y() - v_1.y(), 0.0);
		double len1 = e0.norm();
		double len2 = e1.norm();
		double w1 = len1 / (len1 + len2);
		double w2 = len2 / (len1 + len2);

		e0.normalize();
		e1.normalize();
		Eigen::Vector3d n1 = e0.cross(pole);
		Eigen::Vector3d n2 = e1.cross(pole);

		Eigen::Vector3d n_3d = w1 * n1 + w2 * n2;
		Eigen::VectorXd n_2d;
		n_2d.resize(2);
		n_2d(0) = n_3d.x();
		n_2d(1) = n_3d.y();

		//std::cout << n_3d << std::endl;
		
		Eigen::VectorXd new_v;
		new_v = silhouette_V.row(i).transpose() + n_2d * distance;
		expand_silhouette.push_back(new_v);
		//std::cout << new_v << std::endl;
		
		//fprintf(f, "v %f %f %f\n", silhouette_V.row(i).x(), silhouette_V.row(i).y(), 0.0);
		//fprintf(f, "v %f %f %f\n", new_v.x(), new_v.y(), 0.0);
		//fprintf(f, "l %d %d\n", i * 2 + 1, i * 2 + 2);
	}

	//fclose(f);

	convert_to_Eigen(expand_silhouette, expand_silhouette_V);

	//std::string outname = basedir + "/" + modelname + "_silhouette_expand_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//export_line(outname, silhouette_V, silhouette_edges);
	//export_line(outname, expand_silhouette_V, silhouette_edges);

	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << -distance * 2.0, -distance * 2.0;

	// 2D
	Eigen::MatrixXd V_tri;
	Eigen::MatrixXi F_tri;
	igl::triangle::triangulate(expand_silhouette_V, silhouette_edges, H, "qY", V_tri, F_tri);
	

	if (print_debug_info)
	{
		Eigen::MatrixXd V_tri_3d;
		V_tri_3d.resize(V_tri.rows(), 3);
		for (int i = 0; i < V_tri.rows(); i++)
		{
			V_tri_3d(i, 0) = V_tri(i, 0);
			V_tri_3d(i, 1) = V_tri(i, 1);
			V_tri_3d(i, 2) = 0.0;
		}
		std::string outname = basedir + "/" + modelname + "_silhouette_expand_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		//igl::writeOBJ(outname, V_tri_3d, F_tri);
	}



	// avoid non-manifold edges
	Eigen::VectorXi components_id;
	igl::facet_components(F_tri, components_id);
	int n_components = components_id.maxCoeff() + 1;
	if (n_components > 1)
	{
		// divide
		std::vector<Eigen::MatrixXd> component_Vs;
		std::vector<Eigen::MatrixXi> component_Fs;

		component_Vs.clear();
		component_Vs.resize(n_components);

		component_Fs.clear();
		component_Fs.resize(n_components);

		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < components_id.size(); f++)
		{
			int c_idx = components_id(f);
			component_faces.at(c_idx).push_back(F_tri.row(f));
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces.at(c);

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector2d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector2d v0 = V_tri.row(old_v0_idx);
				Eigen::Vector2d v1 = V_tri.row(old_v1_idx);
				Eigen::Vector2d v2 = V_tri.row(old_v2_idx);

				int new_v0_idx, new_v1_idx, new_v2_idx;

				if (v_idx_map.find(old_v0_idx) == v_idx_map.end())
				{
					vertices.push_back(v0);
					new_v0_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v0_idx, new_v0_idx));
				}
				else
					new_v0_idx = v_idx_map.at(old_v0_idx);

				if (v_idx_map.find(old_v1_idx) == v_idx_map.end())
				{
					vertices.push_back(v1);
					new_v1_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}
				else
					new_v1_idx = v_idx_map.at(old_v1_idx);

				if (v_idx_map.find(old_v2_idx) == v_idx_map.end())
				{
					vertices.push_back(v2);
					new_v2_idx = vertices.size() - 1;
					v_idx_map.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}
				else
					new_v2_idx = v_idx_map.at(old_v2_idx);

				Eigen::Vector3i new_f(new_v0_idx, new_v1_idx, new_v2_idx);
				F_compo.row(f) = new_f;
			}

			V_compo.resize(vertices.size(), 2);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}

		int biggest_compo_idx = 0;
		for (int i = 1; i < component_Vs.size(); i++)
		{
			if (component_Fs.at(i).rows() > component_Fs.at(biggest_compo_idx).rows())
				biggest_compo_idx = i;
		}

		V_tri = component_Vs.at(biggest_compo_idx);
		F_tri = component_Fs.at(biggest_compo_idx);
	}


	// Get the clean boundary
	// eliminate intersection edges etc.
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(F_tri, boundary_loops);

	int max_v = 0;
	int boundary_idx = -1;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		if (max_v < boundary_loops.at(i).size())
		{
			max_v = boundary_loops.at(i).size();
			boundary_idx = i;
		}
	}
	

	std::map<int, int> v_idx_map;
	std::vector<Eigen::VectorXd> silhouette_V_vec;
	std::vector<Eigen::VectorXi> silhouette_edges_vec;

	std::vector<int> boundaries = boundary_loops.at(boundary_idx);
	for (int i = 0; i < boundaries.size(); i++)
	{
		int v0_idx, v1_idx;
		int new_v0_idx, new_v1_idx;

		if (i == boundaries.size() - 1)
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(0);
		}
		else
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(i + 1);
		}

		if (v_idx_map.find(v0_idx) == v_idx_map.end())
		{
			new_v0_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
			silhouette_V_vec.push_back(V_tri.row(v0_idx));
		}
		else
			new_v0_idx = v_idx_map.at(v0_idx);

		if (v_idx_map.find(v1_idx) == v_idx_map.end())
		{
			new_v1_idx = v_idx_map.size();
			v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
			silhouette_V_vec.push_back(V_tri.row(v1_idx));
		}
		else
			new_v1_idx = v_idx_map.at(v1_idx);

		Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
		silhouette_edges_vec.push_back(silhouette_edge);
	}
	
	Eigen::MatrixXd pre_expand_silhouette_V;
	convert_to_Eigen(silhouette_V_vec, pre_expand_silhouette_V);
	cleanup_edges(pre_expand_silhouette_V, expand_silhouette_V, expand_silhouette_edges);
	
	//convert_to_Eigen(silhouette_V_vec, expand_silhouette_V);
	//convert_to_Eigen(silhouette_edges_vec, expand_silhouette_edges);
	

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_expand_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		export_line(outname, expand_silhouette_V, expand_silhouette_edges);
	}
}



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
	Eigen::MatrixXi & expand_silhouette_F_3d)
{
	Eigen::MatrixXd H;
	H.resize(1, 2);
	H << -distance * 2.0, -distance * 2.0;

	//std::string outname = basedir + "/" + modelname + "_silhouette_expand_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//export_line(outname, expand_silhouette_V, expand_silhouette_edges);

	// 2D - clean expanded silhouette boundary
	Eigen::MatrixXd V_tri;
	Eigen::MatrixXi F_tri;
	igl::triangle::triangulate(expand_silhouette_V, expand_silhouette_edges, H, "qY", V_tri, F_tri);

	//if (print_debug_info)
	//{
	//	Eigen::MatrixXd V_tri_3d;
	//	V_tri_3d.resize(V_tri.rows(), 3);
	//	for (int i = 0; i < V_tri.rows(); i++)
	//	{
	//		V_tri_3d(i, 0) = V_tri(i, 0);
	//		V_tri_3d(i, 1) = V_tri(i, 1);
	//		V_tri_3d(i, 2) = 0.0;
	//	}
	//	std::string outname = basedir + "/" + modelname + "_silhouette_expand_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//	igl::writeOBJ(outname, V_tri_3d, F_tri);
	//}

	// Get boundary
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(F_tri, boundary_loops);

	int max_v = 0;
	int boundary_idx = -1;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		if (max_v < boundary_loops.at(i).size())
		{
			max_v = boundary_loops.at(i).size();
			boundary_idx = i;
		}
	}
	
	std::map<int, int> v_idx_map;
	std::vector<Eigen::VectorXd> silhouette_V_vec;
	std::vector<Eigen::VectorXi> silhouette_edges_vec;
	
	std::vector<int> boundaries = boundary_loops[boundary_idx];
	//for (int i = 0; i < boundaries.size(); i++)
	//{
	//	int v0_idx, v1_idx;
	//	int new_v0_idx, new_v1_idx;
	//
	//	if (i == boundaries.size() - 1)
	//	{
	//		v0_idx = boundaries.at(i);
	//		v1_idx = boundaries.at(0);
	//	}
	//	else
	//	{
	//		v0_idx = boundaries.at(i);
	//		v1_idx = boundaries.at(i + 1);
	//	}
	//
	//	if (v_idx_map.find(v0_idx) == v_idx_map.end())
	//	{
	//		new_v0_idx = v_idx_map.size();
	//		v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
	//		silhouette_V_vec.push_back(V_tri.row(v0_idx));
	//	}
	//	else
	//		new_v0_idx = v_idx_map.at(v0_idx);
	//
	//	if (v_idx_map.find(v1_idx) == v_idx_map.end())
	//	{
	//		new_v1_idx = v_idx_map.size();
	//		v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
	//		silhouette_V_vec.push_back(V_tri.row(v1_idx));
	//	}
	//	else
	//		new_v1_idx = v_idx_map.at(v1_idx);
	//
	//	Eigen::Vector2i silhouette_edge(new_v0_idx, new_v1_idx);
	//	silhouette_edges_vec.push_back(silhouette_edge);
	//}
	//
	//convert_to_Eigen(silhouette_V_vec, expand_silhouette_V);
	//convert_to_Eigen(silhouette_edges_vec, expand_silhouette_edges);
	//
	//std::string outname = basedir + "/" + modelname + "_silhouette_expand_clean_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//export_line(outname, expand_silhouette_V, expand_silhouette_edges);

	// Make it 3D
	int n_v = V_tri.rows();
	expand_silhouette_V_3d.resize(n_v * 2, 3);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		expand_silhouette_V_3d(i, 0) = V_tri(i, 0);
		expand_silhouette_V_3d(i, 1) = V_tri(i, 1);
		expand_silhouette_V_3d(i, 2) = 0 - 10.0;
		expand_silhouette_V_3d(i + n_v, 0) = V_tri(i, 0);
		expand_silhouette_V_3d(i + n_v, 1) = V_tri(i, 1);
		expand_silhouette_V_3d(i + n_v, 2) = thickness + 10.0;
	}

	int n_boundary_edge = boundaries.size();
	int n_faces = F_tri.rows();
	expand_silhouette_F_3d.resize(n_faces * 2 + n_boundary_edge * 2, 3);
	for (int i = 0; i < F_tri.rows(); i++)
	{
		expand_silhouette_F_3d(i, 0) = F_tri(i, 0);
		expand_silhouette_F_3d(i, 1) = F_tri(i, 2);
		expand_silhouette_F_3d(i, 2) = F_tri(i, 1);

		expand_silhouette_F_3d(i + n_faces, 0) = F_tri(i, 0) + n_v;
		expand_silhouette_F_3d(i + n_faces, 1) = F_tri(i, 1) + n_v;
		expand_silhouette_F_3d(i + n_faces, 2) = F_tri(i, 2) + n_v;
	}

	for (int i = 0; i < boundaries.size(); i++)
	{
		int v0_idx, v1_idx;
		if (i == boundaries.size() - 1)
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(0);
		}
		else
		{
			v0_idx = boundaries.at(i);
			v1_idx = boundaries.at(i + 1);
		}

		int v2_idx = v0_idx + n_v;
		int v3_idx = v1_idx + n_v;

		Eigen::VectorXi tri1; tri1.resize(3);
		tri1 << v0_idx, v1_idx, v3_idx;
		Eigen::VectorXi tri2; tri2.resize(3);
		tri2 << v0_idx, v3_idx, v2_idx;

		expand_silhouette_F_3d.row(n_faces * 2 + i) = tri1.transpose();
		expand_silhouette_F_3d.row(n_faces * 2 + n_boundary_edge + i) = tri2.transpose();
	}

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_expand_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + "_3d.obj";
		igl::writeOBJ(outname, expand_silhouette_V_3d, expand_silhouette_F_3d);
	}
}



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
	Eigen::MatrixXi & expand_silhouette_F_3d)
{

	Eigen::MatrixXd new_silhouette_V;
	Eigen::MatrixXi new_silhouette_edge;
	//cleanup_edges(silhouette_V, new_silhouette_V, new_silhouette_edge);

	// Expand the silhouette 2d
	Eigen::MatrixXd expand_silhouette_V;
	Eigen::MatrixXi expand_silhouette_edges;
	//expand_silhouette(distance, basedir, modelname, packed_level, slice_idx, new_silhouette_V, new_silhouette_edge, expand_silhouette_V, expand_silhouette_edges);
	expand_silhouette(distance, basedir, modelname, packed_level, slice_idx, silhouette_V, silhouette_edges, expand_silhouette_V, expand_silhouette_edges);

	// Construct expand silhouette 3d geometry
	get_expand_silhouette_geometry(distance, thickness, basedir, modelname, packed_level, slice_idx, expand_silhouette_V, expand_silhouette_edges, expand_silhouette_V_3d, expand_silhouette_F_3d);

	// Get the hole
	igl::copyleft::cgal::mesh_boolean(stock_V, stock_F, expand_silhouette_V_3d, expand_silhouette_F_3d, igl::MESH_BOOLEAN_TYPE_MINUS, silhouette_hole_V, silhouette_hole_F);
	
	std::string outname = basedir + "/" + modelname + "_silhouette_expand_hole_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	igl::writeOBJ(outname, silhouette_hole_V, silhouette_hole_F);
}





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
	Eigen::MatrixXi & F_tri)
{
	
	double avg_length = igl::avg_edge_length(V, F);

	Eigen::VectorXd bb_min = silhouette_V.colwise().minCoeff();
	Eigen::VectorXd bb_max = silhouette_V.colwise().maxCoeff();

	Eigen::Vector2d out_bb_min(bb_min.x() - support_surface_margin, bb_min.y() - support_surface_margin);
	Eigen::Vector2d out_bb_max(bb_max.x() + support_surface_margin, bb_max.y() + support_surface_margin);
	
	std::vector<Eigen::Vector2d> outter_boundary_vs;
	std::vector<unsigned int> outter_boundary_edges;
	generate_bounding_rectangle(avg_length, out_bb_min, out_bb_max, outter_boundary_vs, outter_boundary_edges);


	Eigen::MatrixXd boundary_V;
	Eigen::MatrixXi boundary_edges;

	boundary_V.resize(silhouette_V.rows() + outter_boundary_vs.size(), 2);
	boundary_edges.resize(silhouette_edges.rows() + outter_boundary_vs.size(), 2);
	
	for (int r = 0; r < silhouette_V.rows(); r++)
	{
		boundary_V.row(r) = silhouette_V.row(r);
	}	
	//boundary_V.row(silhouette_V.rows()) = Eigen::Vector2d(bb_min.x() - support_surface_margin, bb_min.y() - support_surface_margin);
	//boundary_V.row(silhouette_V.rows() + 1) = Eigen::Vector2d(bb_max.x() + support_surface_margin, bb_min.y() - support_surface_margin);
	//boundary_V.row(silhouette_V.rows() + 2) = Eigen::Vector2d(bb_max.x() + support_surface_margin, bb_max.y() + support_surface_margin);
	//boundary_V.row(silhouette_V.rows() + 3) = Eigen::Vector2d(bb_min.x() - support_surface_margin, bb_max.y() + support_surface_margin);

	for (int r = 0; r < outter_boundary_vs.size(); r++)
	{
		boundary_V.row(r + silhouette_V.rows()) = outter_boundary_vs.at(r);
	}
	

	for (int r = 0; r < silhouette_edges.rows(); r++)
	{
		boundary_edges.row(r) = silhouette_edges.row(r);
	}
	//boundary_edges.row(silhouette_edges.rows()) = Eigen::Vector2i(boundary_V.rows() - 4, boundary_V.rows() - 3);
	//boundary_edges.row(silhouette_edges.rows() + 1) = Eigen::Vector2i(boundary_V.rows() - 3, boundary_V.rows() - 2);
	//boundary_edges.row(silhouette_edges.rows() + 2) = Eigen::Vector2i(boundary_V.rows() - 2, boundary_V.rows() - 1);
	//boundary_edges.row(silhouette_edges.rows() + 3) = Eigen::Vector2i(boundary_V.rows() - 1, boundary_V.rows() - 4);

	for (int r = 0; r < outter_boundary_edges.size() / 2; r++)
	{		
		Eigen::Vector2i a_edge(outter_boundary_edges.at(r * 2) + silhouette_V.rows(), outter_boundary_edges.at(r * 2 + 1) + silhouette_V.rows());
		boundary_edges.row(r + silhouette_edges.rows()) = a_edge;
	}

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_silhouette_outter_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		//export_line(outname, boundary_V, boundary_edges);
	}


	// Triangulate the silhouette
	igl::triangle::triangulate(boundary_V, boundary_edges, Hole, "a1.5qY", V_tri, F_tri);

	Eigen::MatrixXd V_tri_3d;
	V_tri_3d.resize(V_tri.rows(), 3);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		V_tri_3d(i, 0) = V_tri(i, 0);
		V_tri_3d(i, 1) = V_tri(i, 1);
		V_tri_3d(i, 2) = 0.0;
	}

	std::string outname = basedir + "/" + modelname + "_silhouette_outter_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + "_triangulate.obj";
	igl::writeOBJ(outname, V_tri_3d, F_tri);
}




void generate_bounding_rectangle(
	double avg_length,
	Eigen::Vector2d & bb_min,
	Eigen::Vector2d & bb_max,
	std::vector<Eigen::Vector2d> & boundingVerts,
	std::vector<unsigned int> & boundingIndices)
{
	int num_vert1 = (int) (bb_max.x() - bb_min.x()) / avg_length;
	int num_vert2 = (int) (bb_max.y() - bb_min.y()) / avg_length;

	boundingVerts.emplace_back(bb_min.x(), bb_max.y());
	boundingVerts.emplace_back(bb_max.x(), bb_max.y());
	boundingVerts.emplace_back(bb_max.x(), bb_min.y());
	boundingVerts.emplace_back(bb_min.x(), bb_min.y());

	for (int i = 0; i < 4; ++i)
	{
		int sideMinVid = i;
		int sideMaxVid = (i + 1) % 4;

		Eigen::Vector2d sideMinCoord = boundingVerts.at(sideMinVid);
		Eigen::Vector2d sideMaxCoord = boundingVerts.at(sideMaxVid);

		int num_vert = i % 2 == 0 ? num_vert1 : num_vert2;

		double stepSize[2] = {
			(sideMaxCoord.x() - sideMinCoord.x()) / (num_vert - 1),
			(sideMaxCoord.y() - sideMinCoord.y()) / (num_vert - 1),
		};

		// Corners have already been added
		int firstVertId = boundingVerts.size();
		for (int v = 1; v < num_vert - 1; ++v)
			boundingVerts.emplace_back(sideMinCoord.x() + stepSize[0] * v,
			                        	sideMinCoord.y() + stepSize[1] * v);

		for (int v = 0; v < num_vert - 1; ++v)
		{
			int begVid;
			int endVid;

			// Reusing corner vertices
			if (v == 0)
			{
				begVid = sideMinVid;
				endVid = firstVertId + v;
			}
			else
			{
				begVid = firstVertId + v - 1;
				endVid = v == (num_vert - 2) ? sideMaxVid : (begVid + 1);
			}

			boundingIndices.push_back(begVid);
			boundingIndices.push_back(endVid);
		}
	}
}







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
	Eigen::MatrixXd & new_V)
{
	Eigen::MatrixXd V_tri_3d;
	V_tri_3d.resize(V_tri.rows(), 3);
	for (int i = 0; i < V_tri.rows(); i++)
	{
		V_tri_3d(i, 0) = V_tri(i, 0);
		V_tri_3d(i, 1) = V_tri(i, 1);
		V_tri_3d(i, 2) = 0.0;
	}
	
	//if (print_debug_info)
	//{
	//	std::string outname = basedir + "/" + modelname + "_silhouette_outter_triangulate_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//	igl::writeOBJ(outname, V_tri_3d, F_tri);
	//}
	//// Find the z coordinate
	//// Ray casting
	//// Collect ray origin
	//double offset = -0.1;
	//offset = -1;
	//Eigen::Vector3d ray_dir(0.0, 0.0, 1.0);
	//
	//Eigen::MatrixXd ray_origins;
	//ray_origins.resize(silhouette_V.rows(), 3);
	//for (int i = 0; i < silhouette_V.rows(); i++)
	//{
	//	ray_origins(i, 0) = silhouette_V(i, 0);
	//	ray_origins(i, 1) = silhouette_V(i, 1);
	//	ray_origins(i, 2) = offset;
	//}
	//
	//std::vector<double> distances;
	//ray_intersect_mesh_dis_embree(ray_origins, ray_dir, V_slice, F_slice, distances);
	//
	//Eigen::MatrixXd z_coords;
	//z_coords.resize(distances.size(), 1);
	//for (int i = 0; i < distances.size(); i++)
	//{
	//	if (distances.at(i) == 0)
	//	{
	//		std::cout << "Warning! Point doesn't intersect with mesh! " << std::to_string(i) << std::endl;
	//		z_coords(i) = 0.0;
	//	}
	//	else
	//		//z_coords(i) = distances.at(i) - 0.1;
	//		z_coords(i) = distances.at(i) - 1.0;
	//}
	//
	//Eigen::MatrixXd new_silhouette_V;
	//new_silhouette_V.resize(silhouette_V.rows(), 3);
	//new_silhouette_V.col(0) = silhouette_V.col(0);
	//new_silhouette_V.col(1) = silhouette_V.col(1);
	//new_silhouette_V.col(2) = z_coords.col(0);

	//std::string outname = basedir + "/" + modelname + "_silhouette_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + "_3d.obj";
	//export_line(outname, new_silhouette_V, silhouette_edges);

	Eigen::MatrixXd new_silhouette_V;
	
	new_silhouette_V.resize(smoothed_vertices.size(), 3);
	for (int i = 0; i < smoothed_vertices.size(); i++)
	{
		new_silhouette_V.row(i) = smoothed_vertices.at(i);
	}

	// Laplacian find the smooth surface
	Eigen::SparseMatrix<double> L;
	igl::cotmatrix(V_tri_3d, F_tri, L);

	int num_v = V_tri_3d.rows();
	int num_c = silhouette_V.rows();
	
	Eigen::VectorXi free_vertices;
	Eigen::VectorXi boundary_vertices;
	free_vertices.resize(num_v - num_c);
	boundary_vertices.resize(num_c);

	for (int i = 0; i < num_v; i++)
	{
		if (i < num_c)
			boundary_vertices(i) = i;
		else
			free_vertices(i - num_c) = i;
	}
	Eigen::SparseMatrix<double> Aff, Afc;
	igl::slice(L, free_vertices, free_vertices, Aff);
	igl::slice(L, free_vertices, boundary_vertices, Afc);

	Eigen::VectorXd b, bfZ;
	b.setZero(free_vertices.rows());
	//bfZ = b - Afc * z_coords;
	bfZ = b - Afc * new_silhouette_V.col(2);

	/// Soft constraints
	//std::vector<Eigen::Triplet<double>> tripletList;
	//for (int i = 0; i < silhouette_V.rows(); i++)
	//{
	//	tripletList.push_back(Eigen::Triplet<double>(i, i, 1));
	//}
	//Eigen::SparseMatrix<double> A2;
	//A2.resize(num_v, num_v);
	//A2.setFromTriplets(tripletList.begin(), tripletList.end());
	//
	//Eigen::SparseMatrix<double> A;
	//A = -1.0 * L + A2;
	//
	//Eigen::VectorXd b;
	//b.setZero(num_v);
	//for (int i = 0; i < silhouette_V.rows(); i++)
	//{
	//	b(i) = z_coords(i);
	//}

	Eigen::SimplicialCholesky<Eigen::SparseMatrix<double>, Eigen::RowMajor> solver;
	
	solver.compute(Aff);

	/// Soft constraints
	//solver.compute(A);

	Eigen::MatrixXd fZ;

	fZ = solver.solve(bfZ);

	/// Soft constraints
	//fZ = solver.solve(b);
	
	if (solver.info() == Eigen::Success)
		std::cout << "Solving laplacian successfully!" << std::endl;
	else
		std::cout << "Solving laplacian failed!" << std::endl;

	
	new_V.resize(num_v, 3);
	for (int i = 0; i < num_v; i++)
	{
		if (i < num_c)
		{
			new_V(i, 0) = V_tri(i, 0);
			new_V(i, 1) = V_tri(i, 1);
			//new_V(i, 2) = z_coords(i);
			new_V(i, 2) = new_silhouette_V(i, 2);
		}
		else
		{
			new_V(i, 0) = V_tri(i, 0);
			new_V(i, 1) = V_tri(i, 1);
			new_V(i, 2) = fZ(i - num_c);
		}
	}


	//new_V.resize(num_v, 3);
	//for (int i = 0; i < num_v; i++)
	//{
	//	new_V(i, 0) = V_tri(i, 0);
	//	new_V(i, 1) = V_tri(i, 1);
	//	new_V(i, 2) = fZ(i);
	//}

	std::string outname = basedir + "/" + modelname + "_support_surface_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	igl::writeOBJ(outname, new_V, F_tri);
}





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
	int slice_idx)
{

	// Smooth the supproting surface
	std::vector<std::vector<int>> adj_VV;
	igl::adjacency_list(supporting_surface_F, adj_VV);

	std::vector<double> old_z_coords(supporting_surface_V.rows());
	for (int i = 0; i < supporting_surface_V.rows(); i++)
	{
		old_z_coords.at(i) = supporting_surface_V(i, 2);
	}
	
	std::vector<double> new_z_coords = old_z_coords;

	//for (int iter = 0; iter < 5; iter++)
	//{
	//	new_z_coords.clear();
	//	new_z_coords.resize(supporting_surface_V.rows());
	//
	//	for (int i = 0; i < adj_VV.size(); i++)
	//	{
	//		std::vector<int> neighbors = adj_VV.at(i);
	//		double temp_z = old_z_coords.at(i);
	//		for (int j = 0; j < neighbors.size(); j++)
	//		{
	//			int n_id = neighbors.at(j);
	//			temp_z += old_z_coords.at(n_id);
	//		}
	//		temp_z = temp_z / (neighbors.size() + 1);
	//		new_z_coords.at(i) = temp_z;
	//	}
	//
	//	//{
	//	//	std::ofstream outFile("D:\\research\\slicingfab\\test_registration\\bimba_10_new_slicing\\slice\\slices\\deformation\\new_v_" + std::to_string(iter) + ".txt");
	//	//	for (auto newZ : new_z_coords)
	//	//		outFile << newZ << std::endl;
	//	//}
	//	
	//	old_z_coords = new_z_coords;
	//}


	// Loop over all silhouette vertices
	// get the close points on the side surface
	// if it's larger than epsilon
	// project them to the surface
	std::vector<std::vector<int>> boundary_loops;
	igl::boundary_loop(supporting_surface_F, boundary_loops);
	int num_boundary_verts = 0;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		num_boundary_verts += boundary_loops.at(i).size();
	}
	
	Eigen::MatrixXd points;
	points.resize(num_boundary_verts, 3);
	std::vector<int> boundary_vertices;
	for (int i = 0; i < boundary_loops.size(); i++)
	{
		for (int j = 0; j < boundary_loops.at(i).size(); j++)
		{
			int v_id = boundary_loops.at(i).at(j);
			boundary_vertices.push_back(v_id);
			points.row(boundary_vertices.size() - 1) = supporting_surface_V.row(v_id);
			points(boundary_vertices.size() - 1, 2) = new_z_coords.at(v_id);
		}
	}
	
	Eigen::VectorXd sqrD;
	Eigen::VectorXi I;
	Eigen::MatrixXd closest_points;
	igl::point_mesh_squared_distance(points, slice_V, slice_F, sqrD, I, closest_points);

	//std::ofstream outFile("D:\\research\\slicingfab\\test_registration\\bimba_10_new_slicing\\slice\\slices\\deformation\\moved_verts.obj");
	//
	//double distance_epsilon = igl::bounding_box_diagonal(supporting_surface_V) * 0.1;
	//int x = 0;
	//for (int i = 0; i < boundary_vertices.size(); i++)
	//{
	//	int v_id = boundary_vertices.at(i);
	//	if (sqrD(i) < distance_epsilon)
	//	{
	//		outFile << "v " << points(i, 0) << " " << points(i, 1) << " " << points(i, 2) << std::endl;
	//		outFile << "v " << closest_points(i, 0) << " " << closest_points(i, 1) << " " << closest_points(i, 2) << std::endl;
	//		outFile << "l " << x * 2 + 1 << " " << x * 2 + 2 << std::endl;
	//
	//		supporting_surface_V.row(v_id) = closest_points.row(i);
	//		x++;
	//	}
	//}
	//outFile.close();


	// Make it 3d
	std::vector<Eigen::Vector3d> vertices_up;
	std::vector<Eigen::Vector3d> vertices_down;

	for (int i = 0; i < supporting_surface_V.rows(); i++)
	{
		double x_coord = supporting_surface_V(i, 0);
		double y_coord = supporting_surface_V(i, 1);
		
		double z_coord = supporting_surface_V(i, 2);
		//double z_coord = new_z_coords.at(i);

		double new_z_coord1, new_z_coord2;

		//if ((z_coord + membrane_thickness * 0.5) > slice_thickness)
		//		printf("z_coord: %f  membrane_thickness * 0.5: %f   slice_thickness: %f\n", z_coord, membrane_thickness * 0.5, slice_thickness);
		//else if ((z_coord - membrane_thickness * 0.5) < 0)
		//	printf("z_coord: %f  membrane_thickness * 0.5: %f   slice_thickness: %f\n", z_coord, membrane_thickness * 0.5, slice_thickness);
		//
		//if ((z_coord + membrane_thickness * 0.5) > slice_thickness + (wave_height * 0.5))
		//{
		//	new_z_coord1 = slice_thickness + wave_height * 0.5;
		//	new_z_coord2 = z_coord - (membrane_thickness - (slice_thickness - z_coord));
		//}
		//else if ((z_coord - membrane_thickness * 0.5) < (wave_height * 0.5))
		//{
		//	new_z_coord1 = z_coord + (membrane_thickness - z_coord);
		//	new_z_coord2 = 0.0 + wave_height * 0.5;
		//}
		//else 
		//{
			new_z_coord1 = z_coord + membrane_thickness * 0.5;
			new_z_coord2 = z_coord - membrane_thickness * 0.5;
		//}

		Eigen::Vector3d up_point(x_coord, y_coord, new_z_coord1);
		Eigen::Vector3d down_point(x_coord, y_coord, new_z_coord2);

		vertices_up.push_back(up_point);
		vertices_down.push_back(down_point);
	}


	// Connect up surface and down surface
	// Make it 3D
	int n_v = supporting_surface_V.rows();
	membrane_V.resize(n_v * 2, 3);
	for (int i = 0; i < supporting_surface_V.rows(); i++)
	{
		membrane_V.row(i) = vertices_down.at(i);
		membrane_V.row(i + n_v) = vertices_up.at(i);
	}

	// Adding surface faces
	std::vector<Eigen::VectorXi> faces;
	for (int i = 0; i < supporting_surface_F.rows(); i++)
	{
		Eigen::Vector3i up_face = supporting_surface_F.row(i);
		Eigen::Vector3i down_face(up_face(2) + n_v, up_face(1) + n_v, up_face(0) + n_v);
		
		faces.push_back(up_face);
		faces.push_back(down_face);
	}

	// Adding side faces
	//std::vector<std::vector<int>> boundary_loops;
	//igl::boundary_loop(supporting_surface_F, boundary_loops);


	//std::unordered_map<int, int> v_idx_map;
	//std::vector<Eigen::VectorXd> boundary_v_vec;
	//std::vector<Eigen::VectorXi> boundary_edges;
	//
	//for (int b = 0; b < boundary_loops.size(); b++)
	//{
	//	std::vector<int> boundaries = boundary_loops[b];
	//	for (int i = 0; i < boundaries.size(); i++)
	//	{
	//		int v0_idx, v1_idx;
	//		int new_v0_idx, new_v1_idx;
	//
	//		if (i == boundaries.size() - 1)
	//		{
	//			v0_idx = boundaries.at(i);
	//			v1_idx = boundaries.at(0);
	//		}
	//		else
	//		{
	//			v0_idx = boundaries.at(i);
	//			v1_idx = boundaries.at(i + 1);
	//		}
	//
	//		if (v_idx_map.find(v0_idx) == v_idx_map.end())
	//		{
	//			new_v0_idx = v_idx_map.size();
	//			v_idx_map.insert(std::pair<int, int>(v0_idx, new_v0_idx));
	//			boundary_v_vec.push_back(supporting_surface_V.row(v0_idx));
	//		}
	//		else
	//			new_v0_idx = v_idx_map.at(v0_idx);
	//
	//		if (v_idx_map.find(v1_idx) == v_idx_map.end())
	//		{
	//			new_v1_idx = v_idx_map.size();
	//			v_idx_map.insert(std::pair<int, int>(v1_idx, new_v1_idx));
	//			boundary_v_vec.push_back(supporting_surface_V.row(v1_idx));
	//		}
	//		else
	//			new_v1_idx = v_idx_map.at(v1_idx);
	//
	//		Eigen::Vector2i boundary_edge(new_v0_idx, new_v1_idx);
	//		boundary_edges.push_back(boundary_edge);
	//	}
	//
	//	Eigen::MatrixXd boundary_edge_V;
	//	convert_to_Eigen(boundary_v_vec, boundary_edge_V);
	//	Eigen::MatrixXi boundary_edge_l;
	//	convert_to_Eigen(boundary_edges, boundary_edge_l);
	//
	//	if (print_debug_info)
	//	{
	//		std::string outname = basedir + "/" + modelname + "_boundary_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
	//		export_line(outname, boundary_edge_V, boundary_edge_l);
	//	}
	//}


	for (int b = 0; b < boundary_loops.size(); b++)
	{
		std::vector<int> boundaries = boundary_loops[b];
		for (int i = 0; i < boundaries.size(); i++)
		{
			int v0_idx, v1_idx;
			if (i == boundaries.size() - 1)
			{
				v0_idx = boundaries.at(i);
				v1_idx = boundaries.at(0);
			}
			else
			{
				v0_idx = boundaries.at(i);
				v1_idx = boundaries.at(i + 1);
			}

			int v2_idx = v0_idx + n_v;
			int v3_idx = v1_idx + n_v;

			Eigen::VectorXi tri1; 
			tri1.resize(3);
			tri1 << v0_idx, v1_idx, v3_idx;
			
			Eigen::VectorXi tri2; 
			tri2.resize(3);
			tri2 << v0_idx, v3_idx, v2_idx;

			faces.push_back(tri1);
			faces.push_back(tri2);
		}
	}

	convert_to_Eigen(faces, membrane_F);

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_membrane_thick_" + std::to_string(packed_level) + "_" + std::to_string(slice_idx) + ".obj";
		igl::writeOBJ(outname, membrane_V, membrane_F);
	}
}






// Get the actual bounding box for packed slices
void get_packed_bb(
	std::vector<Eigen::MatrixXd>& packed_slices_V, 
	Eigen::Vector3d & canvas_min, 
	Eigen::Vector3d & canvas_max)
{
	canvas_min.x() = 0; canvas_min.y() = 0; canvas_min.z() = 0;
	canvas_max.x() = 0; canvas_max.y() = 0; canvas_max.z() = 0;

	for (int i = 0; i < packed_slices_V.size(); i++)
	{
		Eigen::Vector3d bb_min = packed_slices_V.at(i).colwise().minCoeff();
		Eigen::Vector3d bb_max = packed_slices_V.at(i).colwise().maxCoeff();

		canvas_min.x() = std::min(canvas_min.x(), bb_min.x());
		canvas_min.y() = std::min(canvas_min.y(), bb_min.y());
		canvas_min.z() = std::min(canvas_min.z(), bb_min.z());

		canvas_max.x() = std::max(canvas_max.x(), bb_max.x());
		canvas_max.y() = std::max(canvas_max.y(), bb_max.y());
		canvas_max.z() = std::max(canvas_max.z(), bb_max.z());
	}
}




// Create connectors to expanded silhouette
void create_connector(
	double distance,
	double connector_thickness,
	Eigen::MatrixXd & silhouette_V,
	Eigen::MatrixXi & silhouette_edges,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<Eigen::MatrixXd> & connectors_V,
	std::vector<Eigen::MatrixXi> & connectors_F)
{
	// Find the z coordinate
	// Ray casting
	// Collect ray origin
	double offset = -0.1;
	Eigen::Vector3d ray_dir(0.0, 0.0, 1.0);

	Eigen::MatrixXd ray_origins;
	ray_origins.resize(silhouette_V.rows(), 3);
	for (int i = 0; i < silhouette_V.rows(); i++)
	{
		ray_origins(i, 0) = silhouette_V(i, 0);
		ray_origins(i, 1) = silhouette_V(i, 1);
		ray_origins(i, 2) = offset;
	}

	std::vector<double> distances;
	ray_intersect_mesh_dis_embree(ray_origins, ray_dir, V, F, distances);

	Eigen::VectorXd z_coords;
	z_coords.resize(distances.size());
	for (int i = 0; i < distances.size(); i++)
	{
		if (distances.at(i) == 0)
		{
			std::cout << "Warning! Point doesn't intersect with mesh! " << std::to_string(i) << std::endl;
			z_coords(i) = 0.0;
		}
		else
			z_coords(i) = distances.at(i) - 0.1;
	}

	int min_idx, max_idx;
	z_coords.minCoeff(&min_idx);
	z_coords.maxCoeff(&max_idx);

	// Create connector for min z-coord
	int v0_idx = min_idx - 1;
	int v1_idx = min_idx;
	int v2_idx = min_idx + 1;
	if (v1_idx == 0)
		v0_idx = silhouette_V.rows() - 1;
	if (v1_idx == silhouette_V.rows() - 1)
		v2_idx = 0;

	Eigen::VectorXd v0 = silhouette_V.row(v0_idx);
	Eigen::VectorXd v1 = silhouette_V.row(v1_idx);
	Eigen::VectorXd v2 = silhouette_V.row(v2_idx);
	Eigen::VectorXd normal;
	get_v_normal_2d(v0, v1, v2, normal);

	Eigen::MatrixXd V_conn1;
	Eigen::MatrixXi F_conn1;

	Eigen::Vector3d min_corner(-(connector_thickness * 2.0 + (distance / 2.0)), -connector_thickness / 2.0, -connector_thickness / 2.0);
	Eigen::Vector3d max_corner(  connector_thickness * 2.0 + (distance / 2.0),   connector_thickness / 2.0,  connector_thickness / 2.0);

	Eigen::MatrixXd bar_V;
	create_box_geometry(min_corner, max_corner, bar_V, F_conn1);

	// Translate and rotate the bar
	Eigen::Vector3d pole(0.0, 1.0, 0.0);
	Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
	double dot_product = normal.dot(pole);

	if (dot_product != 1.0 && dot_product != -1.0)
	{
		Eigen::Vector3d n(normal.x(), normal.y(), normal.z());
		Eigen::Vector3d u = pole.cross(n);
		u.normalize();
		get_rotation_m2(u, dot_product, rotation);
	}

	V_conn1 = bar_V * rotation;
	Eigen::Vector3d translation = Eigen::Vector3d(v1.x(), v1.y(), z_coords(min_idx)) + 0.4 * distance * normal;
	V_conn1 = V_conn1.rowwise() + translation.transpose();

	connectors_V.push_back(V_conn1);
	connectors_F.push_back(F_conn1);


	// Create connector for max z-coord
	v0_idx = max_idx - 1;
	v1_idx = max_idx;
	v2_idx = max_idx + 1;
	if (v1_idx == 0)
		v0_idx = silhouette_V.rows() - 1;
	if (v1_idx == silhouette_V.rows() - 1)
		v2_idx = 0;

	v0 = silhouette_V.row(v0_idx);
	v1 = silhouette_V.row(v1_idx);
	v2 = silhouette_V.row(v2_idx);
	get_v_normal_2d(v0, v1, v2, normal);

	Eigen::MatrixXd V_conn2;
	Eigen::MatrixXi F_conn2;
	create_box_geometry(min_corner, max_corner, bar_V, F_conn2);

	// Translate and rotate the bar
	rotation = Eigen::Matrix3d::Identity();
	dot_product = normal.dot(pole);

	if (dot_product != 1.0 && dot_product != -1.0)
	{
		Eigen::Vector3d n(normal.x(), normal.y(), normal.z());
		Eigen::Vector3d u = pole.cross(n);
		u.normalize();
		get_rotation_m2(u, dot_product, rotation);
	}

	V_conn2 = bar_V * rotation;
	translation = Eigen::Vector3d(v1.x(), v1.y(), z_coords(max_idx)) + 0.4 * distance * normal;
	V_conn2 = V_conn2.rowwise() + translation.transpose();

	connectors_V.push_back(V_conn2);
	connectors_F.push_back(F_conn2);
}



//void get_waterline(
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F, 
//	std::vector<ACCESSIBLE> & F_accessibility,
//	std::vector< ACCESSIBLE> & new_F_accessibility,
//	std::string basedir,
//	std::string modelname,
//	int block_idx,
//	int slice_idx)
//{
//	new_F_accessibility = F_accessibility;
//	
//	Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
//	Eigen::MatrixXi FE;  // face -> edge: #F x 3
//	Eigen::MatrixXi EF;  // edge -> face: #E x 2
//	igl::edge_topology(V, F, EV, FE, EF);
//
//	Eigen::MatrixXd N_faces;
//	igl::per_face_normals_stable(V, F, N_faces);
//
//	Eigen::Vector3d view_vector(0.0, 0.0, 1.0);
//
//	int iteration = 0;
//	while (true)
//	{
//		//if (iteration % 100 == 0)
//		//{
//		//	std::string mtuname = modelname + "_packed";
//		//	std::string outname = modelname + "_pack_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_" + std::to_string(iteration);
//		//	simple_export_to_OBJ(basedir, mtuname, outname, V, F, F_accessibility);
//		//}
//
//		double blue_boundary_length = 0.0;
//		double green_boundary_length = 0.0;
//		std::vector<int> blue_boundary;
//		std::vector<int> green_bounday;
//		std::vector<int> blue_boundary_yellow_triangles;
//		std::vector<int> green_boundary_yellow_triangles;
//
//		std::vector<Eigen::VectorXi> blue_boundary_edges;
//		std::vector<Eigen::VectorXi> green_boundary_edges;
//
//
//		// fix the yellow triangles
//		for (int f = 0; f < F.rows(); f++)
//		{
//			if (new_F_accessibility.at(f) == BOTH)
//			{
//				int n_blue = 0;
//				int n_green = 0;
//				int n_yellow = 0;
//				for (int i = 0; i < 3; i++)
//				{
//					int e_id = FE(f, i);
//					
//					int f_id_1 = EF(e_id, 0);
//					int f_id_2 = EF(e_id, 1);
//		
//					int f_id = f_id_1 == f ? f_id_2 : f_id_1;
//					if (new_F_accessibility.at(f_id) == POSITIVE)
//						n_green++;
//					if (new_F_accessibility.at(f_id) == NEGATIVE)
//						n_blue++;
//					if (new_F_accessibility.at(f_id) == BOTH)
//						n_yellow++;
//				}
//		
//				if (n_blue == 2)
//					new_F_accessibility.at(f) = NEGATIVE;
//				if (n_green == 2)
//					new_F_accessibility.at(f) = POSITIVE;
//			}
//		}
//
//
//		for (int e_id = 0; e_id < EF.rows(); e_id++)
//		{
//			int f_id_1 = EF(e_id, 0);
//			int f_id_2 = EF(e_id, 1);
//
//			int v_id_1 = EV(e_id, 0);
//			int v_id_2 = EV(e_id, 1);
//
//			if ((new_F_accessibility.at(f_id_1) == NEGATIVE && new_F_accessibility.at(f_id_2) == BOTH) ||
//				(new_F_accessibility.at(f_id_2) == NEGATIVE && new_F_accessibility.at(f_id_1) == BOTH))
//			{
//				blue_boundary.push_back(e_id);
//				blue_boundary_length += (V.row(v_id_1) - V.row(v_id_2)).norm();
//				blue_boundary_edges.push_back(EV.row(e_id));
//
//				if (new_F_accessibility.at(f_id_1) == BOTH)
//					blue_boundary_yellow_triangles.push_back(f_id_1);
//
//				if (new_F_accessibility.at(f_id_2) == BOTH)
//					blue_boundary_yellow_triangles.push_back(f_id_2);
//			}
//
//			if ((new_F_accessibility.at(f_id_1) == POSITIVE && new_F_accessibility.at(f_id_2) == BOTH) ||
//				(new_F_accessibility.at(f_id_2) == POSITIVE && new_F_accessibility.at(f_id_1) == BOTH))
//			{
//				green_bounday.push_back(e_id);
//				green_boundary_length += (V.row(v_id_1) - V.row(v_id_2)).norm();
//				green_boundary_edges.push_back(EV.row(e_id));
//
//				if (new_F_accessibility.at(f_id_1) == BOTH)
//					green_boundary_yellow_triangles.push_back(f_id_1);
//
//				if (new_F_accessibility.at(f_id_2) == BOTH)
//					green_boundary_yellow_triangles.push_back(f_id_2);
//			}
//		}
//
//		{
//			//std::string outname = basedir + "/" + modelname + "_pack_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_blue_boundary" + std::to_string(iteration) + ".obj";
//			//export_edges(outname, blue_boundary_edges, V);
//		}
//
//		{
//			//std::string outname = basedir + "/" + modelname + "_pack_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_green_boundary" + std::to_string(iteration) + ".obj";
//			//export_edges(outname, green_boundary_edges, V);
//		}
//
//
//		std::vector<double> blue_boundary_ratio(blue_boundary_yellow_triangles.size());
//		std::vector<double> green_boundary_ratio(green_boundary_yellow_triangles.size());
//		for (int i = 0; i < blue_boundary_yellow_triangles.size(); i++)
//		{
//			int f_id = blue_boundary_yellow_triangles.at(i);
//
//			double new_length = 0.0;
//			double old_length = 0.0;
//
//			for (int e = 0; e < 3; e++)
//			{
//				int e_id = FE(f_id, e);
//				double edge_length = (V.row(EV(e_id, 0)) - V.row(EV(e_id, 1))).norm();
//
//				int n_f_id1 = EF(e_id, 0);
//				int n_f_id2 = EF(e_id, 1);
//
//				if (new_F_accessibility.at(n_f_id1) == BOTH && new_F_accessibility.at(n_f_id2) == BOTH)
//				{
//					new_length += edge_length;
//				}
//				else
//				{
//					old_length += edge_length;
//				}
//			}
//
//			double new_boundary_length = blue_boundary_length - old_length + new_length;
//			double ratio = new_boundary_length / blue_boundary_length;
//			//std::cout <<"ration:" << ratio << std::endl;
//			
//			Eigen::Vector3d f_normal = N_faces.row(f_id);
//			double dot_product = f_normal.dot(view_vector);
//			double dot_product_term = dot_product * 1.0;
//			//std::cout << "dot_product_term:" << dot_product_term << std::endl;
//			
//			ratio -= dot_product_term;
//			//if (dot_product < 0.0)
//			//	ratio += std::abs(dot_product_term);
//			//std::cout << "ratio_after : " << ratio << std::endl;
//
//
//			
//			blue_boundary_ratio.at(i) = ratio;
//		}
//
//
//		for (int i = 0; i < green_boundary_yellow_triangles.size(); i++)
//		{
//			int f_id = green_boundary_yellow_triangles.at(i);
//
//			double new_length = 0.0;
//			double old_length = 0.0;
//
//			for (int e = 0; e < 3; e++)
//			{
//				int e_id = FE(f_id, e);
//				double edge_length = (V.row(EV(e_id, 0)) - V.row(EV(e_id, 1))).norm();
//
//				int n_f_id1 = EF(e_id, 0);
//				int n_f_id2 = EF(e_id, 1);
//
//				if (new_F_accessibility.at(n_f_id1) == BOTH || new_F_accessibility.at(n_f_id2) == BOTH)
//				{
//					new_length += edge_length;
//				}
//				else
//				{
//					old_length += edge_length;
//				}
//			}
//
//			double ratio = (green_boundary_length - old_length + new_length) / green_boundary_length;
//			//std::cout <<"ration:" << ratio << std::endl;
//
//			Eigen::Vector3d f_normal = N_faces.row(f_id);
//			Eigen::Vector3d view_vector_neg = -1.0 * view_vector;
//			double dot_product = f_normal.dot(view_vector_neg);
//			double dot_product_term = dot_product * 1.0;
//			//std::cout << "dot_product_term:" << dot_product_term << std::endl;
//
//
//			ratio -= dot_product_term;
//			//if (dot_product < 0.0)
//			//	ratio += std::abs(dot_product_term);
//			//std::cout << "ratio_after : " << ratio << std::endl;
//
//			green_boundary_ratio.at(i) = ratio;
//		}
//
//		int minElementIndex_blue = -1, minElementIndex_green = -1;
//		double minElement_blue = 1000.0, minElement_green = 1000.0;
//		
//		if (blue_boundary_ratio.size() > 0)
//		{
//			minElementIndex_blue = std::min_element(blue_boundary_ratio.begin(), blue_boundary_ratio.end()) - blue_boundary_ratio.begin();
//			minElement_blue = *std::min_element(blue_boundary_ratio.begin(), blue_boundary_ratio.end());
//			//int min_blue_f_id = blue_boundary_yellow_triangles.at(minElementIndex_blue);
//			//F_accessibility.at(min_blue_f_id) = NEGATIVE;
//		}
//		
//		if (green_boundary_ratio.size() > 0)
//		{
//			minElementIndex_green = std::min_element(green_boundary_ratio.begin(), green_boundary_ratio.end()) - green_boundary_ratio.begin();
//			minElement_green = *std::min_element(green_boundary_ratio.begin(), green_boundary_ratio.end());
//			//int min_green_f_id = green_boundary_yellow_triangles.at(minElementIndex_green);
//			//F_accessibility.at(min_green_f_id) = POSITIVE;
//		}
//
//		if (minElement_blue < minElement_green)
//		{
//			int min_blue_f_id = blue_boundary_yellow_triangles.at(minElementIndex_blue);
//			new_F_accessibility.at(min_blue_f_id) = NEGATIVE;
//		}
//		else if (minElement_blue > minElement_green)
//		{
//			int min_green_f_id = green_boundary_yellow_triangles.at(minElementIndex_green);
//			new_F_accessibility.at(min_green_f_id) = POSITIVE;
//		}
//		else if (minElement_blue == minElement_green && minElementIndex_blue != -1)
//		{
//			//int min_blue_f_id = blue_boundary_yellow_triangles.at(minElementIndex_blue);
//			//F_accessibility.at(min_blue_f_id) = NEGATIVE;
//			//F_accessibility.at(min_blue_f_id) = POSITIVE;
//		}
//		
//		
//		if (blue_boundary_ratio.size() == 0 && green_boundary_ratio.size() == 0)
//		{
//			//std::string mtuname = modelname + "_packed";
//			//std::string outname = modelname + "_pack_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_" + std::to_string(iteration);
//			//simple_export_to_OBJ(basedir, mtuname, outname, V, F, new_F_accessibility);
//			break;
//		}
//
//		iteration++;
//	}
//
//
//	std::vector<int> waterline;
//	std::vector<Eigen::VectorXi> waterline_edges;
//	for (int e_id = 0; e_id < EF.rows(); e_id++)
//	{
//		int f_id_1 = EF(e_id, 0);
//		int f_id_2 = EF(e_id, 1);
//
//		int v_id_1 = EV(e_id, 0);
//		int v_id_2 = EV(e_id, 1);
//
//		if ((new_F_accessibility.at(f_id_1) == NEGATIVE && new_F_accessibility.at(f_id_2) == POSITIVE) ||
//			(new_F_accessibility.at(f_id_2) == POSITIVE && new_F_accessibility.at(f_id_1) == NEGATIVE))
//		{
//			waterline.push_back(e_id);
//			waterline_edges.push_back(EV.row(e_id));
//		}
//	}
//
//}

static void preprocess_accessibility(Eigen::MatrixXd &V,
                                     Eigen::MatrixXi &F, 
                                     Eigen::MatrixXi &TT, 
	                                   std::vector<ACCESSIBLE> &accessibility,
	                                   std::string &basedir,
	                                   std::string &modelname,
	                                   int block_idx,
	                                   int slice_idx)
{
    std::unordered_map<ACCESSIBLE, int> ACCESSIBLE_TO_LABEL;
    ACCESSIBLE_TO_LABEL[POSITIVE] = 0;
    ACCESSIBLE_TO_LABEL[NEGATIVE] = 1;

    std::unordered_map<int, ACCESSIBLE> LABEL_TO_ACCESSIBLE;
    LABEL_TO_ACCESSIBLE[0] = POSITIVE;
    LABEL_TO_ACCESSIBLE[1] = NEGATIVE;

    const Eigen::Vector3d labelDirs[2] = {-Eigen::Vector3d::UnitZ(), Eigen::Vector3d::UnitZ()};

    auto relabelIsolatedTriangles = [&F, &TT, &ACCESSIBLE_TO_LABEL, &LABEL_TO_ACCESSIBLE, &labelDirs](std::vector<ACCESSIBLE> &accessibility) -> int
    {
        const std::vector<ACCESSIBLE> in_accessibility = accessibility;

        int numFixes = 0;
        for(int fid = 0; fid < F.rows(); ++fid)
        {
            if(in_accessibility.at(fid) != BOTH)
                continue;

            std::array<int, 2> adjLabelsCounter = {0, 0};
            for(int i = 0; i < 3; ++i)
            {
                const int adjFID = TT(fid, i);

                if(in_accessibility.at(adjFID) == BOTH)
                    continue;

                const auto query = ACCESSIBLE_TO_LABEL.find(in_accessibility.at(adjFID));
                if(query == ACCESSIBLE_TO_LABEL.end())
                    throw std::runtime_error("Error while computing gc_waterline. Found an inaccessible triangle");

                const int adjLabel = query->second;

                // Do not count BOTH accessibility here
                if(adjLabel == 2)
                    continue;

                adjLabelsCounter[adjLabel]++;
            }

            int maxFreqLabel = -1;
            int maxFrequency = 0;
            if(adjLabelsCounter[0] > adjLabelsCounter[1])
            {
                maxFreqLabel = 0;
                maxFrequency = adjLabelsCounter[0];
            }
            else
            {
                maxFreqLabel = 1;
                maxFrequency = adjLabelsCounter[1];
            }

            if(maxFrequency < 2)
                continue;

            accessibility[fid] = LABEL_TO_ACCESSIBLE[maxFreqLabel];
            numFixes++;
        }

        return numFixes;
    };


    auto relabelObviouslyOrientedTriangle = [&V, &F, &TT, &ACCESSIBLE_TO_LABEL, &LABEL_TO_ACCESSIBLE, &labelDirs](std::vector<ACCESSIBLE> &out_accessibility, const double SAME_REGION_COS_ANGLE_TOL) -> int
    {
        const std::vector<ACCESSIBLE> in_accessibility = out_accessibility;

        int numFixes = 0;
        for(int fid = 0; fid < F.rows(); ++fid)
        {
            if(in_accessibility.at(fid) != BOTH)
                continue;

            Eigen::Vector3d n;
			      get_tri_normal(fid, V, F, n);

            for(int i = 0; i < 3; ++i)
            {
                const int adjFID = TT(fid, i);
                if(in_accessibility.at(adjFID) == BOTH)
                    continue;

                const auto query = ACCESSIBLE_TO_LABEL.find(in_accessibility.at(adjFID));
                if(query == ACCESSIBLE_TO_LABEL.end())
                    throw std::runtime_error("Error while computing gc_waterline. Found an inaccessible triangle");

                const int adjLabel = query->second;
                const Eigen::Vector3d &dir = labelDirs[adjLabel];

                if(n.dot(dir) >= SAME_REGION_COS_ANGLE_TOL)
                {
                    out_accessibility.at(fid) = in_accessibility.at(adjFID);
                    break;
                }
            }
        }

        return numFixes;
    };

    exportAccessibilityOBJ(V, F, accessibility, block_idx, slice_idx, basedir, modelname, "preprocess_label_before");

    int iter = 1;
    do
    {
        int numFixesStep0 = relabelIsolatedTriangles(accessibility);
        //exportAccessibilityOBJ(V, F, accessibility, block_idx, slice_idx, basedir, modelname, "preprocess_label_step_0_iter_" + std::to_string(iter));

        int numFixesStep1 = relabelObviouslyOrientedTriangle(accessibility, gc_params::SAME_REGION_COS_ANGLE_TOL);
        //exportAccessibilityOBJ(V, F, accessibility, block_idx, slice_idx, basedir, modelname, "preprocess_label_step_1_iter_" + std::to_string(iter));

        if((numFixesStep0 + numFixesStep1) == 0)
            break;
        iter++;
    }while(true);

    exportAccessibilityOBJ(V, F, accessibility, block_idx, slice_idx, basedir, modelname, "preprocess_label_after");
}

std::vector<int> get_waterline_gc(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F, 
	std::vector<ACCESSIBLE> & F_accessibility,
	std::vector<ACCESSIBLE> & new_F_accessibility,	
	std::string basedir,
	std::string modelname,
	int block_idx,
	int slice_idx)
{
    // Initially all the red triangles should become red
    std::vector<ACCESSIBLE> fixed_accessibility = F_accessibility;
    for(int i = 0; i < fixed_accessibility.size(); ++i)
        if(fixed_accessibility.at(i) == NEITHER)
            fixed_accessibility.at(i) = BOTH;

    Eigen::MatrixXi TT;
    igl::triangle_triangle_adjacency(F, TT);

#if defined(PRE_PROCESS_WATERLINE_GC_INPUT)
    preprocess_accessibility(V, F, TT, fixed_accessibility, basedir, modelname, block_idx, slice_idx);
#endif

    // -1 represent invalid ACCESSIBLE values for the purpose of this function
    int ACCESSIBLE_TO_LABEL[5] = {0, 1, -1, 2, -1};

    int num_labels = 2;
    std::vector<std::vector<double>> data_term(num_labels);
    std::vector<std::vector<unsigned int>> feasible_region(num_labels);
	
    Eigen::Vector3d labelDirs[2] = {-Eigen::Vector3d::UnitZ(), Eigen::Vector3d::UnitZ()};

    for(int fid = 0; fid < F.rows(); ++fid)
    {
        const int label = ACCESSIBLE_TO_LABEL[fixed_accessibility.at(fid)];
        //if(label < 0)
        //    throw std::runtime_error("Error while computing gc_waterline. Found an inaccessible triangle");

        for(int feasibleL = 0; feasibleL < 2; ++feasibleL)
        {
            feasible_region.at(feasibleL).push_back(fid);

            double unary_cost = 0.0;
            if(fixed_accessibility.at(fid) == BOTH)
            {
                const Eigen::Vector3d &lDir = labelDirs[feasibleL];

			          Eigen::Vector3d n;
			          get_tri_normal(fid, V, F, n);

                unary_cost = 1.0 - n.dot(lDir) + 0.1;
            }
            else
            {
                unary_cost = label == feasibleL ? gc_params::SAME_LABEL_COST : gc_params::DIFF_LABEL_COST;
            }
            data_term.at(feasibleL).push_back(unary_cost);
        }
    }
    SmoothCostData smoothData(V, F, TT);
    std::vector<int> new_labels = graph_cut_wrap(V, F, TT, 2, feasible_region, data_term, &SmoothCostFnExtra, &smoothData);

    // TODO: debug only
#if 0
    {
        // Collecting data terms
        Eigen::MatrixXd dataTerms(F.rows(), 2);
        for(int label = 0; label < data_term.size(); ++label)
        {
            for(int i = 0; i < data_term.at(label).size(); ++i)
            {
                const int fid  = feasible_region.at(label).at(i);
                const double cost = data_term.at(label).at(i);

                dataTerms(fid, label) = cost;
            }
        }

        // Printing out all the data term
		  	std::string fn = basedir + "/"  + modelname + "_dataterm_block_"+ std::to_string(block_idx) + "_slice_" + std::to_string(slice_idx) + ".txt";

        std::ofstream outFile(fn);
        for(int fid = 0; fid < F.rows(); ++fid)
        {
            const int currLabel = ACCESSIBLE_TO_LABEL[fixed_accessibility.at(fid)];

            const double c0 = dataTerms(fid, 0);
            const double c1 = dataTerms(fid, 1);
            outFile << "Tri: " << fid << "CurrLabel: " << currLabel <<  "  Costs: (" << c0 << ", " << c1 << ")" << std::endl;
        }
    }
#endif

    {
        new_F_accessibility.resize(F.rows());
        for(int i = 0; i < F.rows(); ++i)
        {
            const int newLabel = new_labels.at(i);
            new_F_accessibility.at(i) = newLabel == 0 ? POSITIVE : NEGATIVE;
        }

        {
		  	    std::string mtuname = modelname + "_waterline_before_"+ std::to_string(block_idx) + "_" + std::to_string(slice_idx);
		  	    std::string outname = modelname + "_waterline_before_"+ std::to_string(block_idx) + "_" + std::to_string(slice_idx);
			      simple_export_to_OBJ(basedir, mtuname, outname, V, F, fixed_accessibility);
        }

        {
		  	    std::string mtuname = modelname + "_waterline_after_"+ std::to_string(block_idx) + "_" + std::to_string(slice_idx);
		  	    std::string outname = modelname + "_waterline_after_"+ std::to_string(block_idx) + "_" + std::to_string(slice_idx);
			      simple_export_to_OBJ(basedir, mtuname, outname, V, F, new_F_accessibility);
        }
    }

    std::vector<int> ordered_vertices;
    {
        Eigen::MatrixXi EV;  // edge -> vertices: #E x 2
        Eigen::MatrixXi FE;  // face -> edge: #F x 3
        Eigen::MatrixXi EF;  // edge -> face: #E x 2

        igl::edge_topology(V, F, EV, FE, EF);

        std::vector<int> waterline;
        std::vector<int> vertices_on_waterline;

        std::map<std::pair<int, int>, int> V2E;
        for (int e = 0; e < EV.rows(); ++e)
          V2E.insert({ SORTED_PAIR(EV(e, 0), EV(e, 1)), e });

        for (int e_id = 0; e_id < EF.rows(); e_id++)
        {
          int f_id_1 = EF(e_id, 0);
          int f_id_2 = EF(e_id, 1);

          int v_id_1 = EV(e_id, 0);
          int v_id_2 = EV(e_id, 1);

          if ((new_F_accessibility.at(f_id_1) == NEGATIVE && new_F_accessibility.at(f_id_2) == POSITIVE) ||
            (new_F_accessibility.at(f_id_2) == NEGATIVE && new_F_accessibility.at(f_id_1) == POSITIVE))
          {
            waterline.push_back(e_id);

            if (std::find(vertices_on_waterline.begin(), vertices_on_waterline.end(), v_id_1) == vertices_on_waterline.end())
              vertices_on_waterline.push_back(v_id_1);

            if (std::find(vertices_on_waterline.begin(), vertices_on_waterline.end(), v_id_2) == vertices_on_waterline.end())
              vertices_on_waterline.push_back(v_id_2);
          }
        }

        std::vector<std::vector<int>> adjVV;
        igl::adjacency_list(F, adjVV);

        std::string outname = basedir + "/" + modelname + "_points.obj";
        export_points2(outname, vertices_on_waterline, V);

		if (vertices_on_waterline.size() == 0)
		{
			printf("block_idx: %d, slice_idx: %d\n", block_idx, slice_idx);
			return ordered_vertices;
		}

        int start_v = vertices_on_waterline.at(0);

		std::vector<int> visited_vertices;
		std::vector<std::vector<int>> ordered_vertices_on_boundary;
        
		std::vector<int> ordered_vertices1;
		ordered_vertices1.push_back(start_v);
		ordered_vertices_on_boundary.push_back(ordered_vertices1);
		int idx = 0;

        while (visited_vertices.size() != vertices_on_waterline.size())
        {
			if (start_v < 0)
			{
				outname = basedir + "/" + modelname + "_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_waterline_" + std::to_string(idx) + ".obj";
				export_line2(outname, ordered_vertices_on_boundary.at(idx), V);

				for (int i = 0; i < vertices_on_waterline.size(); i++)
				{
					if (std::find(visited_vertices.begin(), visited_vertices.end(), vertices_on_waterline.at(i)) == visited_vertices.end())
					{
						start_v = vertices_on_waterline.at(i);
						break;
					}
				}

				std::vector<int> new_ordered_vertices;
				new_ordered_vertices.push_back(start_v);
				ordered_vertices_on_boundary.push_back(new_ordered_vertices);
				visited_vertices.push_back(start_v);

				idx++;
			}

			std::vector<int> adj_vs = adjVV.at(start_v);
			int next_v = -1;
			for (int i = 0; i < adj_vs.size(); i++)
			{
				int n_v_id = adj_vs.at(i);
				auto query = V2E.find(SORTED_PAIR(start_v, n_v_id));
				if (query == V2E.end())
					continue;
					//throw std::runtime_error("Could not find edge from two vertices\n");

				const int edge = query->second;

				bool is_valid_edge = std::find(waterline.begin(), waterline.end(), edge) != waterline.end();
				if (!is_valid_edge)
					continue;
				std::vector<int> surrounding_green_tris;

				if (std::find(vertices_on_waterline.begin(), vertices_on_waterline.end(), n_v_id) != vertices_on_waterline.end() &&
					std::find(visited_vertices.begin(), visited_vertices.end(), n_v_id) == visited_vertices.end())
				{
					visited_vertices.push_back(n_v_id);
					ordered_vertices_on_boundary.at(idx).push_back(n_v_id);
					next_v = n_v_id;
					break;
				}
			}
          start_v = next_v;
        }

		int largest_boundary = 0;
		for (int b = 1; b < ordered_vertices_on_boundary.size(); b++)
		{
			if (ordered_vertices_on_boundary.at(b).size() > ordered_vertices_on_boundary.at(largest_boundary).size())
				largest_boundary = b;
		}
		ordered_vertices = ordered_vertices_on_boundary.at(largest_boundary);

        outname = basedir + "/" + modelname + "_" + std::to_string(block_idx) + "_" + std::to_string(slice_idx) + "_waterline.obj";
        export_line2(outname, ordered_vertices, V);
    }
    return ordered_vertices;
}

void smooth_waterline(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & ordered_vertices,
	std::vector<Eigen::Vector3d> & smoothed_coordinates,
	std::string basedir,
	std::string modelname,
	int pack_idx,
	int slice_idx)
{
	double avg_length = igl::avg_edge_length(V, F);

	std::vector<double> new_z_coord(ordered_vertices.size());
	smoothed_coordinates.resize(ordered_vertices.size());

	std::vector<Eigen::Vector3d> temp_coordinates(ordered_vertices.size());
	for (int i = 0; i < ordered_vertices.size(); i++)
	{
		temp_coordinates.at(i) = V.row(ordered_vertices.at(i));
	}

	for (int iter = 0; iter < 2; iter++)
	{
		for (int i = 0; i < ordered_vertices.size(); i++)
		{
			int v_prev = i - 1;
			int v_next = i + 1;
			if (i == 0)
				v_prev = ordered_vertices.size() - 1;
			if (i == ordered_vertices.size() - 1)
				v_next = 0;

			Eigen::Vector3d cur_v = temp_coordinates.at(i);
			Eigen::Vector3d prev_v = temp_coordinates.at(v_prev);
			Eigen::Vector3d next_v = temp_coordinates.at(v_next);

			double v_cur_z = cur_v.z();
			double v_prev_z = prev_v.z();
			double v_next_z = next_v.z();

			Eigen::Vector3d avg_v = (prev_v + next_v) * 0.5;
			Eigen::Vector3d d_v = avg_v - cur_v;

			Eigen::Vector3d new_cur_v;
			if (d_v.norm() < avg_length * 0.5)
			{
				new_cur_v = avg_v;
			}
			else
			{
				Eigen::Vector3d d_v_normalize = d_v.normalized();
				new_cur_v = cur_v + 0.5 * avg_length * d_v_normalize;
			}

			//std::cout << cur_v.transpose() << std::endl;
			//std::cout << new_cur_v.transpose() << std::endl;
			smoothed_coordinates.at(i) = new_cur_v;

			// Only smooth z-coords
			//double avg_v_z = (v_prev_z + v_next_z) * 0.5;
			//if (avg_v_z - v_cur_z < avg_length * 0.5)
			//{
			//	new_z_coord.at(i) = avg_v_z;
			//}
			//else
			//{
			//	Eigen::Vector3d new_pos = cur_v + (avg_v - cur_v) * 0.5 * avg_length;
			//	new_z_coord.at(i) = new_pos.z();
			//}
		}

		temp_coordinates = smoothed_coordinates;
	}

	std::string outname = basedir + "/" + modelname + "_" + std::to_string(pack_idx) + "_" + std::to_string(slice_idx) + "_smoothed.obj";
	//std::vector<Eigen::Vector3d> smoothed_points;
	//for (int i = 0; i < ordered_vertices.size(); i++)
	//{
	//	int v_id = ordered_vertices.at(i);
	//	double x = V(v_id, 0);
	//	double y = V(v_id, 1);
	//	double z = new_z_coord.at(i);
	//
	//	Eigen::Vector3d new_point(x, y, z);
	//	smoothed_points.push_back(new_point);
	//}
	
	export_line3(outname, smoothed_coordinates);
}

//// Test code to read some intermediate results
//void read_packed_mesh(
//	std::vector<Eigen::MatrixXd> & packed_meshes_V,
//	std::vector<Eigen::MatrixXi> & packed_meshes_F,
//	std::string basedir,
//	std::string modelname,
//	int n_slices)
//{
//	packed_meshes_V.resize(n_slices);
//	packed_meshes_F.resize(n_slices);
//
//	for (int s = 0; s < n_slices; s++)
//	{
//		Eigen::MatrixXd V;
//		Eigen::MatrixXi F;
//
//		std::string filename = basedir + "/" + modelname + "_packed" + std::to_string(s) + ".obj";
//		igl::readOBJ(filename, V, F);
//
//		packed_meshes_V.at(s) = V;
//		packed_meshes_F.at(s) = F;
//	}
//}


