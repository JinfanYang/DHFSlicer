#include "voxelization.h"

extern bool print_debug_info;

/// ============================================================
/// Voxelize the occluded part of a component of a slice
/// one slice can have several connected components
/// one connected components can have several occluded parts
int voxelize_slice(
	int slice_idx,
	double voxel_size,
	double thickness,
	double surface_area,
	Eigen::Vector3d & slice_dir,
	std::vector<int> & blocked_F_idx,
	Eigen::MatrixXi & F_blocked,
	Eigen::MatrixXd & V,
	Eigen::MatrixXd & V_slice,
	Eigen::MatrixXi & F_slice,
	Eigen::VectorXd & F_areas,
	std::string basedir,
	std::string outname,
	bool output_voxel_file)
{

	// Divide the blocked faces into connected component
	Eigen::VectorXi blocked_components;
	igl::facet_components(F_blocked, blocked_components);
	int n_components = blocked_components.maxCoeff() + 1;


	// Connected component to faces
	std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
	std::vector<double> blocked_component_area;
	blocked_component_faces.resize(n_components);
	blocked_component_area.resize(n_components, 0.0);

	for (int i = 0; i < blocked_components.size(); i++)
	{
		int c_idx = blocked_components[i];
		blocked_component_faces.at(c_idx).push_back(F_blocked.row(i));
		blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F_idx.at(i)));
	}

	
	// Voxelizing the connected components
	int voxel_count = 0;
	int valid_compo = -1;

	std::vector<Eigen::MatrixXd> component_Vs;
	std::vector<Eigen::MatrixXi> component_Fs;
	for (int comp = 0; comp < n_components; comp++)
	{
		std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
		double area = blocked_component_area.at(comp);

		if (area > 0.0001 * surface_area)
		{
			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector3d> vertices;
			std::map<int, int> v_idx_map;
			for (int j = 0; j < faces.size(); j++)
			{
				int old_v0_idx = faces[j][0];
				int old_v1_idx = faces[j][1];
				int old_v2_idx = faces[j][2];

				Eigen::Vector3d v0 = V.row(old_v0_idx);
				Eigen::Vector3d v1 = V.row(old_v1_idx);
				Eigen::Vector3d v2 = V.row(old_v2_idx);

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
				F_compo.row(j) = new_f;
			}

			V_compo.resize(vertices.size(), 3);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			// Voxelize current component
			Eigen::Vector3d compo_bb_min = V_compo.colwise().minCoeff();
			Eigen::Vector3d compo_bb_max = V_compo.colwise().maxCoeff();
			double x_dis = compo_bb_max[0] - compo_bb_min[0];
			double y_dis = compo_bb_max[1] - compo_bb_min[1];
			double z_dis = compo_bb_max[2] - compo_bb_min[2];

			// If the bounding box is smaller than 2 voxel sizes
			// Don't consider
			if (x_dis < voxel_size * 2.0 || y_dis < voxel_size * 2.0 || z_dis < voxel_size * 2.0)
			{
				//std::cout << "\tFor slice " << slice_idx << " compo " << comp << ", the size of bounding box is smaller than 2 voxels! Ignore!" << std::endl;
			}
			else
			{
				component_Vs.push_back(V_compo);
				component_Fs.push_back(F_compo);

				//std::cout << "\tVoxelize component: " << comp << std::endl;

				// Voxelize the occluded component
				std::string outfile =  outname + "_voxel_" + std::to_string(comp) + ".obj";
				int voxel_num = voxelize(slice_idx, comp, voxel_size, thickness, 
										 slice_dir, V_compo, F_compo, V_slice, F_slice, 
										 basedir, outfile, output_voxel_file);

				if (voxel_num > 10)
				{
					voxel_count += voxel_num;
					valid_compo++;
					//std::string compo_file = outname + "_blocked_compo_" + std::to_string(comp) + ".obj";
					//igl::writeOBJ(compo_file, V_compo, F_compo);
					//std::cout << "\tWrite to " << compo_file << std::endl;
				}
				else
				{
					if (print_debug_info)
						printf("\tSlice %d compo %d has %d voxels! Ignore!\n", slice_idx, comp, voxel_num);
				}
			}
			//std::cout << std::endl;
		}
		else
		{
			if (print_debug_info)
			{
				std::cout << "\tFor slice " << slice_idx << " compo " << comp << ", the occluded area is less than 0.01% of surface area! Ignore!" << std::endl;
				std::cout << std::endl;
			}
		}
	}

	// Record the number of valid component
	//std::cout << "Valid blocked component: " << valid_compo + 1 << std::endl;
	//std::cout << std::endl;

	return voxel_count;
}




/// ============================================================
/// Voxelize the occluded part by ray casting
int voxelize(
	int slice_idx,
	int compo_idx,
	double voxel_size,
	double thickness,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V_component,
	Eigen::MatrixXi & F_component,
	Eigen::MatrixXd & V_slice,
	Eigen::MatrixXi & F_slice,
	std::string basedir,
	std::string outfilename,
	bool output_voxel_file)
{
	Eigen::Vector3d bb_min = V_component.colwise().minCoeff();
	Eigen::Vector3d bb_max = V_component.colwise().maxCoeff();

	int dimX = ceil((bb_max[0] - bb_min[0]) / voxel_size);
	int dimY = ceil((bb_max[1] - bb_min[1]) / voxel_size);
	int dimZ = ceil((bb_max[2] - bb_min[2]) / voxel_size);

	int grid_size = dimX * dimY * dimZ;
	//std::cout << "Grid size: " << dimX << " x " << dimY << " x " << dimZ << std::endl;

	std::vector<bool> grid_insideArray(grid_size, false);
	std::vector<int> grid_intersections(grid_size, -1);

	Eigen::Vector3d hstep(0.5 * voxel_size, 0.5 * voxel_size, 0.5 * voxel_size);
	Eigen::Vector3d lower_left = bb_min - hstep;

	// Matrix to record all ray origins (center of voxels)
	Eigen::MatrixXd voxel_rays;
	voxel_rays.resize(grid_size, 3);

	for (unsigned int xIndex = 0; xIndex < dimX; xIndex++)
	{
		for (unsigned int yIndex = 0; yIndex < dimY; yIndex++)
		{
			for (unsigned int zIndex = 0; zIndex < dimZ; zIndex++)
			{
				Eigen::Vector3d min_corner(lower_left.x() + voxel_size * xIndex, lower_left.y() + voxel_size * yIndex, lower_left.z() + voxel_size * zIndex);
				Eigen::Vector3d max_corner = min_corner + Eigen::Vector3d(voxel_size, voxel_size, voxel_size);

				// Make the origin to be the center of the voxel
				Eigen::Vector3d ray_origin = 0.5 * (min_corner + max_corner);

				unsigned int index_out = zIndex * (dimX * dimY) + yIndex * dimX + xIndex;

				/// Using embree for ray-mesh intersection
				// Collect all ray originals
				voxel_rays.row(index_out) = ray_origin;


				/// ===============================================
				/// Using original ray-tri intersection code
				//bool if_inside = 0;
				//
				//// check if the voxel is inside of the mesh. 
				//// if it is inside, then there should be an odd number of 
				//// intersections with the surrounding mesh
				//unsigned int intersections_positive = 0;
				//unsigned int intersections_negative = 0;
				//
				//for (int j = 0; j < F_slice.rows(); j++)
				//{
				//	Eigen::Vector3d v0 = V_slice.row(F_slice(j, 0));
				//	Eigen::Vector3d v1 = V_slice.row(F_slice(j, 1));
				//	Eigen::Vector3d v2 = V_slice.row(F_slice(j, 2));
				//
				//	double dis;
				//	if (ray_intersect_tri(ray_origin, slice_dir, v0, v1, v2, dis))
				//	{
				//		intersections_positive += 1;
				//	}
				//
				//	Eigen::Vector3d ray_vector = -1.0 * slice_dir;
				//	if (ray_intersect_tri(ray_origin, ray_vector, v0, v1, v2, dis))
				//	{
				//		intersections_negative += 1;
				//	}
				//}
				//
				//// vote for inside or outside
				//if (intersections_positive % 2 == 1 || intersections_negative % 2 == 1)
				//	if_inside = true;
				//
				//if (if_inside)
				//	grid_insideArray.at(index_out) = true;
			}
		}
	}

	// Using embree for voxel intersection test
	voxel_intersect(voxel_rays, slice_dir, V_slice, F_slice, grid_insideArray, grid_intersections);

	std::vector<int> cubes;

	for (unsigned int xIndex = 0; xIndex < dimX; xIndex++)
	{
		for (unsigned int yIndex = 0; yIndex < dimY; yIndex++)
		{
			for (unsigned int zIndex = 0; zIndex < dimZ; zIndex++)
			{
				unsigned int index_out = zIndex * (dimX * dimY) + yIndex * dimX + xIndex;

				if (grid_insideArray.at(index_out) || grid_intersections.at(index_out) == 0)
				{
					continue;
				}
				else
				{
					cubes.push_back((int)xIndex);
					cubes.push_back((int)yIndex);
					cubes.push_back((int)zIndex);
				}
			}
		}
	}

	int n_cubes = cubes.size() / 3;
	int V_size = n_cubes * 8;
	int F_size = n_cubes * 12;

	if (n_cubes > 10)
	{
		Eigen::MatrixXd V_cube;
		Eigen::MatrixXi F_cube;
		V_cube.resize(V_size, 3);
		F_cube.resize(F_size, 3);

		for (int j = 0; j < n_cubes; j++)
		{
			Eigen::Vector3d coord;
			coord[0] = cubes[j * 3] * voxel_size;
			coord[1] = cubes[j * 3 + 1] * voxel_size;
			coord[2] = cubes[j * 3 + 2] * voxel_size;

			Eigen::Vector3d box_min = coord + lower_left;
			Eigen::Vector3d box_max = coord + lower_left + Eigen::Vector3d(voxel_size, voxel_size, voxel_size);
			//std::cout << "coord:" << coord.transpose() << std::endl;
			//std::cout << "box_min:" << box_min.transpose() << std::endl;
			//std::cout << "box_max:" << box_max.transpose() << std::endl;

			V_cube.row(j * 8 + 0) = Eigen::Vector3d(box_min.x(), box_min.y(), box_min.z());
			V_cube.row(j * 8 + 1) = Eigen::Vector3d(box_max.x(), box_min.y(), box_min.z());
			V_cube.row(j * 8 + 2) = Eigen::Vector3d(box_max.x(), box_min.y(), box_max.z());
			V_cube.row(j * 8 + 3) = Eigen::Vector3d(box_min.x(), box_min.y(), box_max.z());
			V_cube.row(j * 8 + 4) = Eigen::Vector3d(box_min.x(), box_max.y(), box_min.z());
			V_cube.row(j * 8 + 5) = Eigen::Vector3d(box_max.x(), box_max.y(), box_min.z());
			V_cube.row(j * 8 + 6) = Eigen::Vector3d(box_max.x(), box_max.y(), box_max.z());
			V_cube.row(j * 8 + 7) = Eigen::Vector3d(box_min.x(), box_max.y(), box_max.z());

			int offset = j * 8;
			F_cube.row(j * 12 + 0) = Eigen::Vector3i(4 + offset, 1 + offset, 0 + offset);
			F_cube.row(j * 12 + 1) = Eigen::Vector3i(4 + offset, 5 + offset, 1 + offset);
			F_cube.row(j * 12 + 2) = Eigen::Vector3i(5 + offset, 2 + offset, 1 + offset);
			F_cube.row(j * 12 + 3) = Eigen::Vector3i(5 + offset, 6 + offset, 2 + offset);
			F_cube.row(j * 12 + 4) = Eigen::Vector3i(6 + offset, 3 + offset, 2 + offset);
			F_cube.row(j * 12 + 5) = Eigen::Vector3i(6 + offset, 7 + offset, 3 + offset);
			F_cube.row(j * 12 + 6) = Eigen::Vector3i(7 + offset, 0 + offset, 3 + offset);
			F_cube.row(j * 12 + 7) = Eigen::Vector3i(7 + offset, 4 + offset, 0 + offset);
			F_cube.row(j * 12 + 8) = Eigen::Vector3i(7 + offset, 5 + offset, 4 + offset);
			F_cube.row(j * 12 + 9) = Eigen::Vector3i(7 + offset, 6 + offset, 5 + offset);
			F_cube.row(j * 12 + 10) = Eigen::Vector3i(1 + offset, 2 + offset, 0 + offset);
			F_cube.row(j * 12 + 11) = Eigen::Vector3i(2 + offset, 3 + offset, 0 + offset);
		}

		Eigen::Vector3d voxel_min = V_cube.colwise().minCoeff();
		Eigen::Vector3d voxel_max = V_cube.colwise().maxCoeff();
		//std::cout << voxel_min.transpose() << std::endl;
		//std::cout << voxel_max.transpose() << std::endl;

		double diff_x = voxel_max[0] - voxel_min[0];
		double diff_y = voxel_max[1] - voxel_min[1];
		double diff_z = voxel_max[2] - voxel_min[2];

		if (abs(diff_x - voxel_size) < 0.000001 || abs(diff_y - voxel_size) < 0.000001 || abs(diff_z - voxel_size) < 0.000001)
		{
			//std::cout << "\tThe occluded part can be filled with single one-lay of voxels, Ignore!" << std::endl;
			return 0;
		}

		if (output_voxel_file)
		{
			std::string outpath = basedir + "/" + outfilename;
			igl::writeOBJ(outpath, V_cube, F_cube);
			//std::cout << "\t#Voxel: " << n_cubes << std::endl;
			//std::cout << "\tWrite voxelized file to " << outfilename << std::endl;
		}
	}

	return n_cubes;
}



/// ============================================================
/// Define the structure of a voxel for output
void makeCube(
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max,
	Eigen::MatrixXd & V_cube,
	Eigen::MatrixXi & F_cube)
{
	V_cube.resize(8, 3);
	V_cube.row(0) = Eigen::Vector3d(bb_min.x(), bb_min.y(), bb_min.z());
	V_cube.row(1) = Eigen::Vector3d(bb_max.x(), bb_min.y(), bb_min.z());
	V_cube.row(2) = Eigen::Vector3d(bb_max.x(), bb_min.y(), bb_max.z());
	V_cube.row(3) = Eigen::Vector3d(bb_min.x(), bb_min.y(), bb_max.z());
	V_cube.row(4) = Eigen::Vector3d(bb_min.x(), bb_max.y(), bb_min.z());
	V_cube.row(5) = Eigen::Vector3d(bb_max.x(), bb_max.y(), bb_min.z());
	V_cube.row(6) = Eigen::Vector3d(bb_max.x(), bb_max.y(), bb_max.z());
	V_cube.row(7) = Eigen::Vector3d(bb_min.x(), bb_max.y(), bb_max.z());

	F_cube.resize(12, 3);
	F_cube.row(0) = Eigen::Vector3i(4, 1, 0);
	F_cube.row(1) = Eigen::Vector3i(4, 5, 1);
	F_cube.row(2) = Eigen::Vector3i(5, 2, 1);
	F_cube.row(3) = Eigen::Vector3i(5, 6, 2);
	F_cube.row(4) = Eigen::Vector3i(6, 3, 2);
	F_cube.row(5) = Eigen::Vector3i(6, 7, 3);
	F_cube.row(6) = Eigen::Vector3i(7, 0, 3);
	F_cube.row(7) = Eigen::Vector3i(7, 4, 0);
	F_cube.row(8) = Eigen::Vector3i(7, 5, 4);
	F_cube.row(9) = Eigen::Vector3i(7, 6, 5);
	F_cube.row(10) = Eigen::Vector3i(1, 2, 0);
	F_cube.row(11) = Eigen::Vector3i(2, 3, 0);
}



/// ============================================================
/// Read the voxel information from a text file
/// the text file is generated by voxelization code (external)
bool readVoxelFile(
	std::string txtfile,
	VoxelFile & voxel_file)
{
	std::cout << "Reading voxel file: " << txtfile << std::endl;
	FILE *f = fopen(txtfile.c_str(), "r");
	int dim_x, dim_y, dim_z;
	double spacing;

	char line[1024];
	int line_no = 1;
	while (fgets(line, 1024, f) != NULL)
	{
		char type[1024];
		if ((sscanf(line, "%s", type)) == 1)
		{
			char * l = &line[strlen(type)];
			if (strcmp(type, "lower") == 0)
			{
				double x[3];
				int count = sscanf(l, "%lf %lf %lf\n", &x[0], &x[1], &x[2]);
				if (count != 3)
				{
					fprintf(stderr, "Error: read lower left on line %d should have 3 coordinates", line_no);
					fclose(f);
					return false;
				}
				Eigen::Vector3d lower;
				for (int i = 0; i < count; i++)
				{
					lower[i] = x[i];
				}
				voxel_file.lower_left = lower;
			}
			if (strcmp(type, "xdim") == 0)
			{
				sscanf(l, "%d\n", &dim_x);
				voxel_file.dimX = dim_x;
			}
			if (strcmp(type, "ydim") == 0)
			{
				sscanf(l, "%d\n", &dim_y);
				voxel_file.dimY = dim_y;
			}
			if (strcmp(type, "zdim") == 0)
			{
				sscanf(l, "%d\n", &dim_z);
				voxel_file.dimZ = dim_z;
			}
			if (strcmp(type, "spacing") == 0)
			{
				sscanf(l, "%lf\n", &spacing);
				voxel_file.spacing = spacing;
			}
			if (strcmp(type, "idx") == 0)
			{
				int i[3];
				int count = sscanf(l, "%d %d %d\n", &i[0], &i[1], &i[2]);
				if (count != 3)
				{
					fprintf(stderr, "Error: read idx on line %d should have 3 idxs", line_no);
					fclose(f);
					return false;
				}
				Eigen::Vector3i idx;
				for (int j = 0; j < count; j++)
				{
					idx[j] = i[j];
				}
				voxel_file.voxel_indexs.push_back(idx);
				voxel_file.voxel_idxs.push_back(idx[0] * (dim_y * dim_z) + idx[1] * dim_z + idx[2]);
			}
			if (strcmp(type, "coord") == 0)
			{
				double x[3];
				int count = sscanf(l, "%lf %lf %lf\n", &x[0], &x[1], &x[2]);
				if (count != 3)
				{
					fprintf(stderr, "Error: read coord on line %d should have 3 coordinates", line_no);
					fclose(f);
					return false;
				}
				Eigen::Vector3d coord;
				for (int i = 0; i < count; i++)
				{
					coord[i] = x[i];
				}
				voxel_file.voxel_coords.push_back(coord);
			}
		}
	}

	return true;
}



/// ============================================================
/// Find the different voxels of 2 voxelized model (voxelized
/// original model and voxelized milled output from Fusion)
void diff_voxelization(
	std::string & basedir,
	std::string & modelname,
	std::string & direction_str)
{
	std::string original_voxelized = basedir + "\\" + modelname + "_voxelize_voxel.txt";
	std::string milled_voxelized = basedir + "\\" + modelname + "_voxelize_" + direction_str + "_milled_voxel.txt";

	VoxelFile original_voxel;
	VoxelFile milled_voxel;

	readVoxelFile(original_voxelized, original_voxel);
	readVoxelFile(milled_voxelized, milled_voxel);

	int dimX, dimY, dimZ;
	dimX = original_voxel.dimX;
	dimY = original_voxel.dimY;
	dimZ = original_voxel.dimZ;
	std::cout << "dimX: " << dimX << std::endl;
	std::cout << "dimY: " << dimX << std::endl;
	std::cout << "dimZ: " << dimX << std::endl;
	std::cout << std::endl;

	std::vector<Eigen::Vector3i> on_original_not_milled;
	std::vector<Eigen::Vector3i> on_milled_not_original;

	int p_original = 0; // pointer to voxel of original model
	int p_milled = 0; // pointer to voxel of milled model

	while (p_original < original_voxel.voxel_indexs.size() && p_milled < milled_voxel.voxel_indexs.size())
	{
		Eigen::Vector3i idx_original = original_voxel.voxel_indexs[p_original];
		Eigen::Vector3i idx_milled = milled_voxel.voxel_indexs[p_milled];

		if (idx_original[0] == idx_milled[0])
		{
			if (idx_original[1] == idx_milled[1])
			{
				if (idx_original[2] == idx_milled[2])
				{
					p_original++;
					p_milled++;
					continue;
				}
				else
				{
					if (idx_original[2] < idx_milled[2])
					{
						on_original_not_milled.push_back(idx_original);
						p_original++;
					}
					else
					{
						on_milled_not_original.push_back(idx_milled);
						p_milled++;
					}
				}
			}
			else if (idx_original[1] < idx_milled[1])
			{
				on_original_not_milled.push_back(idx_original);
				p_original++;
			}
			else
			{
				on_milled_not_original.push_back(idx_milled);
				p_milled++;
			}
		}
		else if (idx_original[0] < idx_milled[0])
		{
			on_original_not_milled.push_back(idx_original);
			p_original++;
		}
		else
		{
			on_milled_not_original.push_back(idx_milled);
			p_milled++;
		}
	}

	std::vector<Eigen::MatrixXd> V_cubes;
	std::vector<Eigen::MatrixXi> F_cubes;

	for (int i = 0; i < on_original_not_milled.size(); i++)
	{
		int ii = on_original_not_milled[i][0];
		int jj = on_original_not_milled[i][1];
		int kk = on_original_not_milled[i][2];

		Eigen::Vector3d coord((double)ii * original_voxel.spacing, (double)jj * original_voxel.spacing, (double)kk * original_voxel.spacing);
		Eigen::Vector3d box_min = coord + original_voxel.lower_left;
		Eigen::Vector3d box_max = coord + original_voxel.lower_left + Eigen::Vector3d(original_voxel.spacing, original_voxel.spacing, original_voxel.spacing);

		Eigen::MatrixXd V_cube;
		Eigen::MatrixXi F_cube;
		makeCube(box_min, box_max, V_cube, F_cube);

		V_cubes.push_back(V_cube);
		F_cubes.push_back(F_cube);
	}

	int V_size = on_original_not_milled.size() * 8;
	int F_size = on_original_not_milled.size() * 12;

	Eigen::MatrixXd V;
	Eigen::MatrixXi F;
	V.resize(V_size, 3);
	F.resize(F_size, 3);
	for (int j = 0; j < V_cubes.size(); j++)
	{
		for (int k = 0; k < 8; k++)
		{
			V.row(j * 8 + k) = V_cubes[j].row(k);
		}
		for (int m = 0; m < 12; m++)
		{
			int offset = j * 8;
			F.row(j * 12 + m) = F_cubes[j].row(m);
			F(j * 12 + m, 0) += offset;
			F(j * 12 + m, 1) += offset;
			F(j * 12 + m, 2) += offset;
		}
	}

	std::string outputfile = basedir + "\\" + modelname + "_" + direction_str + "_on_original_not_milled.obj";
	igl::writeOBJ(outputfile, V, F);

	V_cubes.clear();
	F_cubes.clear();
	for (int i = 0; i < on_milled_not_original.size(); i++)
	{
		int ii = on_milled_not_original[i][0];
		int jj = on_milled_not_original[i][1];
		int kk = on_milled_not_original[i][2];

		Eigen::Vector3d coord((double)ii * milled_voxel.spacing, (double)jj * milled_voxel.spacing, (double)kk * milled_voxel.spacing);
		Eigen::Vector3d box_min = coord + milled_voxel.lower_left;
		Eigen::Vector3d box_max = coord + milled_voxel.lower_left + Eigen::Vector3d(milled_voxel.spacing, milled_voxel.spacing, milled_voxel.spacing);

		Eigen::MatrixXd V_cube;
		Eigen::MatrixXi F_cube;
		makeCube(box_min, box_max, V_cube, F_cube);

		V_cubes.push_back(V_cube);
		F_cubes.push_back(F_cube);
	}

	V_size = on_milled_not_original.size() * 8;
	F_size = on_milled_not_original.size() * 12;

	V.resize(V_size, 3);
	F.resize(F_size, 3);
	for (int j = 0; j < V_cubes.size(); j++)
	{
		for (int k = 0; k < 8; k++)
		{
			V.row(j * 8 + k) = V_cubes[j].row(k);
		}
		for (int m = 0; m < 12; m++)
		{
			int offset = j * 8;
			F.row(j * 12 + m) = F_cubes[j].row(m);
			F(j * 12 + m, 0) += offset;
			F(j * 12 + m, 1) += offset;
			F(j * 12 + m, 2) += offset;
		}
	}

	outputfile = basedir + "\\" + modelname + "_" + direction_str + "_on_milled_not_original.obj";
	igl::writeOBJ(outputfile, V, F);
}