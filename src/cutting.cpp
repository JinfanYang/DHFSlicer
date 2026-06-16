#include "cutting.h"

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
	std::string modelname)
{

	double avg_dir_count = 0;
	int min_dir_count = 1000;
	int max_dir_count = -1000;

	std::vector<int> f_num_non_accessible_dirs(F.rows(), 0);
	for (int f = 0; f < F.rows(); f++)
	{
		for (int d = 0; d < dirs.size(); d++)
		{
			if (F_accessibility(f, d) == 2)
			{
				f_num_non_accessible_dirs.at(f) += 1;
			}
		}
		avg_dir_count += f_num_non_accessible_dirs.at(f);

		if (f_num_non_accessible_dirs.at(f) > max_dir_count)
			max_dir_count = f_num_non_accessible_dirs.at(f);

		if (f_num_non_accessible_dirs.at(f) < min_dir_count)
			min_dir_count = f_num_non_accessible_dirs.at(f);
	}

	avg_dir_count /= F.rows();
	//std::cout << "avg inaccessible directions per triangle: " << avg_dir_count << std::endl;
	//std::cout << "max inaccessible directions per triangle: " << max_dir_count << std::endl;
	//std::cout << "min inaccessible directions per triangle: " << min_dir_count << std::endl;


	// construct a map to find dir_idx
	std::unordered_map<int, int> dir_idx_map;

	dirs_overlap_areas.resize(dirs_gc.size());
	for (int d = 0; d < dirs_gc.size(); d++)
	{
		int d_idx = dirs_gc.at(d);
		std::vector<double> overlap_area(dirs_exposed_interval.at(d_idx).size(), 0.0);
		dirs_overlap_areas.at(d) = overlap_area;

		dir_idx_map.insert(std::pair<int, int>(d_idx, d));
	}


	dirs_overlap_triangles.resize(dirs_gc.size());

	for (int d_idx = 0; d_idx < dirs_gc.size(); d_idx++)
	{
		int dir_idx = dirs_gc.at(d_idx);
		std::vector<std::vector<int>> overlap_triangles;
		overlap_triangles.resize(dirs_exposed_interval.at(dir_idx).size());
		dirs_overlap_triangles.at(d_idx) = overlap_triangles;
	}


	for (int f = 0; f < F.rows(); f++)
	{
		int d_idx = faces_labeled_dir.at(f);
		
		Eigen::Vector3d dir = dirs.at(d_idx);
		Eigen::Vector3d near_pos = dir_near_hit_pos.at(d_idx);

		if (faces_in_blocked_interval.at(d_idx).at(f) == -1)
		{
			std::vector<std::pair<double, double>> & exposed_interval = dirs_exposed_interval.at(d_idx);
			for (int i = 0; i < exposed_interval.size(); i++)
			{
				double start_dis = exposed_interval.at(i).first;
				double end_dis = exposed_interval.at(i).second;

				Eigen::Vector3d v = V.row(F(f, 0));
				Eigen::Vector3d v_vec = v - near_pos;
				double dis = v_vec.dot(dir);
				if (dis >= start_dis && dis <= end_dis)
				{
					if (!is_cutting_face.at(f))
					{
						double weighted_area = 0.5 * F_areas(f) * std::max(f_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);

						//dirs_overlap_areas.at(dir_idx_map.at(d_idx)).at(i) += 0.5 * F_areas(f);
						dirs_overlap_areas.at(dir_idx_map.at(d_idx)).at(i) += weighted_area;
						dirs_overlap_triangles.at(dir_idx_map.at(d_idx)).at(i).push_back(f);
					}
				}
			}
		}
	}

	/* OUTPUT GRAPH CUT - SINGLE DIRECTION OVERLAP */
	//for (int i = 0; i < dirs_gc.size(); i++)
	//{
		//int d_idx = dirs_gc.at(i);
		//std::string outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_overlap.obj";
		//std::string mtufilename = basedir + "/" + modelname + "_overlaping.mtl";
		//std::string mtuname = modelname + "_overlapping.mtl";
		//
		//std::vector<int> colored_tris;
		//for (int k = 0; k < dirs_exposed_interval.at(d_idx).size(); k++)
		//{
		//	//std::cout << "i:" << i << "; d_idx:" << dir_idx_map.at(d_idx) << std::endl;
		//	std::vector<int> overlap_triangles = dirs_overlap_triangles.at(dir_idx_map.at(d_idx)).at(k);
		//	for (int f = 0; f < overlap_triangles.size(); f++)
		//		colored_tris.push_back(overlap_triangles.at(f));
		//}
		//
		//export_with_colored_tri(outname, mtuname, mtufilename, V, F, colored_tris);
	//}
}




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
	std::string modelname)
{

	dirs_overlap_triangles.resize(dirs_gc.size());
	dirs_overlap_areas.resize(dirs_gc.size(), 0.0);

	// construct a map to find dir_idx
	std::unordered_map<int, int> label_idx_map;

	for (int d = 0; d < dirs_gc.size(); d++)
	{
		int label_idx = dirs_gc.at(d);
		label_idx_map.insert(std::pair<int, int>(label_idx, d));
	}

	for (int f = 0; f < F.rows(); f++)
	{
		int label_idx = faces_labeled_dir.at(f);

		int dir_idx = ranked_dirs_stripes_cost.at(label_idx).dir_idx;
		int interval_idx = ranked_dirs_stripes_cost.at(label_idx).interval_idx;
		int interval_type = ranked_dirs_stripes_cost.at(label_idx).interval_type;

		if (!is_cutting_face.at(f))
		{
			int idx = label_idx_map.at(label_idx);
			
			dirs_overlap_triangles.at(idx).push_back(f);
			
			double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
			dirs_overlap_areas.at(idx) += weighted_area;
		}
	}

	/* OUTPUT GRAPH CUT - SINGLE DIRECTION OVERLAP */
	for (int i = 0; i < dirs_gc.size(); i++)
	{
		int label_idx = dirs_gc.at(i);

		int dir_idx = ranked_dirs_stripes_cost.at(label_idx).dir_idx;
		int interval_idx = ranked_dirs_stripes_cost.at(label_idx).interval_idx;
		int interval_type = ranked_dirs_stripes_cost.at(label_idx).interval_type;

		std::string outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(dir_idx) + "_" + std::to_string(interval_idx) + "_overlap.obj";
		std::string mtufilename = basedir + "/" + modelname + "_overlaping.mtl";
		std::string mtuname = modelname + "_overlapping.mtl";
		
		int idx = label_idx_map.at(label_idx);
		std::vector<int> colored_tris;
		for (int k = 0; k < dirs_overlap_triangles.at(idx).size(); k++)
		{
			//std::cout << "i:" << i << "; d_idx:" << dir_idx_map.at(d_idx) << std::endl;
			colored_tris.push_back(dirs_overlap_triangles.at(idx).at(k));
		}
		
		export_with_colored_tri(outname, mtuname, mtufilename, V, F, colored_tris);
	}
}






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
	std::vector<std::string> & block_filenames)
{
	std::string outname, mtuname, mtufile;

	double max_area = -10000.0;
	double max_ratio = -10000.0;
	int best_d_idx = -1;
	int best_interval_idx = -1;
	for (int i = 0; i < dirs_gc.size(); i++)
	{
		std::vector<double> overlap_area = dirs_overlap_areas.at(i);
		int dir_idx = dirs_gc.at(i);
		for (int j = 0; j < overlap_area.size(); j++)
		{
			double ratio = overlap_area.at(j) / dirs_exposed_interval_area.at(dir_idx).at(j);
			if ((ratio - max_ratio) > 0.2)
			{
				best_d_idx = i;
				best_interval_idx = j; 
				max_ratio = ratio;
				max_area = overlap_area.at(j);
			}
			else if (overlap_area.at(j) > max_area)
			{
				best_d_idx = i;
				best_interval_idx = j;
				max_ratio = ratio;
				max_area = overlap_area.at(j);
			}
		}
	}

	printf("best d idx: %d\n", best_d_idx);
	int dir_idx = dirs_gc.at(best_d_idx);
	
	greatest_overlapping_dir = dir_idx;
	Eigen::Vector3d dir = dirs.at(dir_idx);

	double start_dis = dirs_exposed_interval.at(dir_idx).at(best_interval_idx).first;
	double end_dis = dirs_exposed_interval.at(dir_idx).at(best_interval_idx).second;
	double height = end_dis - start_dis;

	double path_length = std::abs((dir_far_hit_pos.at(dir_idx) - dir_near_hit_pos.at(dir_idx)).dot(dir));

	//printf("greatest overlapping dir: %d\n", dir_idx);
	//printf("greatest overlapping interval: %f - %f\n", start_dis, end_dis);
	//printf("greatest overlapping weighted area: %f\n", max_area);


	// Output start and end positions
	//outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(dir_idx) + "_start_end_pos.obj";
	//FILE *hitting_pos_file;
	//hitting_pos_file = fopen(outname.c_str(), "w");
	Eigen::Vector3d start_pos = dir_near_hit_pos.at(dir_idx) + dir * start_dis;
	Eigen::Vector3d end_pos = dir_near_hit_pos.at(dir_idx) + dir * end_dis;
	//fprintf(hitting_pos_file, "v %f %f %f\n", start_pos.x(), start_pos.y(), start_pos.z());
	//fprintf(hitting_pos_file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
	//fprintf(hitting_pos_file, "l %d %d\n", 1, 2);
	//fclose(hitting_pos_file);


	// Use the default stock to slice
	// Scale the default stock to the desired thickness
	Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
	double scale_factor = height;
	if (start_dis == 0.0 || end_dis)
		scale_factor += 2.0;
	scaleM(2, 2) = scale_factor / 2.0;
	Eigen::MatrixXd current_V_stock = V_stock * scaleM;

	// Rotate
	current_V_stock = current_V_stock * dir_rotations.at(dir_idx);

	// Translate to correct place
	Eigen::Vector3d mid_pos = (start_pos + end_pos) * 0.5;
	Eigen::Vector3d current_trans = mid_pos;
	if (start_dis == 0.0)
		current_trans = current_trans - dir * 1.0;
	else if (end_dis == path_length)
		current_trans = current_trans + dir * 1.0;

	current_V_stock = current_V_stock.rowwise() + current_trans.transpose();

	//outname = basedir + "/" + std::to_string(slice_level) + "_" +
	//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
	//		  std::to_string(dir_idx) + "_cutting_stock.obj";
	//igl::writeOBJ(outname, current_V_stock, F_stock);


	// Get the intersection
	Eigen::MatrixXd V_slice;
	Eigen::MatrixXi F_slice;
	Eigen::VectorXi new_faces_slice;

	igl::copyleft::cgal::mesh_boolean(V, F,
									  current_V_stock,
									  F_stock,
									  igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
									  V_slice, F_slice, new_faces_slice);


	Eigen::VectorXi new_faces_left;
	igl::copyleft::cgal::mesh_boolean(V, F,
									  current_V_stock,
									  F_stock,
									  igl::MESH_BOOLEAN_TYPE_MINUS,
									  V_left, F_left, new_faces_left);


	int selected_components = 0;

	// Check connected components
	std::vector<Eigen::MatrixXd> component_Vs;
	std::vector<Eigen::MatrixXi> component_Fs;
	std::vector<std::vector<bool>> component_cutting_faces;
	int n_components = divide_connected_components(
		F.rows(),
		V_slice, F_slice, new_faces_slice,
		prev_cutting_faces, 
		component_Vs, component_Fs, component_cutting_faces);


	if (n_components == 1)
	{
		// Export the slice
		outname = std::to_string(slice_level) + "_" +
			modelname + "_" + std::to_string(m_c_idx) + "_" +
			std::to_string(dir_idx) + "_block.obj";

		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;

		double captured_area = 0.0;
		Eigen::VectorXd F_slice_area;
		igl::doublearea(V_slice, F_slice, F_slice_area);

		std::vector<int> colored_tris;
		for (int i = 0; i < component_cutting_faces.at(0).size(); i++)
		{
			if (component_cutting_faces.at(0).at(i))
				colored_tris.push_back(i);
			else
				captured_area += (0.5 * F_slice_area(i));
		}

		// Change from 0.05 to 0.15 - for 20% of knot
		if (captured_area < 0.05 * total_surface_area)
		{
			// Check the diagonal of the block
			{
				Eigen::Vector3d pole(0.0, 0.0, 1.0);
				Eigen::Vector3d u = pole.cross(dir);
				u.normalize();
				double theta = acos(pole.dot(dir));

				Eigen::Matrix3d rot;
				if (dir == pole || dir == -pole)
					rot = Eigen::Matrix3d::Identity();
				else
					get_rotation_m(u, theta, rot);

				// Rotate the slice 
				Eigen::MatrixXd rotated_slice = V_slice * rot;
				Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
				Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();

				double slice_diagonal = (bb_max - bb_min).norm();
				if (slice_diagonal < small_block_diagonal_threshold)
				{
					printf("\nCurrent block's diagonal is smaller than the threshold! Skip this cut!\n");
					return false;
				}
			}


			//if (height < 0.5 * thickness)
			//{
			//	printf("\nThe area of slice is smaller than 5%% of original surface area and the slice is thinner than 1/2 of thickness! Skip this cut!\n");
			//	return false;
			//}
			//else
			//{
			//	// Check the volume
			//	Eigen::Vector3d pole(0.0, 0.0, 1.0);
			//	Eigen::Vector3d u = pole.cross(dir);
			//	u.normalize();
			//	double theta = acos(pole.dot(dir));
			//
			//	Eigen::Matrix3d rot;
			//	if (dir== pole || dir == -pole)
			//		rot = Eigen::Matrix3d::Identity();
			//	else
			//		get_rotation_m(u, theta, rot);
			//
			//	// Rotate the slice 
			//	Eigen::MatrixXd rotated_slice = V_slice * rot;
			//	Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
			//	Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();
			//	double x_diff = bb_max.x() - bb_min.x();
			//	double y_diff = bb_max.y() - bb_min.y();
			//	double z_diff = bb_max.z() - bb_min.z();
			//
			//	if (x_diff < 0.2 * thickness || y_diff < 0.2 * thickness || z_diff < 0.2 * thickness)
			//	{
			//		printf("\nThe volume of the slice is too small!\n");
			//		return false;
			//	}
			//}
		
		}

		export_with_colored_tri(outname, mtuname, mtufile, V_slice, F_slice, colored_tris);

		selected_dirs.push_back(dir_idx);
		selected_slice_Vs.push_back(V_slice);
		selected_slice_Fs.push_back(F_slice);
		selected_slice_cutting_faces.push_back(component_cutting_faces.at(0));

		// Export the left geometry
		// Get the cutting faces
		colored_tris.clear();
		left_cutting_faces.resize(F_left.rows(), false);
		for (int f = 0; f < F_left.rows(); f++)
		{
			if (new_faces_left(f) >= F.rows())
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
			else if (prev_cutting_faces.at(new_faces_left(f)))
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
		}

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(dir_idx) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(dir_idx) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}
	else
	{
		// There are multiple connected components, find the wanted one
		Eigen::VectorXi component_ids;
		igl::facet_components(F_slice, component_ids);
		
		std::vector<int> overlapping_triangles = dirs_overlap_triangles.at(best_d_idx).at(best_interval_idx);

		std::set<int> overlapping_compos;
		for (int f = 0; f < F_slice.rows(); f++)
		{
			int original_face = new_faces_slice(f);
			if (std::find(overlapping_triangles.begin(), overlapping_triangles.end(), original_face) != overlapping_triangles.begin())
			{
				overlapping_compos.insert(component_ids(f));
			}
		}

		selected_components = *overlapping_compos.begin();
		for (int elem : overlapping_compos)
		{
			if (component_Fs.at(elem).rows() > component_Fs.at(selected_components).rows())
				selected_components = elem;

			// Export the slice obj file
			//outname = basedir + "/" + std::to_string(slice_level) + "_" +
			//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
			//		  std::to_string(dir_idx) + "_slice_compo_" + std::to_string(elem) + ".obj";
			//std::string mtuname = modelname + "_slice.mtl";
			//std::string mtufile = basedir + "/" + mtuname;
			//
			//std::vector<int> colored_tris;
			//for (int i = 0; i < component_cutting_faces.at(elem).size(); i++)
			//	if (component_cutting_faces.at(elem).at(i))
			//		colored_tris.push_back(i);
			//
			//export_with_colored_tri(outname, mtuname, mtufile, V_slice, F_slice, colored_tris);
		}

		// Export the slice obj file
		//outname = basedir + "/" + std::to_string(slice_level) + "_" +
		//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
		//		  std::to_string(dir_idx) + "_slice_compo_" + std::to_string(selected_components) + ".obj";		

		outname = std::to_string(slice_level) + "_" +
				  modelname + "_" + std::to_string(m_c_idx) + "_" +
				  std::to_string(dir_idx) + "_block.obj";
		
		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;

		
		Eigen::MatrixXd V_selected_compo = component_Vs.at(selected_components);
		Eigen::MatrixXi F_selected_compo = component_Fs.at(selected_components);
		std::vector<bool> cutting_face_selected_compo = component_cutting_faces.at(selected_components);

		Eigen::VectorXd F_selected_compo_area;
		igl::doublearea(V_selected_compo, F_selected_compo, F_selected_compo_area);

		double captured_area = 0.0;

		std::vector<int> colored_tris;
		for (int f = 0; f < F_selected_compo.rows(); f++)
		{
			if (cutting_face_selected_compo.at(f))
				colored_tris.push_back(f);
			else
				captured_area += (0.5 * F_selected_compo_area(f));
		}

		if (captured_area < 0.05 * total_surface_area)
		{
			// Check the diagonal of the block
			{
				Eigen::Vector3d pole(0.0, 0.0, 1.0);
				Eigen::Vector3d u = pole.cross(dir);
				u.normalize();
				double theta = acos(pole.dot(dir));

				Eigen::Matrix3d rot;
				if (dir == pole || dir == -pole)
					rot = Eigen::Matrix3d::Identity();
				else
					get_rotation_m(u, theta, rot);

				// Rotate the slice 
				Eigen::MatrixXd rotated_slice = V_selected_compo * rot;
				Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
				Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();

				double slice_diagonal = (bb_max - bb_min).norm();
				if (slice_diagonal < small_block_diagonal_threshold)
				{
					//printf("\nCurrent block's diagonal is smaller than the threshold! Skip this cut!\n");
					return false;
				}
			}


			//if (height < 0.5 * thickness)
			//{
			//	printf("\nThe area of slice is smaller than 10%% of original surface area and the slice is thinner than 1/2 of thickness! Skip this cut!\n");
			//	return false;
			//}
			//else
			//{
			//	// Check the volume
			//	Eigen::Vector3d pole(0.0, 0.0, 1.0);
			//	Eigen::Vector3d u = pole.cross(dir);
			//	u.normalize();
			//	double theta = acos(pole.dot(dir));
			//
			//	Eigen::Matrix3d rot;
			//	if (dir == pole || dir == -pole)
			//		rot = Eigen::Matrix3d::Identity();
			//	else
			//		get_rotation_m(u, theta, rot);
			//
			//	// Rotate the slice 
			//	Eigen::MatrixXd rotated_slice = V_selected_compo * rot;
			//	Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
			//	Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();
			//	double x_diff = bb_max.x() - bb_min.x();
			//	double y_diff = bb_max.y() - bb_min.y();
			//	double z_diff = bb_max.z() - bb_min.z();
			//
			//	if (x_diff < 0.2 * thickness || y_diff < 0.2 * thickness || z_diff < 0.2 * thickness)
			//	{
			//		printf("\nThe volume of the slice is too small!\n");
			//		return false;
			//	}
			//}
		}

		export_with_colored_tri(outname, mtuname, mtufile, 
								component_Vs.at(selected_components), 
								component_Fs.at(selected_components), 
								colored_tris);

		selected_dirs.push_back(dir_idx);
		selected_slice_Vs.push_back(component_Vs.at(selected_components));
		selected_slice_Fs.push_back(component_Fs.at(selected_components));
		selected_slice_cutting_faces.push_back(cutting_face_selected_compo);


		Eigen::MatrixXd glued_V;
		Eigen::MatrixXi glued_F;
		glue_components_back(selected_components,
							 V, F, prev_cutting_faces, 
							 V_slice, F_slice, new_faces_slice, 
							 V_left, F_left, new_faces_left, 
							 glued_V, glued_F, left_cutting_faces, 
							 basedir, modelname, slice_level, m_c_idx);

		V_left = glued_V;
		F_left = glued_F;


		colored_tris.clear();
		for (int f = 0; f < F_left.rows(); f++)
			if (left_cutting_faces.at(f))
				colored_tris.push_back(f);

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(dir_idx) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(dir_idx) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}

	return true;
}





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
	std::vector<std::string> & block_filenames)
{

	std::string outname, mtuname, mtufile;

	double max_area = -10000.0;
	int best_d_idx = -1;
	int best_interval_idx = -1;
	int best_l_idx = -1;

	for (int i = 0; i < labels_gc.size(); i++)
	{
		int label_idx = labels_gc.at(i);

		int dir_idx = ranked_dirs_stripes_cost.at(label_idx).dir_idx;
		int interval_idx = ranked_dirs_stripes_cost.at(label_idx).interval_idx;
		int interval_type = ranked_dirs_stripes_cost.at(label_idx).interval_type;

		if (interval_type == 1)
		{
			double overlap_area = stripes_overlap_areas.at(i);
			if (overlap_area > max_area)
			{
				best_d_idx = dir_idx;
				best_interval_idx = interval_idx / 2;
				max_area = overlap_area;
				best_l_idx = i;
			}
		}
	}

	greatest_overlapping_dir = best_d_idx;
	Eigen::Vector3d dir = dirs.at(best_d_idx);

	double start_dis = dirs_exposed_interval.at(best_d_idx).at(best_interval_idx).first;
	double end_dis = dirs_exposed_interval.at(best_d_idx).at(best_interval_idx).second;
	double height = end_dis - start_dis;

	double path_length = std::abs((dir_far_hit_pos.at(best_d_idx) - dir_near_hit_pos.at(best_d_idx)).dot(dir));

	//printf("greatest overlapping dir: %d\n", dir_idx);
	//printf("greatest overlapping interval: %f - %f\n", start_dis, end_dis);
	//printf("greatest overlapping weighted area: %f\n", max_area);

	Eigen::Vector3d start_pos = dir_near_hit_pos.at(best_d_idx) + dir * start_dis;
	Eigen::Vector3d end_pos = dir_near_hit_pos.at(best_d_idx) + dir * end_dis;


	// Use the default stock to slice
	// Scale the default stock to the desired thickness
	Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
	double scale_factor = height;
	if (start_dis == 0.0 || end_dis)
		scale_factor += 2.0;
	scaleM(2, 2) = scale_factor / 2.0;
	Eigen::MatrixXd current_V_stock = V_stock * scaleM;

	// Rotate
	current_V_stock = current_V_stock * dir_rotations.at(best_d_idx);

	// Translate to correct place
	Eigen::Vector3d mid_pos = (start_pos + end_pos) * 0.5;
	Eigen::Vector3d current_trans = mid_pos;
	if (start_dis == 0.0)
		current_trans = current_trans - dir * 1.0;
	else if (end_dis == path_length)
		current_trans = current_trans + dir * 1.0;

	current_V_stock = current_V_stock.rowwise() + current_trans.transpose();

	//outname = basedir + "/" + std::to_string(slice_level) + "_" +
	//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
	//		  std::to_string(dir_idx) + "_cutting_stock.obj";
	//igl::writeOBJ(outname, current_V_stock, F_stock);


	// Get the intersection
	Eigen::MatrixXd V_slice;
	Eigen::MatrixXi F_slice;
	Eigen::VectorXi new_faces_slice;

	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
		V_slice, F_slice, new_faces_slice);


	Eigen::VectorXi new_faces_left;
	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MESH_BOOLEAN_TYPE_MINUS,
		V_left, F_left, new_faces_left);


	int selected_components = 0;

	// Check connected components
	std::vector<Eigen::MatrixXd> component_Vs;
	std::vector<Eigen::MatrixXi> component_Fs;
	std::vector<std::vector<bool>> component_cutting_faces;
	int n_components = divide_connected_components(
		F.rows(),
		V_slice, F_slice, new_faces_slice,
		prev_cutting_faces,
		component_Vs, component_Fs, component_cutting_faces);


	if (n_components == 1)
	{
		// Export the slice
		outname = std::to_string(slice_level) + "_" +
			modelname + "_" + std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_block.obj";

		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;

		double captured_area = 0.0;
		Eigen::VectorXd F_slice_area;
		igl::doublearea(V_slice, F_slice, F_slice_area);

		std::vector<int> colored_tris;
		for (int i = 0; i < component_cutting_faces.at(0).size(); i++)
		{
			if (component_cutting_faces.at(0).at(i))
				colored_tris.push_back(i);
			else
				captured_area += (0.5 * F_slice_area(i));
		}

		// Change from 0.05 to 0.15 - for 20% of knot
		if (captured_area < 0.05 * total_surface_area)
		{
			// Check the diagonal of the block
			{
				Eigen::Vector3d pole(0.0, 0.0, 1.0);
				Eigen::Vector3d u = pole.cross(dir);
				u.normalize();
				double theta = acos(pole.dot(dir));

				Eigen::Matrix3d rot;
				if (dir == pole || dir == -pole)
					rot = Eigen::Matrix3d::Identity();
				else
					get_rotation_m(u, theta, rot);

				// Rotate the slice 
				Eigen::MatrixXd rotated_slice = V_slice * rot;
				Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
				Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();

				double slice_diagonal = (bb_max - bb_min).norm();
				if (slice_diagonal < small_block_diagonal_threshold)
				{
					printf("\nCurrent block's diagonal is smaller than the threshold! Skip this cut!\n");
					return false;
				}
			}


			//if (height < 0.5 * thickness)
			//{
			//	printf("\nThe area of slice is smaller than 5%% of original surface area and the slice is thinner than 1/2 of thickness! Skip this cut!\n");
			//	return false;
			//}
			//else
			//{
			//	// Check the volume
			//	Eigen::Vector3d pole(0.0, 0.0, 1.0);
			//	Eigen::Vector3d u = pole.cross(dir);
			//	u.normalize();
			//	double theta = acos(pole.dot(dir));
			//
			//	Eigen::Matrix3d rot;
			//	if (dir== pole || dir == -pole)
			//		rot = Eigen::Matrix3d::Identity();
			//	else
			//		get_rotation_m(u, theta, rot);
			//
			//	// Rotate the slice 
			//	Eigen::MatrixXd rotated_slice = V_slice * rot;
			//	Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
			//	Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();
			//	double x_diff = bb_max.x() - bb_min.x();
			//	double y_diff = bb_max.y() - bb_min.y();
			//	double z_diff = bb_max.z() - bb_min.z();
			//
			//	if (x_diff < 0.2 * thickness || y_diff < 0.2 * thickness || z_diff < 0.2 * thickness)
			//	{
			//		printf("\nThe volume of the slice is too small!\n");
			//		return false;
			//	}
			//}

		}

		export_with_colored_tri(outname, mtuname, mtufile, V_slice, F_slice, colored_tris);

		selected_dirs.push_back(best_d_idx);
		selected_slice_Vs.push_back(V_slice);
		selected_slice_Fs.push_back(F_slice);
		selected_slice_cutting_faces.push_back(component_cutting_faces.at(0));

		// Export the left geometry
		// Get the cutting faces
		colored_tris.clear();
		left_cutting_faces.resize(F_left.rows(), false);
		for (int f = 0; f < F_left.rows(); f++)
		{
			if (new_faces_left(f) >= F.rows())
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
			else if (prev_cutting_faces.at(new_faces_left(f)))
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
		}

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}
	else
	{
		// There are multiple connected components, find the wanted one
		Eigen::VectorXi component_ids;
		igl::facet_components(F_slice, component_ids);

		std::vector<int> overlapping_triangles = stripes_overlap_triangles.at(best_l_idx);

		std::set<int> overlapping_compos;
		for (int f = 0; f < F_slice.rows(); f++)
		{
			int original_face = new_faces_slice(f);
			if (std::find(overlapping_triangles.begin(), overlapping_triangles.end(), original_face) != overlapping_triangles.begin())
			{
				overlapping_compos.insert(component_ids(f));
			}
		}

		selected_components = *overlapping_compos.begin();
		for (int elem : overlapping_compos)
		{
			if (component_Fs.at(elem).rows() > component_Fs.at(selected_components).rows())
				selected_components = elem;

			// Export the slice obj file
			//outname = basedir + "/" + std::to_string(slice_level) + "_" +
			//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
			//		  std::to_string(dir_idx) + "_slice_compo_" + std::to_string(elem) + ".obj";
			//std::string mtuname = modelname + "_slice.mtl";
			//std::string mtufile = basedir + "/" + mtuname;
			//
			//std::vector<int> colored_tris;
			//for (int i = 0; i < component_cutting_faces.at(elem).size(); i++)
			//	if (component_cutting_faces.at(elem).at(i))
			//		colored_tris.push_back(i);
			//
			//export_with_colored_tri(outname, mtuname, mtufile, V_slice, F_slice, colored_tris);
		}

		// Export the slice obj file
		//outname = basedir + "/" + std::to_string(slice_level) + "_" +
		//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
		//		  std::to_string(dir_idx) + "_slice_compo_" + std::to_string(selected_components) + ".obj";		

		outname = std::to_string(slice_level) + "_" +
			modelname + "_" + std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_block.obj";

		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;


		Eigen::MatrixXd V_selected_compo = component_Vs.at(selected_components);
		Eigen::MatrixXi F_selected_compo = component_Fs.at(selected_components);
		std::vector<bool> cutting_face_selected_compo = component_cutting_faces.at(selected_components);

		Eigen::VectorXd F_selected_compo_area;
		igl::doublearea(V_selected_compo, F_selected_compo, F_selected_compo_area);

		double captured_area = 0.0;

		std::vector<int> colored_tris;
		for (int f = 0; f < F_selected_compo.rows(); f++)
		{
			if (cutting_face_selected_compo.at(f))
				colored_tris.push_back(f);
			else
				captured_area += (0.5 * F_selected_compo_area(f));
		}

		if (captured_area < 0.05 * total_surface_area)
		{
			// Check the diagonal of the block
			{
				Eigen::Vector3d pole(0.0, 0.0, 1.0);
				Eigen::Vector3d u = pole.cross(dir);
				u.normalize();
				double theta = acos(pole.dot(dir));

				Eigen::Matrix3d rot;
				if (dir == pole || dir == -pole)
					rot = Eigen::Matrix3d::Identity();
				else
					get_rotation_m(u, theta, rot);

				// Rotate the slice 
				Eigen::MatrixXd rotated_slice = V_selected_compo * rot;
				Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
				Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();

				double slice_diagonal = (bb_max - bb_min).norm();
				if (slice_diagonal < small_block_diagonal_threshold)
				{
					//printf("\nCurrent block's diagonal is smaller than the threshold! Skip this cut!\n");
					return false;
				}
			}


			//if (height < 0.5 * thickness)
			//{
			//	printf("\nThe area of slice is smaller than 10%% of original surface area and the slice is thinner than 1/2 of thickness! Skip this cut!\n");
			//	return false;
			//}
			//else
			//{
			//	// Check the volume
			//	Eigen::Vector3d pole(0.0, 0.0, 1.0);
			//	Eigen::Vector3d u = pole.cross(dir);
			//	u.normalize();
			//	double theta = acos(pole.dot(dir));
			//
			//	Eigen::Matrix3d rot;
			//	if (dir == pole || dir == -pole)
			//		rot = Eigen::Matrix3d::Identity();
			//	else
			//		get_rotation_m(u, theta, rot);
			//
			//	// Rotate the slice 
			//	Eigen::MatrixXd rotated_slice = V_selected_compo * rot;
			//	Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
			//	Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();
			//	double x_diff = bb_max.x() - bb_min.x();
			//	double y_diff = bb_max.y() - bb_min.y();
			//	double z_diff = bb_max.z() - bb_min.z();
			//
			//	if (x_diff < 0.2 * thickness || y_diff < 0.2 * thickness || z_diff < 0.2 * thickness)
			//	{
			//		printf("\nThe volume of the slice is too small!\n");
			//		return false;
			//	}
			//}
		}

		export_with_colored_tri(outname, mtuname, mtufile,
			component_Vs.at(selected_components),
			component_Fs.at(selected_components),
			colored_tris);

		selected_dirs.push_back(best_d_idx);
		selected_slice_Vs.push_back(component_Vs.at(selected_components));
		selected_slice_Fs.push_back(component_Fs.at(selected_components));
		selected_slice_cutting_faces.push_back(cutting_face_selected_compo);


		Eigen::MatrixXd glued_V;
		Eigen::MatrixXi glued_F;
		glue_components_back(selected_components,
			V, F, prev_cutting_faces,
			V_slice, F_slice, new_faces_slice,
			V_left, F_left, new_faces_left,
			glued_V, glued_F, left_cutting_faces,
			basedir, modelname, slice_level, m_c_idx);

		V_left = glued_V;
		F_left = glued_F;


		colored_tris.clear();
		for (int f = 0; f < F_left.rows(); f++)
			if (left_cutting_faces.at(f))
				colored_tris.push_back(f);

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_d_idx) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}

	return true;
}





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
	int m_c_idx)
{
	Eigen::VectorXi cut_off_components;
	igl::facet_components(cut_off_part_F, cut_off_components);
	int n_components = cut_off_components.maxCoeff() + 1 + 1;
	
	std::vector<std::vector<int>> components_cutting_face;
	std::vector<std::set<int>> components_cutting_face_original_idx;
	components_cutting_face.resize(n_components - 1);
	components_cutting_face_original_idx.resize(n_components - 1);

	std::vector<int> cutting_face_keep; // refer to left_F

	std::vector<std::vector<bool>> original_face_to_components;
	original_face_to_components.resize(original_F.rows());
	for (int f = 0; f < original_F.rows(); f++)
	{
		std::vector<bool> f_to_compo(n_components, false);
		original_face_to_components.at(f) = f_to_compo;
	}

	for (int f = 0; f < cut_off_part_F.rows(); f++)
	{
		int birth_face = cut_off_f_parent_idx(f);
		if (birth_face < original_F.rows())
			original_face_to_components.at(birth_face).at(cut_off_components(f)) = true;
		else
		{
			components_cutting_face.at(cut_off_components(f)).push_back(f);
			components_cutting_face_original_idx.at(cut_off_components(f)).insert(birth_face);
		}
	}

	for (int f = 0; f < left_F.rows(); f++)
	{
		int birth_face = left_f_parent_idx(f);
		if (birth_face < original_F.rows())
			original_face_to_components.at(birth_face).at(n_components - 1) = true;
		//else
		//{
		//	if (components_cutting_face_original_idx.at(selected_compo).find(birth_face) != 
		//		components_cutting_face_original_idx.at(selected_compo).end())
		//		cutting_face_keep.push_back(f);
		//}
	}

	// Glue
	std::vector<int> faces_on_left_keep;
	std::vector<int> faces_on_other_components;
	std::vector<int> faces_on_boundaries;
	std::vector<int> faces_on_cutting_plane;
	std::vector<Eigen::RowVectorXd> vertices;
	std::vector<Eigen::RowVectorXi> faces;
	std::unordered_map<int, int> v_idx_map;
	for (int f = 0; f < left_F.rows(); f++)
	{
		int birth_face = left_f_parent_idx(f);
		if (birth_face < original_F.rows())
		{
			std::vector<bool> birth_face_correspondence = original_face_to_components.at(birth_face);
			int child_face = 0;
			bool has_child_selected_compo = false;
			for (int k = 0; k < birth_face_correspondence.size(); k++)
				if (birth_face_correspondence.at(k))
				{
					child_face++;
					if (k == selected_compo)
						has_child_selected_compo = true;
				}

			if (child_face == 1)
				faces_on_left_keep.push_back(f);

			if (has_child_selected_compo)
				faces_on_left_keep.push_back(f);
		}
		//else if (std::find(cutting_face_keep.begin(), cutting_face_keep.end(), f) != cutting_face_keep.end())
		//{
		//	faces_on_left_keep.push_back(f);
		//}
	}

	for (int f = 0; f < cut_off_part_F.rows(); f++)
	{
		if (cut_off_components(f) != selected_compo)
		{
			int birth_face = cut_off_f_parent_idx(f);
			if (birth_face < original_F.rows())
			{
				std::vector<bool> birth_face_correspondence = original_face_to_components.at(birth_face);
				int child_face = 0;
				for (int k = 0; k < birth_face_correspondence.size(); k++)
					if (birth_face_correspondence.at(k))
						child_face++;

				if (child_face == 1)
					faces_on_other_components.push_back(f);
			}
		}
		else
		{
			int birth_face = cut_off_f_parent_idx(f);
			if (birth_face >= original_F.rows())
				faces_on_cutting_plane.push_back(f);
		}
	}


	std::vector<int> divided_face;
	std::vector<int> non_divided_face;
	for (int f = 0; f < original_F.rows(); f++)
	{
		int num_face = 0;
		bool divided_to_selected_component = false;
		for (int c = 0; c < n_components; c++)
		{
			if (original_face_to_components.at(f).at(c))
			{
				num_face++;
				if (c == selected_compo)
					divided_to_selected_component = true;
			}
		}
		if (num_face > 1)
			divided_face.push_back(f);
		if (num_face == 1)
			non_divided_face.push_back(f);

		if (!divided_to_selected_component && num_face > 1)
			faces_on_boundaries.push_back(f);
	}

	
	std::vector<int> cutting_faces;

	// Arrange the vertices
	for (int f = 0; f < faces_on_left_keep.size(); f++)
	{
		int f_idx = faces_on_left_keep.at(f);
		for (int i = 0; i < 3; i++)
		{
			int v_idx = left_F(f_idx, i);
			if (v_idx_map.find(v_idx) == v_idx_map.end())
			{
				vertices.push_back(left_V.row(v_idx));
				v_idx_map.insert(std::pair<int, int>(v_idx, vertices.size() - 1));
			}
		}

		int v0_idx = left_F(f_idx, 0);
		int v1_idx = left_F(f_idx, 1);
		int v2_idx = left_F(f_idx, 2);
		Eigen::RowVector3i new_face(v_idx_map.at(v0_idx), v_idx_map.at(v1_idx), v_idx_map.at(v2_idx));
		faces.push_back(new_face);

		int birth_face = left_f_parent_idx(f_idx);
		if (birth_face >= original_F.rows())
			cutting_faces.push_back(faces.size() - 1);
		else if (prev_cutting_face.at(birth_face))
			cutting_faces.push_back(faces.size() - 1);
	}

	//// Output glued mesh
	//glued_V.resize(vertices.size(), 3);
	//glued_F.resize(faces.size(), 3);
	//for (int v = 0; v < vertices.size(); v++)
	//	glued_V.row(v) = vertices.at(v);
	//for (int f = 0; f < faces.size(); f++)
	//	glued_F.row(f) = faces.at(f);
	//
	//std::string	mesh_name = basedir + "/" +
	//	std::to_string(slice_level) + "_" +
	//	modelname + "_" +
	//	std::to_string(m_c_idx) + "_gluded_left.obj";
	//igl::writeOBJ(mesh_name, glued_V, glued_F);


	v_idx_map.clear();
	for (int f = 0; f < faces_on_cutting_plane.size(); f++)
	{
		int f_idx = faces_on_cutting_plane.at(f);
		for (int i = 0; i < 3; i++)
		{
			int v_idx = cut_off_part_F(f_idx, i);
			if (v_idx_map.find(v_idx) == v_idx_map.end())
			{
				vertices.push_back(cut_off_part_V.row(v_idx));
				v_idx_map.insert(std::pair<int, int>(v_idx, vertices.size() - 1));
			}
		}

		int v0_idx = cut_off_part_F(f_idx, 0);
		int v1_idx = cut_off_part_F(f_idx, 1);
		int v2_idx = cut_off_part_F(f_idx, 2);
		Eigen::Vector3i new_face(v_idx_map.at(v2_idx), v_idx_map.at(v1_idx), v_idx_map.at(v0_idx));
		faces.push_back(new_face);

		cutting_faces.push_back(faces.size() - 1);
	}

	//// Output glued mesh
	//glued_V.resize(vertices.size(), 3);
	//glued_F.resize(faces.size(), 3);
	//for (int v = 0; v < vertices.size(); v++)
	//	glued_V.row(v) = vertices.at(v);
	//for (int f = 0; f < faces.size(); f++)
	//	glued_F.row(f) = faces.at(f);
	//
	//mesh_name = basedir + "/" +
	//	std::to_string(slice_level) + "_" +
	//	modelname + "_" +
	//	std::to_string(m_c_idx) + "_gluded_cutting_plane.obj";
	//igl::writeOBJ(mesh_name, glued_V, glued_F);


	v_idx_map.clear();
	for (int f = 0; f < faces_on_other_components.size(); f++)
	{
		int f_idx = faces_on_other_components.at(f);
		for (int i = 0; i < 3; i++)
		{
			int v_idx = cut_off_part_F(f_idx, i);
			if (v_idx_map.find(v_idx) == v_idx_map.end())
			{
				vertices.push_back(cut_off_part_V.row(v_idx));
				v_idx_map.insert(std::pair<int, int>(v_idx, vertices.size() - 1));
			}
		}

		int v0_idx = cut_off_part_F(f_idx, 0);
		int v1_idx = cut_off_part_F(f_idx, 1);
		int v2_idx = cut_off_part_F(f_idx, 2);
		Eigen::Vector3i new_face(v_idx_map.at(v0_idx), v_idx_map.at(v1_idx), v_idx_map.at(v2_idx));
		faces.push_back(new_face);

		int birth_face = cut_off_f_parent_idx(f_idx);
		if (birth_face >= original_F.rows())
			cutting_faces.push_back(faces.size() - 1);
		else if (prev_cutting_face.at(birth_face))
			cutting_faces.push_back(faces.size() - 1);
	}

	//// Output glued mesh
	//glued_V.resize(vertices.size(), 3);
	//glued_F.resize(faces.size(), 3);
	//for (int v = 0; v < vertices.size(); v++)
	//	glued_V.row(v) = vertices.at(v);
	//for (int f = 0; f < faces.size(); f++)
	//	glued_F.row(f) = faces.at(f);
	//
	//mesh_name = basedir + "/" +
	//	std::to_string(slice_level) + "_" +
	//	modelname + "_" +
	//	std::to_string(m_c_idx) + "_gluded_components.obj";
	//igl::writeOBJ(mesh_name, glued_V, glued_F);

	v_idx_map.clear();
	for (int f = 0; f < faces_on_boundaries.size(); f++)
	{
		int f_idx = faces_on_boundaries.at(f);
		for (int i = 0; i < 3; i++)
		{
			int v_idx = original_F(f_idx, i);
			if (v_idx_map.find(v_idx) == v_idx_map.end())
			{
				vertices.push_back(original_V.row(v_idx));
				v_idx_map.insert(std::pair<int, int>(v_idx, vertices.size() - 1));
			}
		}

		int v0_idx = original_F(f_idx, 0);
		int v1_idx = original_F(f_idx, 1);
		int v2_idx = original_F(f_idx, 2);
		Eigen::Vector3i new_face(v_idx_map.at(v0_idx), v_idx_map.at(v1_idx), v_idx_map.at(v2_idx));
		faces.push_back(new_face);

		if (prev_cutting_face.at(f_idx))
			cutting_faces.push_back(faces.size() - 1);
	}

	glued_V.resize(vertices.size(), 3);
	glued_F.resize(faces.size(), 3);
	for (int v = 0; v < vertices.size(); v++)
		glued_V.row(v) = vertices.at(v);
	for (int f = 0; f < faces.size(); f++)
		glued_F.row(f) = faces.at(f);
	
	//// Output glued mesh
	//mesh_name = basedir + "/" +
	//	std::to_string(slice_level) + "_" +
	//	modelname + "_" +
	//	std::to_string(m_c_idx) + "_gluded.obj";
	//igl::writeOBJ(mesh_name, glued_V, glued_F);


	Eigen::MatrixXd SV;
	Eigen::VectorXi SVI;
	Eigen::VectorXi SVJ;
	Eigen::MatrixXi SF;
	igl::remove_duplicate_vertices(glued_V, glued_F, 1e-7, SV, SVI, SVJ, SF);

	std::vector<bool> ignored_faces(SF.rows(), false);
	int ignored_faces_count = 0;
	for (int f = 0; f < SF.rows(); f++)
	{
		if (SF(f, 0) == SF(f, 1) ||
			SF(f, 0) == SF(f, 2) ||
			SF(f, 1) == SF(f, 2))
		{
			ignored_faces.at(f) = true;
			ignored_faces_count++;
		}
	}

	Eigen::MatrixXd newV = SV;
	Eigen::MatrixXi newF;
	int newF_row = SF.rows() - ignored_faces_count;
	newF.resize(newF_row, 3);
	is_cutting_face.resize(newF.rows(), false);

	int row_idx = 0;
	for (int f = 0; f < SF.rows(); f++)
	{
		if (!ignored_faces.at(f))
		{
			newF.row(row_idx) = SF.row(f);

			if (std::find(cutting_faces.begin(), cutting_faces.end(), f) != cutting_faces.end())
			{
				is_cutting_face.at(row_idx) = true;
			}
			
			row_idx++;
		}
	}

	std::vector<int> colored_tris;
	for (int f = 0; f < newF.rows(); f++)
		if (is_cutting_face.at(f))
			colored_tris.push_back(f);


	//std::string mesh_name = basedir + "/" +
	//	std::to_string(slice_level) + "_" +
	//	modelname + "_" +
	//	std::to_string(m_c_idx) + "_gluded_vertices.obj";
	//igl::writeOBJ(mesh_name, newV, SF);


	std::string	outname = basedir + "/" +
						  std::to_string(slice_level) + "_" +
						  modelname + "_" +
						  std::to_string(m_c_idx) + "_glued_final.obj";

	std::string mtuname = std::to_string(slice_level) + "_" +
						  modelname + "_" +
						   std::to_string(m_c_idx) + "_glued_final.mtl";
	std::string mtufile = basedir + "/" + mtuname;

	export_with_colored_tri(outname, mtuname, mtufile, newV, newF, colored_tris);

	glued_V = newV;
	glued_F = newF;
}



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
	std::string modelname)
{

	Eigen::Vector3d cutting_position;
	int cutting_tri_id;
	find_cutting_point(V, F, prev_cutting_faces, dirs, faces_inaccessible_all_directions, cutting_position, cutting_tri_id, basedir, modelname);

	//Eigen::Vector3d avg_normal = Eigen::Vector3d::Zero();
	//Eigen::Vector3d barycenter = Eigen::Vector3d::Zero();
	//std::set<int> v_idxs;
	//for (int i = 0; i < F.rows(); i++)
	//{
	//	if (faces_inaccessible_all_directions.at(i) == dirs.size())
	//	{
	//		Eigen::Vector3d f_normal;
	//		get_tri_normal(faces_inaccessible_all_directions.at(i), V, F, f_normal);
	//		avg_normal += f_normal;
	//
	//		for (int j = 0; j < 3; j++)
	//		{
	//			if (v_idxs.find(F(i, j)) == v_idxs.end())
	//			{
	//				barycenter += V.row(F(i, j)).transpose();
	//				v_idxs.insert(F(i, j));
	//			}
	//		}
	//	}
	//}
	//avg_normal /= faces_inaccessible_all_directions.size();
	//avg_normal.normalize();
	//barycenter /= v_idxs.size();

	
	std::vector<int> potential_dirs;
	for (int d = 0; d < dirs.size(); d++)
	{
		//double cos_angle = avg_normal.dot(dirs.at(d));
		//if (cos_angle > cos(M_PI / 6.0) || cos_angle < cos(M_PI - M_PI / 6.0))
		potential_dirs.push_back(d);
	}


	double min_area = 10000.0;
	int best_dir_idx = -1;

	std::vector<double> left_area(potential_dirs.size(), 0.0);

	for (int d = 0; d < potential_dirs.size(); d++)
	{
		int dir_idx = potential_dirs.at(d);
		Eigen::Vector3d dir = dirs.at(dir_idx);
		Eigen::Vector3d near_pos = dir_near_hit_pos.at(dir_idx);

		double min_dis = 10000.0;
		double max_dis = -10000.0;

		for (int f = 0; f < F.rows(); f++)
		{
			if (faces_inaccessible_all_directions.at(f) == dirs.size())
			{
				Eigen::Vector3i face = F.row(f);

				for (int v_i = 0; v_i < 3; v_i++)
				{
					Eigen::Vector3d v = V.row(face(v_i));

					Eigen::Vector3d v_dis = v - near_pos;
					double distance = v_dis.dot(dir);

					if (distance < min_dis)
						min_dis = distance;

					if (distance > max_dis)
						max_dis = distance;
				}
			}
		}

		//double dis = (max_dis + min_dis) * 0.5;
		//double dis = std::abs((barycenter - near_pos).dot(dir));

		double dis = std::abs((cutting_position - near_pos).dot(dir));

		// Use the default stock to slice
		// Scale the default stock to the desired thickness
		Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
		scaleM(2, 2) = dis;
		Eigen::MatrixXd current_V_stock = V_stock * scaleM;

		// Rotate
		current_V_stock = current_V_stock * dir_rotations.at(dir_idx);

		// Translate to correct place
		current_V_stock = current_V_stock.rowwise() + near_pos.transpose();

		//std::string outname = basedir + "/" + modelname + "_" +
		//	std::to_string(dir_idx) + "_cutting_stock.obj";
		//igl::writeOBJ(outname, current_V_stock, F_stock);


		// Get the intersection
		Eigen::MatrixXd V_part1, V_part2;
		Eigen::MatrixXi F_part1, F_part2;
		Eigen::VectorXi new_F_idx1, new_F_idx2;

		igl::copyleft::cgal::mesh_boolean(V, F,
			current_V_stock,
			F_stock,
			igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
			V_part1, F_part1, new_F_idx1);

		igl::copyleft::cgal::mesh_boolean(V, F,
			current_V_stock,
			F_stock,
			igl::MESH_BOOLEAN_TYPE_MINUS,
			V_part2, F_part2, new_F_idx2);


		//std::vector<bool> is_cutting_face1(F_part1.rows(), false);
		//std::vector<bool> is_cutting_face2(F_part2.rows(), false);
		//for (int f = 0; f < F_part1.rows(); f++)
		//	if (new_F_idx1(f) >= F.rows())
		//		is_cutting_face1.at(f) = true;
		//for (int f = 0; f < F_part2.rows(); f++)
		//	if (new_F_idx2(f) >= F.rows())
		//		is_cutting_face2.at(f) = true;

		std::vector<Eigen::MatrixXd> component_Vs1, component_Vs2;
		std::vector<Eigen::MatrixXi> component_Fs1, component_Fs2;
		std::vector<std::vector<bool>> component_cutting_faces1, component_cutting_faces2;
		divide_connected_components(F.rows(), V_part1, F_part1, new_F_idx1, prev_cutting_faces, component_Vs1, component_Fs1, component_cutting_faces1);
		divide_connected_components(F.rows(), V_part2, F_part2, new_F_idx2, prev_cutting_faces, component_Vs2, component_Fs2, component_cutting_faces2);

		double area = 0.0;
		for (int i = 0; i < component_Vs1.size(); i++)
		{
			Eigen::MatrixXd V_compo = component_Vs1.at(i);
			Eigen::MatrixXi F_compo = component_Fs1.at(i);
			Eigen::VectorXd F_compo_area;
			igl::doublearea(V_compo, F_compo, F_compo_area);

			std::vector<bool> cutting_face = component_cutting_faces1.at(i);

			Eigen::MatrixXi F_accessibility;
			Eigen::MatrixXd hit_pos_distance;
			Eigen::MatrixXd hit_neg_distance;

			printf("\nDir %d: occlusion test for part 1 compo %d\n", d, i);

			occlusion_test_model(
				dirs, V_compo, F_compo, F_compo_area,
				ray_offset, thickness, n_samples_per_area_unit,
				F_accessibility, hit_pos_distance, hit_neg_distance);


			std::vector<std::pair<int, double>> ranked_dirs_cost;
			std::vector<std::vector<std::pair<double, double>>> dirs_blocked_interval;
			std::vector<std::vector<double>> dirs_blocked_interval_weighted_area;
			std::vector<std::vector<int>> dirs_blocked_interval_faces;
			std::vector<std::vector<std::pair<double, double>>> dirs_exposed_interval;
			std::vector<std::vector<double>> dirs_exposed_interval_weighted_area;
			std::vector<std::vector<int>> dirs_exposed_interval_faces;

			//std::vector<int> dirs_small_yellow_regions;
			//std::vector<int> dirs_small_grey_regions;

			double area_tolerance = 0.0005 * total_surface_area;
			bool is_rounding = false;

			std::vector<int> face_num_non_accessible_dirs;
			double avg_dir_count = get_num_dir_face(F_accessibility, dirs, face_num_non_accessible_dirs, V, F, modelname, basedir);

			std::vector<std::vector<int>> dirs_dropped_blocked_faces;

			int chosen_dir = get_cost_dirs(
				V_compo, F_compo, F_compo_area, F_accessibility,
				dirs, 
				thickness, area_tolerance,
				cutting_face,
				avg_dir_count,
				face_num_non_accessible_dirs,
				dir_near_hit_pos,
				dir_far_hit_pos,
				ranked_dirs_cost,
				dirs_blocked_interval,
				dirs_blocked_interval_weighted_area,
				dirs_blocked_interval_faces,
				dirs_exposed_interval,
				dirs_exposed_interval_weighted_area,
				dirs_exposed_interval_faces,
				dirs_dropped_blocked_faces,
				is_rounding,
				slice_level, m_c_idx, basedir, modelname);

			std::vector<int> faces_inaccessible;

			std::string outname = modelname + "_" + std::to_string(dir_idx) + "_part1_compo_" + std::to_string(i);
			get_overlapping_inaccessible_faces(slice_level, V_compo, F_compo, F_compo_area, dirs_blocked_interval_faces, faces_inaccessible, cutting_face, basedir, outname);
			for (int i = 0; i < faces_inaccessible.size(); i++)
			{
				if (faces_inaccessible.at(i) == dirs.size() &&
					!cutting_face.at(i))
					area += (F_compo_area(i) * 0.5);
			}
		}
		

		for (int i = 0; i < component_Vs2.size(); i++)
		{
			Eigen::MatrixXd V_compo = component_Vs2.at(i);
			Eigen::MatrixXi F_compo = component_Fs2.at(i);
			Eigen::VectorXd F_compo_area;
			igl::doublearea(V_compo, F_compo, F_compo_area);

			std::vector<bool> cutting_face = component_cutting_faces2.at(i);

			Eigen::MatrixXi F_accessibility;
			Eigen::MatrixXd hit_pos_distance;
			Eigen::MatrixXd hit_neg_distance;

			printf("\nOcclusion test for part 2 compo %d\n", i);

			occlusion_test_model(
				dirs, V_compo, F_compo, F_compo_area,
				ray_offset, thickness, n_samples_per_area_unit,
				F_accessibility, hit_pos_distance, hit_neg_distance);


			std::vector<std::pair<int, double>> ranked_dirs_cost;
			std::vector<std::vector<std::pair<double, double>>> dirs_blocked_interval;
			std::vector<std::vector<double>> dirs_blocked_interval_weighted_area;
			std::vector<std::vector<int>> dirs_blocked_interval_faces;
			std::vector<std::vector<std::pair<double, double>>> dirs_exposed_interval;
			std::vector<std::vector<double>> dirs_exposed_interval_weighted_area;
			std::vector<std::vector<int>> dirs_exposed_interval_faces;

			//std::vector<int> dirs_small_yellow_regions;
			//std::vector<int> dirs_small_grey_regions;

			double area_tolerance = 0.0005 * total_surface_area;
			bool is_rounding = false;

			std::vector<int> face_num_non_accessible_dirs;
			double avg_dir_count = get_num_dir_face(F_accessibility, dirs, face_num_non_accessible_dirs, V, F, modelname, basedir);

			std::vector<std::vector<int>> dirs_dropped_blocked_faces;

			int chosen_dir = get_cost_dirs(
				V_compo, F_compo, F_compo_area, F_accessibility,
				dirs, 
				thickness, area_tolerance,
				cutting_face,
				avg_dir_count,
				face_num_non_accessible_dirs,
				dir_near_hit_pos,
				dir_far_hit_pos,
				ranked_dirs_cost,
				dirs_blocked_interval,
				dirs_blocked_interval_weighted_area,
				dirs_blocked_interval_faces,
				dirs_exposed_interval,
				dirs_exposed_interval_weighted_area,
				dirs_exposed_interval_faces,
				dirs_dropped_blocked_faces,
				is_rounding,
				slice_level, m_c_idx, basedir, modelname);

			std::vector<int> faces_inaccessible;

			std::string outname = modelname + "_" + std::to_string(dir_idx) + "_part2_compo_" + std::to_string(i);
			get_overlapping_inaccessible_faces(slice_level, V_compo, F_compo, F_compo_area, dirs_blocked_interval_faces, faces_inaccessible, cutting_face, basedir, outname);
			for (int i = 0; i < faces_inaccessible.size(); i++)
			{
				if (faces_inaccessible.at(i) == dirs.size() &&
					!cutting_face.at(i))
					area += (F_compo_area(i) * 0.5);
			}
		}

		left_area.at(dir_idx) = area;

		if (area < min_area)
		{
			min_area = area;
			best_dir_idx = dir_idx;
		}
	}

	for (int i = 0; i < potential_dirs.size(); i++)
		printf("dir %d: left area %f\n", potential_dirs.at(i), left_area.at(potential_dirs.at(i)));

	std::cout << "\nBest dir: " << best_dir_idx << std::endl;

	// Cut
	Eigen::Vector3d dir = dirs.at(best_dir_idx);
	Eigen::Vector3d near_pos = dir_near_hit_pos.at(best_dir_idx);

	double dis = std::abs((cutting_position - near_pos).dot(dir));

	// Use the default stock to slice
	// Scale the default stock to the desired thickness
	Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
	scaleM(2, 2) = dis;
	Eigen::MatrixXd current_V_stock = V_stock * scaleM;

	// Rotate
	current_V_stock = current_V_stock * dir_rotations.at(best_dir_idx);

	// Translate to correct place
	current_V_stock = current_V_stock.rowwise() + near_pos.transpose();


	// Get the intersection
	Eigen::MatrixXd V_part1, V_part2;
	Eigen::MatrixXi F_part1, F_part2;
	Eigen::VectorXi new_F_idx1, new_F_idx2;

	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
		V_part1, F_part1, new_F_idx1);

	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MESH_BOOLEAN_TYPE_MINUS,
		V_part2, F_part2, new_F_idx2);

	std::vector<Eigen::MatrixXd> component_Vs1, component_Vs2;
	std::vector<Eigen::MatrixXi> component_Fs1, component_Fs2;
	std::vector<std::vector<bool>> component_cutting_faces1, component_cutting_faces2;
	int n_components1 = divide_connected_components(
		F.rows(), 
		V_part1, F_part1, new_F_idx1, 
		prev_cutting_faces, 
		component_Vs1, component_Fs1, component_cutting_faces1);
	int n_components2 = divide_connected_components(
		F.rows(), 
		V_part2, F_part2, new_F_idx2, 
		prev_cutting_faces, 
		component_Vs2, component_Fs2, component_cutting_faces2);


	exposed_component_Vs.resize(n_components1 + n_components2);
	exposed_component_Fs.resize(n_components1 + n_components2);
	exposed_component_cutting_faces.resize(n_components1 + n_components2);
	for (int i = 0; i < n_components1; i++)
	{
		exposed_component_Vs.at(i) = component_Vs1.at(i);
		exposed_component_Fs.at(i) = component_Fs1.at(i);
		exposed_component_cutting_faces.at(i) = component_cutting_faces1.at(i);
	}

	for (int i = 0; i < n_components2; i++)
	{
		exposed_component_Vs.at(i + n_components1) = component_Vs2.at(i);
		exposed_component_Fs.at(i + n_components1) = component_Fs2.at(i);
		exposed_component_cutting_faces.at(i + n_components1) = component_cutting_faces2.at(i);
	}
}




void find_cutting_point(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & faces_inaccessible_all_directions,
	Eigen::Vector3d & cutting_points,
	int & cutting_tri_id,
	std::string basedir,
	std::string modelname)
{
	std::vector<int> intersection_faces;
	for (int f = 0; f < F.rows(); f++)
	{
		if (faces_inaccessible_all_directions.at(f) == dirs.size())
		{
			intersection_faces.push_back(f);
		}
	}

	std::unordered_map<int, int> v_idx_map;
	for (int f = 0; f < intersection_faces.size(); f++)
	{
		for (int i = 0; i < 3; i++)
		{
			int v_idx = F(intersection_faces.at(f), i);
			if (v_idx_map.find(v_idx) == v_idx_map.end())
			{
				v_idx_map.insert(std::pair<int, int>(v_idx, v_idx_map.size()));
			}
		}
	}

	Eigen::MatrixXd points;
	points.resize(v_idx_map.size(), 3);
	for (std::pair<int, int> elem : v_idx_map)
		points.row(elem.second) = V.row(elem.first);
	
	Eigen::MatrixXi faces;
	faces.resize(intersection_faces.size(), 3);
	for (int f = 0; f < intersection_faces.size(); f++)
	{
		int v0_idx = F(intersection_faces.at(f), 0);
		int v1_idx = F(intersection_faces.at(f), 1);
		int v2_idx = F(intersection_faces.at(f), 2);

		Eigen::Vector3i new_f(v_idx_map.at(v0_idx), v_idx_map.at(v1_idx), v_idx_map.at(v2_idx));
		faces.row(f) = new_f;
	}

	std::string outname = basedir + "/" + modelname + "_intersection.obj";
	//igl::writeOBJ(outname, points, faces);

	std::vector<bool> current_cutting_face(faces.rows(), false);
	std::vector<Eigen::MatrixXd> component_Vs;
	std::vector<Eigen::MatrixXi> component_Fs;
	std::vector<std::vector<bool>> component_cutting_faces;
	int n_components = divide_connected_components2(points, faces, current_cutting_face, component_Vs, component_Fs, component_cutting_faces);

	Eigen::MatrixXd target_V;
	Eigen::MatrixXi target_F;
	if (n_components == 1) 
	{
		target_V = component_Vs.at(0);
		target_F = component_Fs.at(0);
	}
	else
	{
		int largest_compo = 0;
		for (int i = 0; i < n_components; i++)
			if (component_Fs.at(i).rows() > component_Fs.at(largest_compo).rows())
				largest_compo = i;

		target_V = component_Vs.at(largest_compo);
		target_F = component_Fs.at(largest_compo);
	}

	//std::string outname = basedir + "/" + modelname + "_intersection.obj";
	outname = basedir + "/" + modelname + "_intersection2.obj";
	//igl::writeOBJ(outname, target_V, target_F);

	std::vector<std::vector<int>> Ts;
	std::vector<bool> is_on_boundary;
	std::vector<std::vector<bool>> is_neighbor_on_boundary;
	igl::matrix_to_list(target_F, Ts);
	igl::on_boundary(Ts, is_on_boundary, is_neighbor_on_boundary);

	std::vector<int> boundary_tris;
	for (int i = 0; i < is_on_boundary.size(); i++)
		if (is_on_boundary.at(i))
			boundary_tris.push_back(i);
	
	outname = basedir + "/" + modelname + "_intersection_boundary.obj";
	std::string mtuname = modelname + "_intersection_boundary.mtl";
	std::string mtufile = basedir + "/" + mtuname;
	export_with_colored_tri(outname, mtuname, mtufile, target_V, target_F, boundary_tris);


	// Get topologic relations
	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi target_F_TT;
	Eigen::MatrixXi target_F_TTiA;
	igl::triangle_triangle_adjacency(target_F, target_F_TT, target_F_TTiA);

	// Find the furthest triangle
	int frontID = 0;
	std::vector<int> face_level(target_F.rows(), -1);
	for (int f = 0; f < target_F.rows(); f++)
		if (is_on_boundary.at(f))
			face_level.at(f) = frontID;

	frontID++;
	while (boundary_tris.size() > 0)
	{
		std::vector<int> new_boundary;
		for (int f = 0; f < boundary_tris.size(); f++)
		{
			int f_idx = boundary_tris.at(f);
			for (int n = 0; n < 3; n++)
			{
				int n_f_idx = target_F_TT(f_idx, n);
				if (n_f_idx > -1)
				{
					if (face_level.at(n_f_idx) == -1)
					{
						face_level.at(n_f_idx) = frontID;
						new_boundary.push_back(n_f_idx);
					}
				}
			}
		}

		boundary_tris = new_boundary;

		if (boundary_tris.size() > 0)
		{
			//outname = basedir + "/" + modelname + "_intersection_boundary_" + std::to_string(frontID) + ".obj";
			//export_with_colored_tri(outname, mtuname, mtufile, target_V, target_F, boundary_tris);
			frontID++;
		}
	}

	
	int largest_level = frontID - 1;
	//for (int i = 0; i < face_level.size(); i++)
	//	if (face_level.at(i) > largest_level)
	//		largest_level = face_level.at(i);
	//std::cout << "Largest level: " << largest_level << std::endl;


	std::vector<int> colored_tris;
	for (int i = 0; i < face_level.size(); i++)
		if (face_level.at(i) == largest_level)
			colored_tris.push_back(i);

	get_tri_centroid(colored_tris.at(0), target_V, target_F, cutting_points);
	cutting_tri_id = colored_tris.at(0);
	
	
	outname = basedir + "/" + modelname + "_furthest.obj";
	//export_with_colored_tri(outname, mtuname, mtufile, target_V, target_F, colored_tris);
}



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
	std::vector<std::string> & block_filenames)
{

	std::vector<std::vector<int>> dir_f_in_exposed_interval(slice_dirs.size());
	std::vector<std::vector<double>> dir_exposed_interval_area(slice_dirs.size());

	for (int d_idx = 0; d_idx < slice_dirs.size(); d_idx++)
	{
		Eigen::Vector3d dir = slice_dirs.at(d_idx);
		std::vector<std::pair<double, double>> exposed_interval = dirs_exposed_interval.at(d_idx);

		Eigen::Vector3d near_hit_pos = dir_near_hit_pos.at(d_idx);
		Eigen::Vector3d far_hit_pos = dir_far_hit_pos.at(d_idx);

		std::vector<int> f_in_exposed_interval(F.rows(), -1);   // -2: cutting face; -1: blocked interval; other: exposed interval idx
		std::vector<double> exposed_interval_area(exposed_interval.size(), 0.0);

		for (int f = 0; f < F.rows(); f++)
		{
			int interval_idx = -1;

			if (!prev_cutting_faces.at(f))
			{
				Eigen::Vector3d f_centroid;
				get_tri_centroid(f, V, F, f_centroid);
				Eigen::Vector3d dis_vec = f_centroid - near_hit_pos;

				double dis = dis_vec.dot(dir);

				for (int k = 0; k < exposed_interval.size(); k++)
				{
					if (dis > exposed_interval.at(k).first && dis < exposed_interval.at(k).second)
					{
						interval_idx = k;
						break;
					}
				}
				f_in_exposed_interval.at(f) = interval_idx;

				if (interval_idx > -1)
				{
					exposed_interval_area.at(interval_idx) += 0.5 * F_areas(f);
				}
			}
			else
			{
				f_in_exposed_interval.at(f) = -2;
				f_in_exposed_interval.at(f) = -2;
			}
		}

		dir_f_in_exposed_interval.at(d_idx) = f_in_exposed_interval;
		dir_exposed_interval_area.at(d_idx) = exposed_interval_area;
	}



	int best_dir = -1;
	int best_interval = -1;

	double max_area = 0.0;


	for (int d_idx = 0; d_idx < slice_dirs.size(); d_idx++)
	{
		int interval_idx = -1;
		double biggest_interval_area = 0.0;
		for (int i = 0; i < dirs_exposed_interval.at(d_idx).size(); i++)
		{
			double area = dir_exposed_interval_area.at(d_idx).at(i);
			if (area > biggest_interval_area)
			{
				biggest_interval_area = area;
				interval_idx = i;
			}
		}

		if (biggest_interval_area > max_area)
		{
			max_area = biggest_interval_area;
			best_dir = d_idx;
			best_interval = interval_idx;
		}
	}


	std::string outname, mtuname, mtufile;

	double start_dis = dirs_exposed_interval.at(best_dir).at(best_interval).first;
	double end_dis = dirs_exposed_interval.at(best_dir).at(best_interval).second;
	double height = end_dis - start_dis;

	Eigen::Vector3d dir = slice_dirs.at(best_dir);
	double path_length = std::abs((dir_far_hit_pos.at(best_dir) - dir_near_hit_pos.at(best_dir)).dot(dir));

	printf("\n\ngreatest area dir: %d\n", best_dir);
	printf("greatest area interval: %f - %f\n", start_dis, end_dis);
	printf("greatest area: %f\n", max_area);


	Eigen::Vector3d start_pos = dir_near_hit_pos.at(best_dir) + dir * start_dis;
	Eigen::Vector3d end_pos = dir_near_hit_pos.at(best_dir) + dir * end_dis;


	// Use the default stock to slice
	// Scale the default stock to the desired thickness
	Eigen::Matrix3d scaleM = Eigen::Matrix3d::Identity();
	double scale_factor = height;
	if (start_dis == 0.0 || end_dis)
		scale_factor += 2.0;
	scaleM(2, 2) = scale_factor / 2.0;
	Eigen::MatrixXd current_V_stock = V_stock * scaleM;

	// Rotate
	current_V_stock = current_V_stock * dir_rotations.at(best_dir);

	// Translate to correct place
	Eigen::Vector3d mid_pos = (start_pos + end_pos) * 0.5;
	Eigen::Vector3d current_trans = mid_pos;
	if (start_dis == 0.0)
		current_trans = current_trans - dir * 1.0;
	else if (end_dis == path_length)
		current_trans = current_trans + dir * 1.0;

	current_V_stock = current_V_stock.rowwise() + current_trans.transpose();

	//outname = basedir + "/" + std::to_string(slice_level) + "_" +
	//		  modelname + "_" + std::to_string(m_c_idx) + "_" +
	//		  std::to_string(dir_idx) + "_cutting_stock.obj";
	//igl::writeOBJ(outname, current_V_stock, F_stock);


	// Get the intersection
	Eigen::MatrixXd V_slice;
	Eigen::MatrixXi F_slice;
	Eigen::VectorXi new_faces_slice;

	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MeshBooleanType::MESH_BOOLEAN_TYPE_INTERSECT,
		V_slice, F_slice, new_faces_slice);


	Eigen::VectorXi new_faces_left;
	igl::copyleft::cgal::mesh_boolean(V, F,
		current_V_stock,
		F_stock,
		igl::MESH_BOOLEAN_TYPE_MINUS,
		V_left, F_left, new_faces_left);


	//int selected_components = 0;

	// Check connected components
	std::vector<Eigen::MatrixXd> component_Vs;
	std::vector<Eigen::MatrixXi> component_Fs;
	std::vector<std::vector<bool>> component_cutting_faces;
	int n_components = divide_connected_components(
		F.rows(),
		V_slice, F_slice, new_faces_slice,
		prev_cutting_faces,
		component_Vs, component_Fs, component_cutting_faces);


	if (n_components == 1)
	{
		// Export the slice
		outname = std::to_string(slice_level) + "_" +
			modelname + "_" + std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_block.obj";

		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;

		double captured_area = 0.0;
		Eigen::VectorXd F_slice_area;
		igl::doublearea(V_slice, F_slice, F_slice_area);

		std::vector<int> colored_tris;
		for (int i = 0; i < component_cutting_faces.at(0).size(); i++)
		{
			if (component_cutting_faces.at(0).at(i))
				colored_tris.push_back(i);
			else
				captured_area += (0.5 * F_slice_area(i));
		}

		// Change from 0.05 to 0.15 - for 20% of knot
		if (captured_area < 0.05 * total_surface_area)
		{
			// Check the diagonal of the block
			{
				Eigen::Vector3d pole(0.0, 0.0, 1.0);
				Eigen::Vector3d u = pole.cross(dir);
				u.normalize();
				double theta = acos(pole.dot(dir));

				Eigen::Matrix3d rot;
				if (dir == pole || dir == -pole)
					rot = Eigen::Matrix3d::Identity();
				else
					get_rotation_m(u, theta, rot);

				// Rotate the slice 
				Eigen::MatrixXd rotated_slice = V_slice * rot;
				Eigen::Vector3d bb_min = rotated_slice.colwise().minCoeff();
				Eigen::Vector3d bb_max = rotated_slice.colwise().maxCoeff();

				double slice_diagonal = (bb_max - bb_min).norm();
				if (slice_diagonal < small_block_diagonal_threshold)
				{
					printf("\nCurrent block's diagonal is smaller than the threshold! Skip this cut!\n");
					return false;
				}
			}
		}

		export_with_colored_tri(outname, mtuname, mtufile, V_slice, F_slice, colored_tris);

		selected_dirs.push_back(best_dir);
		selected_slice_Vs.push_back(V_slice);
		selected_slice_Fs.push_back(F_slice);
		selected_slice_cutting_faces.push_back(component_cutting_faces.at(0));

		// Export the left geometry
		// Get the cutting faces
		colored_tris.clear();
		left_cutting_faces.resize(F_left.rows(), false);
		for (int f = 0; f < F_left.rows(); f++)
		{
			if (new_faces_left(f) >= F.rows())
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
			else if (prev_cutting_faces.at(new_faces_left(f)))
			{
				left_cutting_faces.at(f) = true;
				colored_tris.push_back(f);
			}
		}

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}
	else
	{
		// There are multiple connected components, cut the biggest one
		int largest_compo = 0;
		for (int c_idx = 1; c_idx < n_components; c_idx++)
		{
			if (component_Fs.at(c_idx).rows() > component_Fs.at(largest_compo).rows())
				largest_compo = c_idx;
		}

		outname = std::to_string(slice_level) + "_" +
			modelname + "_" + std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_block.obj";

		block_filenames.push_back(outname);

		outname = basedir + "/" + outname;
		std::string mtuname = modelname + "_block.mtl";
		std::string mtufile = basedir + "/" + mtuname;

		Eigen::MatrixXd V_selected_compo = component_Vs.at(largest_compo);
		Eigen::MatrixXi F_selected_compo = component_Fs.at(largest_compo);
		std::vector<bool> cutting_face_selected_compo = component_cutting_faces.at(largest_compo);

		Eigen::VectorXd F_selected_compo_area;
		igl::doublearea(V_selected_compo, F_selected_compo, F_selected_compo_area);

		double captured_area = 0.0;

		std::vector<int> colored_tris;
		for (int f = 0; f < F_selected_compo.rows(); f++)
		{
			if (cutting_face_selected_compo.at(f))
				colored_tris.push_back(f);
		}

		export_with_colored_tri(outname, mtuname, mtufile,
			component_Vs.at(largest_compo),
			component_Fs.at(largest_compo),
			colored_tris);

		selected_dirs.push_back(best_dir);
		selected_slice_Vs.push_back(component_Vs.at(largest_compo));
		selected_slice_Fs.push_back(component_Fs.at(largest_compo));
		selected_slice_cutting_faces.push_back(cutting_face_selected_compo);


		Eigen::MatrixXd glued_V;
		Eigen::MatrixXi glued_F;
		glue_components_back(largest_compo,
			V, F, prev_cutting_faces,
			V_slice, F_slice, new_faces_slice,
			V_left, F_left, new_faces_left,
			glued_V, glued_F, left_cutting_faces,
			basedir, modelname, slice_level, m_c_idx);

		V_left = glued_V;
		F_left = glued_F;


		colored_tris.clear();
		for (int f = 0; f < F_left.rows(); f++)
			if (left_cutting_faces.at(f))
				colored_tris.push_back(f);

		// Export the left obj file
		outname = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_left.obj";
		mtuname = std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_" +
			std::to_string(best_dir) + "_left.mtl";
		mtufile = basedir + "/" + mtuname;

		export_with_colored_tri(outname, mtuname, mtufile, V_left, F_left, colored_tris);
	}

	return true;
}