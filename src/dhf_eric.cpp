#include "dhf_eric.h"

extern bool print_debug_info;


bool compareHit(const hit_info &a, const hit_info &b)
{
	return a.t < b.t;
}


bool compareAll(point3D a, point3D b)
{
	if (a.x < b.x)
	{
		return true;
	}
	else if (a.x == b.x)
	{
		if (a.y < b.y)
		{
			return true;
		}
		else if (a.y == b.y)
		{
			if (a.z < b.z)
			{
				return true;
			}
			else
			{
				return false;
			}
		}
		else
		{
			return false;
		}
	}
	else
	{
		return false;
	}
}


struct compareX
{
	bool operator() (const point3D & a, const point3D & b)
	{
		return a.x < b.x;
	}

	bool operator() (const point3D & a, float value)
	{
		return a.x < value;
	}

	bool operator() (float value, const point3D & b)
	{
		return value < b.x;
	}
};


struct compareY
{
	bool operator() (const point3D & a, const point3D & b)
	{
		return a.y < b.y;
	}

	bool operator() (const point3D & a, float value)
	{
		return a.y < value;
	}

	bool operator() (float value, const point3D & b)
	{
		return value < b.y;
	}
};


struct compareZ
{
	bool operator() (const point3D & a, const point3D & b)
	{
		return a.z < b.z;
	}

	bool operator() (const point3D & a, float value)
	{
		return a.z < value;
	}

	bool operator() (float value, const point3D & b)
	{
		return value < b.z;
	}
};



double s_smooth_func_simple(int s1, int s2, int l1, int l2, void *ptr)
{
	SmoothData *data = (SmoothData*)ptr;

	// Smooth function
	if (l1 == l2)
		return 0.0;
	else
	{
		//return 10.0;

		Eigen::Vector3d dir1 = data->slice_dirs.at(l1);
		Eigen::Vector3d dir2 = data->slice_dirs.at(l2);

		double dot = dir1.dot(dir2) / (dir1.norm() * dir2.norm());

		double cost = abs(dot) * 10.0 + 10.0;
		return cost;
	}
}



double gaussian(
	double x,
	double mu,
	double sig)
{
	//double norm = x / 100.0;
	//return 1.0 / (sig * sqrt(2.0 * M_PI)) * exp(-pow((norm - mu) / sig, 2.0) / 2.0);

	// Lose the normalization term
	return exp(-pow((x - mu) / sig, 2.0) / 2.0);
}



/// ==================================================================
/// Move to center
bool normalize_model_center(
	double box_size,
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max)
{
	// Translate model to center
	Eigen::Vector3d center = (bb_max + bb_min) / 2.0;

	Eigen::MatrixXd new_V = V_model.rowwise() - center.transpose();

	// Scale model
	double len = -10000.0;
	for (int i = 0; i < 3; i++)
	{
		if ((bb_max[i] - bb_min[i]) > len)
			len = bb_max[i] - bb_min[i];
	}

	double ratio = box_size / len;
	V_model = ratio * new_V;
}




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
	std::string modelname)
{

	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct1 = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second < elem2.second;
	};

	// Defining a lambda comparison function to sort the intervals
	auto compFunct2 = [](const std::pair<double, double> & interval1, const std::pair<double, double> & interval2)
	{
		return interval1.first < interval2.first;
	};

	std::multiset<std::pair<int, double>, decltype(compFunct1)> dirs_cost_set(compFunct1);

	dirs_blocked_interval.resize(dirs.size());
	dirs_blocked_interval_weighted_area.resize(dirs.size());
	dirs_blocked_interval_faces.resize(dirs.size());
	dirs_exposed_interval.resize(dirs.size());
	dirs_exposed_interval_weighted_area.resize(dirs.size());
	dirs_exposed_interval_faces.resize(dirs.size());
	
	dirs_dropped_blocked_faces.resize(dirs.size());


	// Record the directions that have no blocked area
	std::vector<int> dirs_complete;

	// area of only the faces that are inaccessible
	std::vector<double> inaccessible_area(dirs.size(), 0.0);

	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		Eigen::VectorXi accessibility = F_accessibility.col(d_idx);
		Eigen::Vector3d dir = dirs.at(d_idx);
		Eigen::Vector3d near_pos = dir_near_hit_pos.at(d_idx);
		Eigen::Vector3d far_pos = dir_far_hit_pos.at(d_idx);

		Eigen::Vector3d path = far_pos - near_pos;

		std::vector<int> dropped_blocked_faces;
		std::vector<int> half_dropped_blocked_faces;

		// store the blocked intervals
		std::multiset<std::pair<double, double>, decltype(compFunct2)> blocked_interval_set(compFunct2);

		// Get the blocked faces
		double blocked_area = 0.0;
		std::vector<int> blocked_F;
		blocked_F.clear();
		for (int f = 0; f < accessibility.rows(); f++)
		{
			if (accessibility(f) == 2)
			{
				blocked_F.push_back(f);
				blocked_area += (0.5 * F_areas(f));
			}
		}
		inaccessible_area.at(d_idx) = blocked_area;


		// If there is no blocked face
		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi blocked_F_matrix;
			blocked_F_matrix.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				blocked_F_matrix.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(blocked_F_matrix, blocked_components);
			
			int n_components = blocked_components.maxCoeff() + 1;


			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_face_ids;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_face_ids.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < blocked_F_matrix.rows(); i++)
			{
				int c_idx = blocked_components[i];
				blocked_component_faces.at(c_idx).push_back(blocked_F_matrix.row(i));
				blocked_component_face_ids.at(c_idx).push_back(blocked_F.at(i));
				blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
			}


			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> face_ids = blocked_component_face_ids.at(comp);

				double area = blocked_component_area.at(comp);
				if (area > area_tolerance)
				{
					double start_dis = 10000.0;
					double end_dis = -10000.0;

					for (int f = 0; f < faces.size(); f++)
					{
						Eigen::Vector3d f_centroid;
						get_tri_centroid(face_ids.at(f), V, F, f_centroid);

						Eigen::Vector3d dis_vec = f_centroid - near_pos;
						double distance = dis_vec.dot(dir);

						if (distance < start_dis)
							start_dis = distance;

						if (distance > end_dis)
							end_dis = distance;
					}

					std::pair<double, double> interval(start_dis, end_dis);
					blocked_interval_set.insert(interval);
				}
				else
				{
					// Blocked face area is too small to consider
					// Drop those faces

					for (int f = 0; f < face_ids.size(); f++)
						dropped_blocked_faces.push_back(face_ids.at(f));
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			if (blocked_interval_set.size() > 0)
			{
				// Combine the blocked intervals
				std::vector<std::pair<double, double>> blocked_interval;
				std::pair<double, double> current_interval(0, 0);
				int idx = 0;
				for (std::pair<double, double> elem : blocked_interval_set)
				{
					if (blocked_interval_set.size() == 1)
					{
						blocked_interval.push_back(elem);
					}
					else
					{
						if (idx == 0)
						{
							current_interval.first = elem.first;
							current_interval.second = elem.second;
							idx++;
						}
						else
						{
							double dis = elem.first - current_interval.second;
							if (dis > 0.001)
							{
								blocked_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
								current_interval.first = elem.first;
								current_interval.second = elem.second;
							}
							else if (current_interval.second < elem.second)
							{
								current_interval.second = elem.second;
							}

							//printf("idx %d: [%f %f]\n", idx, current_interval.first, current_interval.second);

							if (idx == blocked_interval_set.size() - 1)
								blocked_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));

							idx++;
						}
					}
				}

				dirs_blocked_interval.at(d_idx) = blocked_interval;


				// Get exposed intervals
				std::vector<std::pair<double, double>> exposed_interval;
				double current_dis = 0.0;
				for (int i = 0; i < blocked_interval.size(); i++)
				{
					std::pair<double, double> elem = blocked_interval.at(i);

					std::pair<double, double> exposed_elem;
					exposed_elem.first = current_dis;
					exposed_elem.second = elem.first;
					exposed_interval.push_back(exposed_elem);

					current_dis = elem.second;
				}
				exposed_interval.push_back(std::pair<double, double>(current_dis, path.dot(dir)));

				dirs_exposed_interval.at(d_idx) = exposed_interval;


				// Calculate the area of triangles that are inside the blocked intervals
				std::vector<int> f_in_blocked_interval(F.rows(), -1);
				std::vector<int> f_in_exposed_interval(F.rows(), -1);

				std::vector<double> weighted_area_in_blocked_interval(blocked_interval.size(), 0.0);
				std::vector<double> weighted_area_in_exposed_interval(exposed_interval.size(), 0.0);

				for (int f = 0; f < F.rows(); f++)
				{
					int interval_idx = -1;

					Eigen::Vector3d f_centroid;
					get_tri_centroid(f, V, F, f_centroid);
					Eigen::Vector3d dis_vec = f_centroid - near_pos;
					double dis = dis_vec.dot(dir);

					for (int k = 0; k < blocked_interval.size(); k++)
					{
						if (dis > blocked_interval.at(k).first && dis < blocked_interval.at(k).second)
						{
							interval_idx = k;
							break;
						}
					}
					f_in_blocked_interval.at(f) = interval_idx;


					if (interval_idx > -1)
					{
						double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
						weighted_area_in_blocked_interval.at(interval_idx) += weighted_area;
					}
					else
					{
						for (int k = 0; k < exposed_interval.size(); k++)
						{
							if (dis >= exposed_interval.at(k).first && dis <= exposed_interval.at(k).second)
							{
								double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
								weighted_area_in_exposed_interval.at(k) += weighted_area;
								f_in_exposed_interval.at(f) = k;
							}
						}
					}
				}

				dirs_blocked_interval_faces.at(d_idx) = f_in_blocked_interval; // if value = -1, then the face is exposed; if value = -2, the face is cutting interface
				dirs_exposed_interval_faces.at(d_idx) = f_in_exposed_interval; // if value = -1, then the face is blocked; if value = -2, the face is cutting interface

				dirs_blocked_interval_weighted_area.at(d_idx) = weighted_area_in_blocked_interval;
				dirs_exposed_interval_weighted_area.at(d_idx) = weighted_area_in_exposed_interval;


				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info)
				{
					outname = basedir + "/" +
						std::to_string(slice_level) + "_" +
						modelname + "_" +
						std::to_string(model_compo_id) + "_" +
						std::to_string(d_idx) + "_surface_seg.obj";
					std::string mtuname = modelname + "_surface_seg.mtl";
					std::string mtufilename = basedir + "/" + mtuname;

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
						fprintf(mtu_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
						fclose(mtu_file);

						// Create OBJ mesh file
						fprintf(file, "mtllib %s\n", mtuname.c_str());

						// Write V
						for (int i = 0; i < (int)V.rows(); i++)
							fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

						// Write F
						for (int f = 0; f < (int)F.rows(); f++)
						{
							if (F_accessibility(f, d_idx) == 2)
							{
								if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
									fprintf(file, "%s", "usemtl pink\n");
								else
									fprintf(file, "%s", "usemtl red\n");
							}
							else if (f_in_blocked_interval.at(f) > -1)
							{
								fprintf(file, "%s", "usemtl yellow\n");
							}
							else
							{
								fprintf(file, "%s", "usemtl gray\n");
							}

							fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
						}

						fclose(file);
					}
					else
						std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				}

			}
			else
			{
				std::vector<int> f_in_blocked_interval(F.rows(), -1);
				dirs_blocked_interval_faces.at(d_idx) = f_in_blocked_interval;

				printf("Direction %d: All blocked areas are smaller than area epsilon!\n", d_idx);
				dirs_complete.push_back(d_idx);
			}
		}
		else
		{
			std::vector<int> f_in_blocked_interval(F.rows(), -1);
			dirs_blocked_interval_faces.at(d_idx) = f_in_blocked_interval;

			printf("Direction %d: no blocked faces!\n", d_idx);
			dirs_complete.push_back(d_idx);
		}
	}


	double radius = get_mesh_radius(V);
	double weight_surface_area = 0.0;
	for (int f = 0; f < F.rows(); f++)
	{
		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		weight_surface_area += weighted_area;
	}


	if (dirs_complete.size() > 0)
	{
		if (dirs_complete.size() == 1)
		{
			printf("\nDirection %d has no occluded parts! Choose this direction!\n", dirs_complete.at(0));
			return dirs_complete.at(0);
		}
		else
		{
			// Get the direction with less slices
			int best_d = -1;
			double best_num_slice_term = 1000.0;
			for (int i = 0; i < dirs_complete.size(); i++)
			{
				int idx = dirs_complete.at(i);
				double dir_length = std::abs((dir_far_hit_pos.at(idx) - dir_near_hit_pos.at(idx)).dot(dirs.at(idx)));

				double num_slice_term = dir_length / (2.0 * radius);

				if (num_slice_term < best_num_slice_term)
				{
					best_d = dirs_complete.at(i);
					best_num_slice_term = num_slice_term;
				}
			}

			printf("\nDirection %d has no occluded parts and least slices! Choose this direction!\n", best_d);
			return best_d;
		}
	}
	else
	{
		// Compute and rank the cost
		std::string dir_filename = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(model_compo_id) + "_dir_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			double area_weight_occluded = 0.0;

			for (int k = 0; k < dirs_exposed_interval_weighted_area.at(d_idx).size(); k++)
			{
				area_weight_occluded += dirs_exposed_interval_weighted_area.at(d_idx).at(k);
			}

			double dir_length = (dir_far_hit_pos.at(d_idx) - dir_near_hit_pos.at(d_idx)).norm();
			double num_slice_term = dir_length / (2 * radius);

			double area_term = 1.0 - (area_weight_occluded / weight_surface_area);

			double dis_term_weight = 0.1;
			double area_term_weight = 0.9;

			double cost = dis_term_weight * num_slice_term + area_term_weight * area_term;

			if (print_debug_info)
			{
				fprintf(dir_file, 
					"dir %d: cost = %f; (M/2R) = %f; area term = %f; weighted occluded area (in interval) = %f; actually inaccessible area = %f\n",
					d_idx,
					cost,
					num_slice_term,
					area_term,
					area_weight_occluded,
					inaccessible_area.at(d_idx));
			}

			std::pair<int, double> a_dir_cost(d_idx, cost);
			dirs_cost_set.insert(a_dir_cost);
		}

		ranked_dir_cost.resize(dirs_cost_set.size());
		int idx = 0;
		fprintf(dir_file, "\nRanked dirs: \n");
		for (std::pair<int, double> elem : dirs_cost_set)
		{
			ranked_dir_cost.at(idx) = elem;
			fprintf(dir_file, "%d: dir %d - cost %f\n", idx, elem.first, elem.second);
			idx++;
		}

		fclose(dir_file);

		return -1;
	}
}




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
	std::string modelname)
{

	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct1 = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second < elem2.second;
	};


	std::multiset<std::pair<int, double>, decltype(compFunct1)> dirs_cost_set(compFunct1);

	dirs_dropped_blocked_faces.resize(dirs.size());

	std::vector<double> dirs_weighted_blocked_area(dirs.size());

	// Record the directions that have no blocked area
	std::vector<int> dirs_complete;

	// area of only the faces that are inaccessible
	std::vector<double> inaccessible_area(dirs.size(), 0.0);

	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		Eigen::VectorXi accessibility = F_accessibility.col(d_idx);
		Eigen::Vector3d dir = dirs.at(d_idx);

		std::vector<int> dropped_blocked_faces;
		std::vector<int> half_dropped_blocked_faces;

		// Get the blocked faces
		double blocked_area = 0.0;
		std::vector<int> blocked_F;
		blocked_F.clear();
		for (int f = 0; f < accessibility.rows(); f++)
		{
			if (accessibility(f) == 2)
			{
				blocked_F.push_back(f);
				blocked_area += (0.5 * F_areas(f));
			}
		}
		inaccessible_area.at(d_idx) = blocked_area;


		double weighted_blocked_area = 0.0;
		double dropped_weighted_blocked_area = 0.0;

		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi blocked_F_matrix;
			blocked_F_matrix.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				blocked_F_matrix.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(blocked_F_matrix, blocked_components);

			int n_components = blocked_components.maxCoeff() + 1;


			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_face_ids;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_face_ids.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < blocked_F_matrix.rows(); i++)
			{
				int c_idx = blocked_components[i];
				blocked_component_faces.at(c_idx).push_back(blocked_F_matrix.row(i));
				blocked_component_face_ids.at(c_idx).push_back(blocked_F.at(i));
				blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
			}


			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> face_ids = blocked_component_face_ids.at(comp);

				double area = blocked_component_area.at(comp);
				if (area > area_tolerance)
				{
					// If blocked arae is above area_tolerance

					for (int f = 0; f < faces.size(); f++)
					{
						int f_idx = face_ids.at(f);

						double weighted_area = 0.5 * F_areas(f_idx) * std::max(face_num_non_accessible_dirs.at(f_idx) / avg_dir_count, 1.0);
						weighted_blocked_area += weighted_area;
					}
				}
				else
				{
					// Blocked face area is too small to consider
					// Drop those faces

					for (int f = 0; f < face_ids.size(); f++)
					{
						int f_idx = face_ids.at(f);

						dropped_blocked_faces.push_back(f_idx);

						double weighted_area = 0.5 * F_areas(f_idx) * std::max(face_num_non_accessible_dirs.at(f_idx) / avg_dir_count, 1.0);
						dropped_weighted_blocked_area += weighted_area;
					}
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			if (weighted_blocked_area == 0)
			{
				printf("Direction %d: All blocked areas are smaller than area epsilon!\n", d_idx);
				dirs_complete.push_back(d_idx);

				dirs_weighted_blocked_area.at(d_idx) = dropped_weighted_blocked_area;
			}
			else
			{

				dirs_weighted_blocked_area.at(d_idx) = weighted_blocked_area;

				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info)
				{
					outname = basedir + "/" +
						std::to_string(slice_level) + "_" +
						modelname + "_" +
						std::to_string(model_compo_id) + "_" +
						std::to_string(d_idx) + "_surface_seg.obj";
					std::string mtuname = modelname + "_surface_seg.mtl";
					std::string mtufilename = basedir + "/" + mtuname;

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
						fprintf(mtu_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
						fclose(mtu_file);

						// Create OBJ mesh file
						fprintf(file, "mtllib %s\n", mtuname.c_str());

						// Write V
						for (int i = 0; i < (int)V.rows(); i++)
							fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

						// Write F
						for (int f = 0; f < (int)F.rows(); f++)
						{
							if (F_accessibility(f, d_idx) == 2)
							{
								if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
									fprintf(file, "%s", "usemtl pink\n");
								else
									fprintf(file, "%s", "usemtl red\n");
							}
							else
							{
								fprintf(file, "%s", "usemtl gray\n");
							}

							fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
						}

						fclose(file);
					}
					else
						std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				}

			}
		}
		else
		{
			// If there is no blocked faces	

			printf("Direction %d: no blocked faces!\n", d_idx);
			dirs_complete.push_back(d_idx);

			dirs_weighted_blocked_area.at(d_idx) = 0;
		}
	}


	double radius = get_mesh_radius(V);
	double weighted_surface_area = 0.0;
	for (int f = 0; f < F.rows(); f++)
	{
		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		weighted_surface_area += weighted_area;
	}


	if (dirs_complete.size() > 0)
	{
		if (dirs_complete.size() == 1)
		{
			printf("\nDirection %d has no occluded parts! Choose this direction!\n", dirs_complete.at(0));
			return dirs_complete.at(0);
		}
		else
		{
			// Get the direction with less slices
			int best_d = -1;
			
			//double best_num_slice_term = 1000.0;

			double best_dropped_weighted_area = 1000000.0;

			for (int i = 0; i < dirs_complete.size(); i++)
			{
				int idx = dirs_complete.at(i);

				double dropped_weighted_blocked_area = dirs_weighted_blocked_area.at(idx);
				if (dropped_weighted_blocked_area < best_dropped_weighted_area)
				{
					best_d = idx;
					best_dropped_weighted_area = dropped_weighted_blocked_area;
				}
				else if (dropped_weighted_blocked_area == best_dropped_weighted_area)
				{
					double best_dir_length = std::abs((dir_far_hit_pos.at(best_d) - dir_near_hit_pos.at(idx)).dot(dirs.at(best_d)));
					double best_num_slice_term = best_dir_length / (2.0 * radius);

					double dir_length = std::abs((dir_far_hit_pos.at(idx) - dir_near_hit_pos.at(idx)).dot(dirs.at(idx)));
					double num_slice_term = dir_length / (2.0 * radius);

					if (num_slice_term < best_num_slice_term)
					{
						best_d = dirs_complete.at(i);
					}
				}
			}

			printf("\nDirection %d has no occluded parts and least slices! Choose this direction!\n", best_d);
			return best_d;
		}
	}
	else
	{
		// Compute and rank the cost
		std::string dir_filename = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(model_compo_id) + "_dir_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			double dir_length = (dir_far_hit_pos.at(d_idx) - dir_near_hit_pos.at(d_idx)).norm();
			double num_slice_term = dir_length / (2 * radius);

			double blocked_weighted_area = dirs_weighted_blocked_area.at(d_idx);
			double area_term = blocked_weighted_area / weighted_surface_area;

			double dis_term_weight = 0.1;
			double area_term_weight = 0.9;

			//double cost = dis_term_weight * num_slice_term + area_term_weight * area_term;
			double cost = area_term;

			if (print_debug_info)
			{
				fprintf(dir_file,
					"dir %d: cost = %f; (M/2R) = %f; area term = %f; weighted blocked area = %f; actually blocked area = %f\n",
					d_idx,
					cost,
					num_slice_term,
					area_term,
					blocked_weighted_area,
					inaccessible_area.at(d_idx));
			}

			std::pair<int, double> a_dir_cost(d_idx, cost);
			dirs_cost_set.insert(a_dir_cost);
		}

		ranked_dir_cost.resize(dirs_cost_set.size());
		int idx = 0;
		fprintf(dir_file, "\nRanked dirs: \n");
		for (std::pair<int, double> elem : dirs_cost_set)
		{
			ranked_dir_cost.at(idx) = elem;
			fprintf(dir_file, "%d: dir %d - cost %f\n", idx, elem.first, elem.second);
			idx++;
		}

		fclose(dir_file);

		return -1;
	}
}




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
	std::vector<int> & faces_labeled_dir)
{
	// Initialize
	sorted_dirs_by_faces.clear();

	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F, TTA, TTiA);

	// Store the labels for each face
	faces_labeled_dir.resize(F.rows(), -1);

	try
	{
		//std::cout << "Constructing neighbors..." << std::endl;

		int n_nodes = F.rows();
		int n_labels = dirs.size();
		GCoptimizationGeneralGraph *gc = new GCoptimizationGeneralGraph(n_nodes, n_labels);

		for (int f = 0; f < TTA.rows(); f++)
		{
			for (int i = 0; i < 3; i++)
			{
				int neigh_f = TTA(f, i);
				if (neigh_f != -1)
				{
					gc->setNeighbors(f, neigh_f);
					for (int j = 0; j < 3; j++)
					{
						if (TTA(neigh_f, j) == f)
								TTA(neigh_f, j) = -1;
					}
				}
			}
		}


		std::vector<double> close_costs(n_labels, 0.0);   // disable close cost

		std::vector<double> costs(n_labels);
		for (int i = 0; i < ranked_dirs_cost.size(); i++)
		{
			//printf("dir %d: cost %f\n", ranked_dirs_cost.at(i).first, ranked_dirs_cost.at(i).second);
			costs.at(ranked_dirs_cost.at(i).first) = ranked_dirs_cost.at(i).second;
		}

		//std::cout << "\nAssign unary cost..." << std::endl;
		// Set data terms
		for (int label = 0; label < n_labels; label++)
		{
			std::vector<int> is_in_blocked_interval = faces_in_blocked_interval.at(label);
			for (int f = 0; f < F.rows(); f++)
			{
				double cost = 0.0;
				if (is_in_blocked_interval.at(f) > -1)
				{
					if (F_accessibility(f, label) == 2)
						cost = 10000.0;
					else
						cost = 10.0 * (costs.at(label) + close_costs.at(label));

					//if (close_costs.at(label) != 0.0)
						//printf("close cost: %f\n", close_costs.at(label));
				}
				else
				{
					cost = costs.at(label) + close_costs.at(label);

					//if (close_costs.at(label) != 0.0)
						//printf("close cost: %f\n", close_costs.at(label));
				}

				gc->setDataCost(f, label, cost);
			}
		}
		//std::cout << "\nAssign binary cost...\n" << std::endl;

		// The default smooth cost: if label_i == label_j, cost = 0; otherwise, cost = 1
		// Smooth cost
		SmoothData data(dirs);
		gc->setSmoothCost(&s_smooth_func, (void*)&data);


		// Solve the graph cut problem
		double energy = gc->swap(-1);
		//std::cout << "graph cut energy: " << energy << std::endl;

		// Get the labels for each face
		for (int t = 0; t < F.rows(); t++)
			faces_labeled_dir.at(t) = gc->whatLabel(t);
	}
	catch (GCException e)
	{
		std::cout << "\n\n!!!GRAPH-CUT EXCEPTION!!!\nCheck logfile\n\n" << std::endl;
		e.Report();
	}


	// Find the unique labels
	std::unordered_map<int, int> num_faces_per_label;    //<label, #faces> pair
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		if (num_faces_per_label.find(label) != num_faces_per_label.end())
			num_faces_per_label.at(label) += 1;
		else
			num_faces_per_label.insert(std::pair<int, int>(label, 1));
	}


	// Sort the labels by faces
	std::map<int, int> idx_map;
	std::vector<std::pair<int, int>> sorted_labels;
	std::vector<int> dirs_idx_gc;

	for (std::pair<int, int> a_pair : num_faces_per_label)
	{
		//printf("label %d: %d faces\n", a_pair.first, a_pair.second);
		sorted_labels.push_back(std::pair<int, int>(a_pair.first, a_pair.second));

		dirs_idx_gc.push_back(a_pair.first);
	}

	simple_export_to_OBJ_GC(dirs_idx_gc, basedir, modelname, V, F, dirs, faces_labeled_dir);

	std::sort(sorted_labels.begin(), sorted_labels.end(), [=](std::pair<int, int>& a, std::pair<int, int>& b)
	{
		return a.second > b.second;
	});

	// Store faces
	for (std::pair<int, int> a_pair : sorted_labels)
	{
		std::vector<int> faces;
		sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(a_pair.first, faces));

		idx_map.insert(std::pair<int, int>(a_pair.first, sorted_dirs_by_faces.size() - 1));
	}
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		printf("%d\n", label);

		int idx = idx_map.at(label);
		sorted_dirs_by_faces.at(idx).second.push_back(i);
	}
}





void labeling_new_simple(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::string basedir,
	std::string modelname,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir)
{
	// Initialize
	sorted_dirs_by_faces.clear();

	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F, TTA, TTiA);

	// Store the labels for each face
	faces_labeled_dir.resize(F.rows(), -1);

	try
	{
		//std::cout << "Constructing neighbors..." << std::endl;

		int n_nodes = F.rows();
		int n_labels = dirs.size();
		GCoptimizationGeneralGraph *gc = new GCoptimizationGeneralGraph(n_nodes, n_labels);

		for (int f = 0; f < TTA.rows(); f++)
		{
			for (int i = 0; i < 3; i++)
			{
				int neigh_f = TTA(f, i);
				if (neigh_f != -1)
				{
					gc->setNeighbors(f, neigh_f);
					for (int j = 0; j < 3; j++)
					{
						if (TTA(neigh_f, j) == f)
							TTA(neigh_f, j) = -1;
					}
				}
			}
		}


		std::vector<double> costs(n_labels);
		for (int i = 0; i < ranked_dirs_cost.size(); i++)
		{
			//printf("dir %d: cost %f\n", ranked_dirs_cost.at(i).first, ranked_dirs_cost.at(i).second);
			costs.at(ranked_dirs_cost.at(i).first) = ranked_dirs_cost.at(i).second;
		}

		//std::cout << "\nAssign unary cost..." << std::endl;
		// Set data terms
		for (int label = 0; label < n_labels; label++)
		{
			for (int f = 0; f < F.rows(); f++)
			{
				double cost = 0.0;

				if (F_accessibility(f, label) == 2)
				{
					cost = 10000.0;
				}
				else
				{
					cost = costs.at(label);
				}

				gc->setDataCost(f, label, cost);
			}
		}
		//std::cout << "\nAssign binary cost...\n" << std::endl;

		// The default smooth cost: if label_i == label_j, cost = 0; otherwise, cost = 1
		// Smooth cost
		SmoothData data(dirs);
		gc->setSmoothCost(&s_smooth_func_simple, (void*)&data);


		// Solve the graph cut problem
		double energy = gc->swap(-1);
		//std::cout << "graph cut energy: " << energy << std::endl;

		// Get the labels for each face
		for (int t = 0; t < F.rows(); t++)
			faces_labeled_dir.at(t) = gc->whatLabel(t);
	}
	catch (GCException e)
	{
		std::cout << "\n\n!!!GRAPH-CUT EXCEPTION!!!\nCheck logfile\n\n" << std::endl;
		e.Report();
	}


	// Find the unique labels
	std::unordered_map<int, int> num_faces_per_label;    //<label, #faces> pair
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		if (num_faces_per_label.find(label) != num_faces_per_label.end())
			num_faces_per_label.at(label) += 1;
		else
			num_faces_per_label.insert(std::pair<int, int>(label, 1));
	}


	// Sort the labels by faces
	std::map<int, int> idx_map;
	std::vector<std::pair<int, int>> sorted_labels;
	std::vector<int> dirs_idx_gc;

	for (std::pair<int, int> a_pair : num_faces_per_label)
	{
		//printf("label %d: %d faces\n", a_pair.first, a_pair.second);
		sorted_labels.push_back(std::pair<int, int>(a_pair.first, a_pair.second));

		dirs_idx_gc.push_back(a_pair.first);
	}

	simple_export_to_OBJ_GC(dirs_idx_gc, basedir, modelname, V, F, dirs, faces_labeled_dir);

	std::sort(sorted_labels.begin(), sorted_labels.end(), [=](std::pair<int, int>& a, std::pair<int, int>& b)
	{
		return a.second > b.second;
	});

	// Store faces
	for (std::pair<int, int> a_pair : sorted_labels)
	{
		std::vector<int> faces;
		sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(a_pair.first, faces));

		idx_map.insert(std::pair<int, int>(a_pair.first, sorted_dirs_by_faces.size() - 1));
	}
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		//printf("%d\n", label);

		int idx = idx_map.at(label);
		sorted_dirs_by_faces.at(idx).second.push_back(i);
	}
}




void export_to_OBJ_GC(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & faces,
	std::string & basedir,
	std::string & modelname,
	std::string & mtlfile)
{
	FILE *model_file;
	std::string file_name = basedir + "/" + modelname;
	model_file = fopen(file_name.c_str(), "w");

	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int f = 0; f < faces.size(); f++)
	{
		int f_idx = faces.at(f);
		Eigen::VectorXi face = F.row(f_idx);

		int old_v1_idx = face[0];
		int old_v2_idx = face[1];
		int old_v3_idx = face[2];

		Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
		Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
		Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

		if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v1);
			int new_v1_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
		}

		if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v2);
			int new_v2_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
		}

		if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v3);
			int new_v3_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
		}


		Eigen::Vector3i tri;
		tri[0] = old_V_to_new_V.at(old_v1_idx);
		tri[1] = old_V_to_new_V.at(old_v2_idx);
		tri[2] = old_V_to_new_V.at(old_v3_idx);

		Fs.push_back(tri);
	}

	if (model_file)
	{
		fprintf(model_file, "mtllib %s\n", mtlfile.c_str());

		// Write V
		for (int i = 0; i < Vs.size(); i++)
		{
			Eigen::Vector3d v = Vs.at(i);
			fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
		}

		// Write F
		for (int i = 0; i < Fs.size(); i++)
		{
			Eigen::Vector3i f = Fs.at(i);
			fprintf(model_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void export_to_OBJ_dir(
	int dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::string & basedir,
	std::string & modelname,
	std::string & mtlfile)
{
	FILE *model_file;
	std::string file_name = basedir + "/" + modelname;
	model_file = fopen(file_name.c_str(), "w");

	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int f = 0; f < F.rows(); f++)
	{
		if (F_accessibility(f, dir_idx) != 2)
		{
			Eigen::VectorXi face = F.row(f);

			int old_v1_idx = face[0];
			int old_v2_idx = face[1];
			int old_v3_idx = face[2];

			Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
			Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
			Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

			if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v1);
				int new_v1_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
			}

			if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v2);
				int new_v2_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
			}

			if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v3);
				int new_v3_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
			}


			Eigen::Vector3i tri;
			tri[0] = old_V_to_new_V.at(old_v1_idx);
			tri[1] = old_V_to_new_V.at(old_v2_idx);
			tri[2] = old_V_to_new_V.at(old_v3_idx);

			Fs.push_back(tri);
		}
	}

	if (model_file)
	{
		if (!mtlfile.empty())
		{
			fprintf(model_file, "mtllib %s\n", mtlfile.c_str());
		}

		// Write V
		for (int i = 0; i < Vs.size(); i++)
		{
			Eigen::Vector3d v = Vs.at(i);
			fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
		}

		// Write F
		for (int i = 0; i < Fs.size(); i++)
		{
			Eigen::Vector3i f = Fs.at(i);

			if (!mtlfile.empty())
			{
				std::string mtl = "usemtl " + std::to_string(dir_idx) + "\n";
				fprintf(model_file, "%s", mtl);
			}
			fprintf(model_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void check_regions(
	Eigen::MatrixXi & F_accessibility,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<std::pair<int, std::vector<int>>> & new_sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir)
{
	int num_faces = F_accessibility.rows();
	int face_threshold = num_faces * 0.1;

	int end_idx = -1;
	for (int i = 0; i < sorted_dirs_by_faces.size(); i++)
	{
		if (sorted_dirs_by_faces.at(i).second.size() > face_threshold)
		{
			continue;
		}
		else
		{
			end_idx = i;
			break;
		}
	}
	int start_idx = sorted_dirs_by_faces.size() - 1;

	std::vector<int> removed_idx;
	std::vector<std::vector<int>> removed_faces(sorted_dirs_by_faces.size());

	for (int i = start_idx; i > end_idx; i--)
	{
		std::vector<int> faces = sorted_dirs_by_faces.at(i).second;

		int count = 0;
		std::vector<int> is_removed(faces.size(), -1);

		for (int f = 0; f < faces.size(); f++)
		{
			int f_idx = faces.at(f);
			for (int j = 0; j < sorted_dirs_by_faces.size(); j++)
			{
				if (i != j && std::find(removed_idx.begin(), removed_idx.end(), j) == removed_idx.end())
				{
					int dir_idx = sorted_dirs_by_faces.at(j).first;
					if (F_accessibility(f_idx, dir_idx) != 2)
					{
						sorted_dirs_by_faces.at(j).second.push_back(f_idx);

						count += 1;
						is_removed.at(f) = dir_idx;

						break;
					}
				}
			}
		}

		removed_faces.at(i) = is_removed;

		if (count > 0)
		{
			removed_idx.push_back(i);
		}
	}

	for (int i = 0; i < sorted_dirs_by_faces.size(); i++)
	{
		if (std::find(removed_idx.begin(), removed_idx.end(), i) == removed_idx.end())
		{
			int dir_idx = sorted_dirs_by_faces.at(i).first;
			std::vector<int> faces = sorted_dirs_by_faces.at(i).second;
			
			new_sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(dir_idx, faces));
		}
		else
		{
			int dir_idx = sorted_dirs_by_faces.at(i).first;
			std::vector<int> faces = sorted_dirs_by_faces.at(i).second;
			std::vector<int> removed = removed_faces.at(i);

			std::vector<int> new_faces;
			for (int f = 0; f < faces.size(); f++)
			{
				int f_idx = faces.at(f);
				int new_dir_idx = removed.at(f);

				//if (f_idx == 10)
				//{
				//	printf("Stop!Debug!\n");
				//}

				if (new_dir_idx != -1)
				{
					faces_labeled_dir.at(f_idx) = new_dir_idx;
				}
				else
				{
					new_faces.push_back(f_idx);
				}

			}

			if (new_faces.size() > 0)
				new_sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(dir_idx, new_faces));

			printf("    Removed idx: %d (%d faces)\n", dir_idx, (faces.size() - new_faces.size()));
		}
	}
}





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
	std::string modelname)
{

	// Create stock geometry
	Eigen::MatrixXd V_stock;
	Eigen::MatrixXi F_stock;
	create_default_slice_geometry(V_stock, F_stock);


	/// ===========================================================================
	/// Ray tracing
	printf("Occlusion test for entire model for all directions ----------->\n");

	double occlusion_test_thickness = 100000.0;  // No slice thickness limitation
	printf("  Thickness used for occlusion test: %f\n", occlusion_test_thickness);

	Eigen::MatrixXi F_accessibility;
	Eigen::MatrixXd hit_pos_distances;
	Eigen::MatrixXd hit_neg_distances;

	occlusion_test_model(
		dirs,
		V, F, F_areas,
		ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
		F_accessibility, 
		hit_pos_distances, 
		hit_neg_distances);
	printf("  Finish occlusion test!\n\n");


	/// ===========================================================================
	/// Compute cost per dir

	std::vector<int> non_accessible_dirs_per_face;  // record the number of dirs that are not accessible for that face
	double avg_non_accessible_dirs = get_num_dir_face(F_accessibility,
													  dirs,
													  non_accessible_dirs_per_face,
													  V, F,
													  basedir, modelname);

	// Get weighted area
	printf("Compute cost per direction ----------->\n");

	std::vector<Eigen::Matrix3d> dir_rotations(dirs.size());
	std::vector<Eigen::Vector3d> dir_near_hit_pos(dirs.size());
	std::vector<Eigen::Vector3d> dir_far_hit_pos(dirs.size());

	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);
		Eigen::VectorXi accessibility = F_accessibility.col(d_i);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
		Eigen::Vector3d near_hit_pos;
		Eigen::Vector3d far_hit_pos;


		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}


		Eigen::MatrixXd V_normal;
		Eigen::MatrixXd F_normal;
		igl::per_face_normals_stable(V, F, F_normal);
		compute_vertex_normal(V, F, F_areas, F_normal, V_normal);

		// Get translation
		// Translate to the start point
		// Choose one of the corners as the start point
		int move_dir;
		Eigen::Vector3d trans_near, trans_far;
		trans_near = Eigen::Vector3d::Zero();
		trans_far = Eigen::Vector3d::Zero();

		double padding = 10.0;

		if (dir.x() >= 0 && dir.y() >= 0 && dir.z() >= 0)
		{
			trans_near.x() = -padding;
			trans_near.y() = -padding;
			trans_near.z() = -padding;

			trans_far.x() = model_size + padding;
			trans_far.y() = model_size + padding;
			trans_far.z() = model_size + padding;
		}
		else if (dir.x() >= 0 && dir.y() >= 0 && dir.z() < 0)
		{
			trans_near.x() = -padding;
			trans_near.y() = -padding;
			trans_near.z() = model_size + padding;

			trans_far.x() = model_size + padding;
			trans_far.y() = model_size + padding;
			trans_far.z() = -padding;
		}
		else if (dir.x() >= 0 && dir.y() < 0 && dir.z() >= 0)
		{
			trans_near.x() = -padding;
			trans_near.y() = model_size + padding;
			trans_near.z() = -padding;

			trans_far.x() = model_size + padding;
			trans_far.y() = -padding;
			trans_far.z() = model_size + padding;
		}
		else if (dir.x() >= 0 && dir.y() < 0 && dir.z() < 0)
		{
			trans_near.x() = -padding;
			trans_near.y() = model_size + padding;
			trans_near.z() = model_size + padding;

			trans_far.x() = model_size + padding;
			trans_far.y() = -padding;
			trans_far.z() = -padding;
		}
		else if (dir.x() < 0 && dir.y() >= 0 && dir.z() >= 0)
		{
			trans_near.x() = model_size + padding;
			trans_near.y() = -padding;
			trans_near.z() = -padding;

			trans_far.x() = -padding;
			trans_far.y() = model_size + padding;
			trans_far.z() = model_size + padding;
		}
		else if (dir.x() < 0 && dir.y() >= 0 && dir.z() < 0)
		{
			trans_near.x() = model_size + padding;
			trans_near.y() = -padding;
			trans_near.z() = model_size + padding;

			trans_far.x() = -padding;
			trans_far.y() = model_size + padding;
			trans_far.z() = -padding;
		}
		else if (dir.x() < 0 && dir.y() < 0 && dir.z() >= 0)
		{
			trans_near.x() = model_size + padding;
			trans_near.y() = model_size + padding;
			trans_near.z() = -padding;

			trans_far.x() = -padding;
			trans_far.y() = -padding;
			trans_far.z() = model_size + padding;
		}
		else if (dir.x() < 0 && dir.y() < 0 && dir.z() < 0)
		{
			trans_near.x() = model_size + padding;
			trans_near.y() = model_size + padding;
			trans_near.z() = model_size + padding;

			trans_far.x() = -padding;
			trans_far.y() = -padding;
			trans_far.z() = -padding;
		}

		// First move to the near bb-box corner
		// Find the translation near
		Eigen::MatrixXd current_stock_V = V_stock * rotation;
		current_stock_V = current_stock_V.rowwise() + trans_near.transpose();

		// Find the t of the first hit
		int closest_near_hit_v_idx = -1;
		double t = ray_intersect_mesh_embree1(V, V_normal, dir, current_stock_V, F_stock, closest_near_hit_v_idx);
		if (t > 0 && t < 1000000.0)
		{
			near_hit_pos = V.row(closest_near_hit_v_idx);
		}
		else
		{
			//std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
			exit(1);
		}


		// Second move to the far bb-box corner
		// Find the translation far
		current_stock_V = V_stock * rotation;
		current_stock_V = current_stock_V.rowwise() + trans_far.transpose();

		// Find the t of the fist hit
		int closest_far_hit_v_idx = -1;
		Eigen::Vector3d dir_reverse = -1.0 * dir;
		t = ray_intersect_mesh_embree1(V, V_normal, dir_reverse, current_stock_V, F_stock, closest_far_hit_v_idx);
		if (t > 0 && t < 1000000.0)
		{
			far_hit_pos = V.row(closest_far_hit_v_idx);
		}
		else
		{
			//std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
			exit(1);
		}

		dir_rotations.at(d_i) = rotation;
		dir_near_hit_pos.at(d_i) = near_hit_pos;
		dir_far_hit_pos.at(d_i) = far_hit_pos;
	}


	std::vector<std::pair<int, double>> ranked_dirs_cost;

	//std::vector<std::vector<std::pair<double, double>>> dirs_blocked_interval;
	//std::vector<std::vector<double>> dirs_blocked_interval_weighted_area;
	//std::vector<std::vector<int>> dirs_blocked_interval_faces;
	//
	//std::vector<std::vector<std::pair<double, double>>> dirs_exposed_interval;
	//std::vector<std::vector<double>> dirs_exposed_interval_weighted_area;
	//std::vector<std::vector<int>> dirs_exposed_interval_faces;

	std::vector<std::vector<int>> dirs_dropped_blocked_faces;


	// chosen direction is completely accessible from some directions
	std::string modelname_dir = modelname + "_dir";
	int chosen_dir_idx = get_dirs_cost_simple(
		V, F, F_areas, F_accessibility,
		dirs,
		non_accessible_dirs_per_face,
		dir_near_hit_pos,
		dir_far_hit_pos,
		ranked_dirs_cost,
		dirs_dropped_blocked_faces,
		area_tolerance,
		avg_non_accessible_dirs,
		slice_level, model_compo_id,
		debug_basedir, modelname_dir);
	printf("  Finish computing cost per dir!\n\n");


	/// ===========================================================================
	/// Graphcut

	// If the part is not occluded, finish
	if (chosen_dir_idx > -1)
	{
		// Export the direction
		Eigen::Vector3d chosen_dir = dirs.at(chosen_dir_idx);

		std::string outfile = basedir + "/" + modelname + "_dir_" + std::to_string(chosen_dir_idx) + ".obj";
		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
		
		Eigen::Matrix3d rot = dir_rotations.at(chosen_dir_idx);
		//Eigen::MatrixXd V_rotated = V * rot;
		//igl::writeOBJ(outfile, V_rotated, F);

		Eigen::MatrixXd scaled_V = (1.0 / 75.0) * V;

		Eigen::Vector3d bb_max = scaled_V.colwise().maxCoeff();
		Eigen::Vector3d center = bb_max / 2.0;

		Eigen::MatrixXd center_V = scaled_V.rowwise() - center.transpose();

		Eigen::MatrixXd rotated_V = (rot * center_V.transpose()).transpose();
		igl::writeOBJ(outfile, rotated_V, F);

		FILE *f = fopen(dirfile.c_str(), "w");
		fprintf(f, "dir\n");
		fprintf(f, "%f %f %f\n", chosen_dir.x(), chosen_dir.y(), chosen_dir.z());
		fclose(f);
	}
	else
	{
		printf("Labeling ----------->\n");

		std::vector<std::pair<int, std::vector<int>>> sorted_dirs_by_faces;
		std::vector<int> faces_labeled_dir;

		std::string outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id);
		labeling_new_simple(
			V, F, F_accessibility,
			dirs,
			ranked_dirs_cost,
			debug_basedir, outname_prefix,
			sorted_dirs_by_faces,
			faces_labeled_dir);
		printf("  Finish labeling!\n\n");


		printf("Merging ----------->\n");
		std::vector<std::pair<int, std::vector<int>>> new_sorted_dirs_by_faces;
		check_regions(
			F_accessibility,
			sorted_dirs_by_faces,
			new_sorted_dirs_by_faces,
			faces_labeled_dir);
		
		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new";
		std::vector<int> dirs_idx_gc;
		for (std::pair<int, std::vector<int>> a_pair : new_sorted_dirs_by_faces)
		{
			dirs_idx_gc.push_back(a_pair.first);
		}
		simple_export_to_OBJ_GC(dirs_idx_gc, basedir, outname_prefix, V, F, dirs, faces_labeled_dir);
		printf("  Finish merging!\n\n");


		// Export
		std::string mtlfile = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new.mtl";

		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
		FILE *f = fopen(dirfile.c_str(), "w");

		for (int i = 0; i < new_sorted_dirs_by_faces.size(); i++)
		{
			int dir_idx = new_sorted_dirs_by_faces.at(i).first;

			std::vector<int> faces = new_sorted_dirs_by_faces.at(i).second;

			Eigen::Vector3d dir = dirs.at(dir_idx);
			fprintf(f, "dir %d: %f %f %f\n", dir_idx, dir.x(), dir.y(), dir.z());

			Eigen::Matrix3d rot = dir_rotations.at(dir_idx);

			std::string partfilename = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned.obj";
			std::string partfilename2 = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + ".obj";
			
			Eigen::MatrixXd scaled_V = (1.0 / 75.0) * V;

			Eigen::Vector3d bb_max = scaled_V.colwise().maxCoeff();
			Eigen::Vector3d center = bb_max / 2.0;

			Eigen::MatrixXd center_V = scaled_V.rowwise() - center.transpose();

			Eigen::MatrixXd rotatedV = (rot * center_V.transpose()).transpose();
			//export_to_OBJ_GC(rotatedV, F, faces, basedir, partfilename);

			export_to_OBJ_dir(dir_idx, rotatedV, F, F_accessibility, basedir, partfilename, mtlfile);
			export_to_OBJ_dir(dir_idx, center_V, F, F_accessibility, basedir, partfilename2, mtlfile);


			// Fill holes
			Eigen::MatrixXd new_V;
			Eigen::MatrixXi new_F;
			fill_holes(dir_idx, rotatedV, F, F_accessibility, new_V, new_F, basedir, modelname);

			Eigen::Vector3d new_bb_min = new_V.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = new_V.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			std::string bbfile = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_filled_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fclose(bbf);

			std::string fillfilename = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_filled.obj";
			igl::writeOBJ(fillfilename, new_V, new_F);
		}

		fclose(f);


		// Check if the other two directions are convered
		std::vector<int> left_faces;
		for (int i = 1; i < new_sorted_dirs_by_faces.size(); i++)
		{
			std::vector<int>faces = new_sorted_dirs_by_faces.at(i).second;
			for (int f = 0; f < faces.size(); f++)
			{
				left_faces.push_back(faces.at(f));
			}
		}
		printf("left faces: %d\n", left_faces.size());

		std::vector<int> nonblocked_dirs;
		for (int i = 0; i < dirs.size(); i++)
		{
			bool isblocked = false;
			for (int f = 0; f < left_faces.size(); f++)
			{
				int f_idx = left_faces.at(f);
				if (F_accessibility(f_idx, i) == 2)
				{
					// blocked
					isblocked = true;
					break;
				}
			}

			if (!isblocked)
			{
				nonblocked_dirs.push_back(i);
			}
		}
		printf("non blocked dirs: %d\n", nonblocked_dirs.size());		
	}
}



void fill_holes(
	int dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new,
	std::string & basedir,
	std::string & modelname)
{

	// Identify holes
	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int f = 0; f < F.rows(); f++)
	{
		if (F_accessibility(f, dir_idx) != 2)
		{
			Eigen::VectorXi face = F.row(f);

			int old_v1_idx = face[0];
			int old_v2_idx = face[1];
			int old_v3_idx = face[2];

			Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
			Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
			Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

			if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v1);
				int new_v1_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
			}

			if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v2);
				int new_v2_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
			}

			if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v3);
				int new_v3_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
			}


			Eigen::Vector3i tri;
			tri[0] = old_V_to_new_V.at(old_v1_idx);
			tri[1] = old_V_to_new_V.at(old_v2_idx);
			tri[2] = old_V_to_new_V.at(old_v3_idx);

			Fs.push_back(tri);
		}
	}

	V_new.resize(Vs.size(), 3);

	Eigen::MatrixXi new_F;

	new_F.resize(Fs.size(), 3);
	for (int i = 0; i < Vs.size(); i++)
	{
		Eigen::Vector3d vertex = Vs.at(i);
		V_new.row(i) = vertex;
	}
	for (int i = 0; i < Fs.size(); i++)
	{
		Eigen::Vector3i face = Fs.at(i);
		new_F.row(i) = face;
	}


	std::vector<Eigen::Vector3i> all_hole_Fs;

	std::vector<std::vector<int>> hole_loops;
	igl::boundary_loop(new_F, hole_loops);

	for (int h = 0; h < hole_loops.size(); h++)
	{
		std::vector<int> hole_vertices = hole_loops.at(h);
		printf("hole #%d: %d vertices\n", h, hole_vertices.size());

		if (hole_vertices.size() < 3)
			continue;

		bool is_filled = false;
		std::vector<Eigen::Vector3i> hole_Fs;
		is_filled = fill_hole(V_new, hole_vertices, hole_Fs);
		
		if (!is_filled)
			continue;

		// Export boundary points
		std::string pointfilename = modelname + "_dir_" + std::to_string(dir_idx) + "_hole_" + std::to_string(h) + "_points.obj";
		//export_points(V_new, hole_vertices, basedir, pointfilename);

		// Export the hole
		std::string filename = modelname + "_dir_" + std::to_string(dir_idx) + "_hole_" + std::to_string(h) + ".obj";
		//export_to_OBJ_simple(V_new, hole_vertices, hole_Fs, basedir, filename);

		for (int f = 0; f < hole_Fs.size(); f++)
		{
			all_hole_Fs.push_back(hole_Fs.at(f));
		}
	}

	int number_F = Fs.size() + all_hole_Fs.size();
	printf("hole faces: %d\n", all_hole_Fs.size());
	printf("total faces: %d\n", number_F);

	F_new.resize(number_F, 3);

	int cur_f_idx = 0;
	for (int i = 0; i < Fs.size(); i++)
	{
		Eigen::Vector3i face = Fs.at(i);
		F_new.row(cur_f_idx) = face;
		cur_f_idx += 1;
	}
	for (int i = 0; i < all_hole_Fs.size(); i++)
	{
		Eigen::Vector3i face = all_hole_Fs.at(i);
		//std::cout << face << std::endl;
		F_new.row(cur_f_idx) = face;
		cur_f_idx += 1;
	}
}



bool fill_hole(
	Eigen::MatrixXd & V,
	std::vector<int> & boundary_points,
	std::vector<Eigen::Vector3i> & new_Fs)
{
	// z-axis(0, 0, 1) is the ray direction
	// divide the boundary base on y-axis(0, 1, 0)

	// find boundary points
	double y_start_dis = 10000.0;
	double y_end_dis = -10000.0;

	int y_start_v_idx = -1;
	int y_end_v_idx = -1;

	double x_start_dis = 10000.0;
	double x_end_dis = -10000.0;

	int x_start_v_idx = -1;
	int x_end_v_idx = -1;

	Eigen::Vector3d origin(0, 0, 0);
	Eigen::Vector3d y_axis(0, 1, 0);
	Eigen::Vector3d x_axis(1, 0, 0);

	for (int v = 0; v < boundary_points.size(); v++)
	{
		int v_idx = boundary_points.at(v);
		Eigen::Vector3d point = V.row(v_idx);

		Eigen::Vector3d dis_vec = point - origin;
		
		double y_distance = dis_vec.dot(y_axis);
		double x_distance = dis_vec.dot(x_axis);

		if (y_distance < y_start_dis)
		{
			y_start_dis = y_distance;
			y_start_v_idx = v;
		}

		if (y_distance > y_end_dis)
		{
			y_end_dis = y_distance;
			y_end_v_idx = v;
		}

		if (x_distance < x_start_dis)
		{
			x_start_dis = x_distance;
			x_start_v_idx = v;
		}

		if (x_distance > x_end_dis)
		{
			x_end_dis = x_distance;
			x_end_v_idx = v;
		}
	}

	int start_v_idx = -1;
	int end_v_idx = -1;
	
	double y_dis = y_end_dis - y_start_dis;
	double x_dis = x_end_dis - x_start_dis;
	if (x_dis < y_dis)
	{
		start_v_idx = y_start_v_idx;
		end_v_idx = y_end_v_idx;
	}
	else
	{
		start_v_idx = x_start_v_idx;
		end_v_idx = x_end_v_idx;
	}


	std::vector<int> sideA;
	std::vector<int> sideB;

	int cur_v_idx = start_v_idx;
	while (cur_v_idx != end_v_idx)
	{
		sideA.push_back(boundary_points.at(cur_v_idx));
		cur_v_idx += 1;
		if (cur_v_idx >= boundary_points.size())
		{
			cur_v_idx = cur_v_idx % boundary_points.size();
		}
	}

	cur_v_idx = end_v_idx;
	while (cur_v_idx != start_v_idx)
	{
		sideB.push_back(boundary_points.at(cur_v_idx));
		cur_v_idx += 1;
		if (cur_v_idx >= boundary_points.size())
		{
			cur_v_idx = cur_v_idx % boundary_points.size();
		}
	}
	printf("sideA size: %d\n", sideA.size());
	printf("sideB size: %d\n", sideB.size());

	if (sideA.size() == 0 || sideB.size() == 0)
		return false;


	for (int a_idx = 0; a_idx < sideA.size(); a_idx++)
	{
		int a_v_idx = sideA.at(a_idx);
		Eigen::Vector3d a_point = V.row(a_v_idx);
		Eigen::Vector3d a_vec = a_point - origin;

		double closest_angle = -1000.0;
		int closest_idx = -1;

		for (int b_idx = 0; b_idx < sideB.size(); b_idx++)
		{
			int b_v_idx = sideB.at(b_idx);
			Eigen::Vector3d b_point = V.row(b_v_idx);
			Eigen::Vector3d b_vec = b_point - origin;

			double y_distance = a_vec.dot(b_vec);

		}
	}


	int b_idx = sideB.size() - 1;
	for (int a_idx = 0; a_idx < sideA.size() - 1; a_idx++)
	{
		int v1 = sideA.at(a_idx);
		int v2 = sideA.at(a_idx + 1);

		if (b_idx == 0)
		{
			int v3 = sideB.at(b_idx);
			Eigen::Vector3i f(v1, v3, v2);

			new_Fs.push_back(f);
		}
		else
		{
			int v3 = sideB.at(b_idx);
			int v4 = sideB.at(b_idx - 1);

			Eigen::Vector3i f1(v1, v3, v4);
			Eigen::Vector3i f2(v1, v4, v2);

			new_Fs.push_back(f1);
			new_Fs.push_back(f2);
		}

		if (b_idx > 0)
		{
			b_idx -= 1;
		}
	}

	if (b_idx > 0)
	{
		int a_idx = sideA.size() - 1;
		for (; b_idx > 0; b_idx--)
		{
			int v1 = sideA.at(a_idx);

			int v2 = sideB.at(b_idx);
			int v3 = sideB.at(b_idx - 1);

			Eigen::Vector3i f(v1, v2, v3);
			new_Fs.push_back(f);
		}
	}

	return true;
}



void export_to_OBJ_simple(
	Eigen::MatrixXd & V,
	std::vector<int> &vertices,
	std::vector<Eigen::Vector3i> &faces,
	std::string & basedir,
	std::string & modelname)
{

	FILE *model_file;
	std::string file_name = basedir + "/" + modelname;
	model_file = fopen(file_name.c_str(), "w");

	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int i = 0; i < vertices.size(); i++)
	{
		int old_v_idx = vertices.at(i);

		Eigen::Vector3d v = V.row(old_v_idx).transpose();

		if (old_V_to_new_V.find(old_v_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v);
			int new_v_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v_idx, new_v_idx));
		}
	}

	for (int i = 0; i < faces.size(); i++)
	{
		Eigen::Vector3i face = faces.at(i);

		int old_v1_idx = face[0];
		int old_v2_idx = face[1];
		int old_v3_idx = face[2];
		

		Eigen::Vector3i tri;
		tri[0] = old_V_to_new_V.at(old_v1_idx);
		tri[1] = old_V_to_new_V.at(old_v2_idx);
		tri[2] = old_V_to_new_V.at(old_v3_idx);

		Fs.push_back(tri);
	}

	if (model_file)
	{
		// Write V
		for (int i = 0; i < Vs.size(); i++)
		{
			Eigen::Vector3d v = Vs.at(i);
			fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
		}

		// Write F
		for (int i = 0; i < Fs.size(); i++)
		{
			Eigen::Vector3i f = Fs.at(i);
			fprintf(model_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;

}




void export_points(
	Eigen::MatrixXd & V,
	std::vector<int> &vertices,
	std::string & basedir,
	std::string & modelname)
{
	FILE *model_file;
	std::string file_name = basedir + "/" + modelname;
	model_file = fopen(file_name.c_str(), "w");

	std::vector<Eigen::Vector3d> Vs;

	std::map<int, int> old_V_to_new_V;

	for (int i = 0; i < vertices.size(); i++)
	{
		int old_v_idx = vertices.at(i);

		Eigen::Vector3d v = V.row(old_v_idx).transpose();

		if (old_V_to_new_V.find(old_v_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v);
			int new_v_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v_idx, new_v_idx));
		}
	}


	if (model_file)
	{
		// Write V
		for (int i = 0; i < Vs.size(); i++)
		{
			Eigen::Vector3d v = Vs.at(i);
			fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void remove_extra(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & new_V,
	Eigen::MatrixXi & new_F)
{

	Eigen::MatrixXd N;
	igl::per_face_normals(V, F, N);

	// Delete faces that are on the same plane
	std::vector<int> deleted_faces;

	Eigen::Vector3d v = V.row(0);
	double z_plane = v.z();
	printf("%f\n", z_plane);
	
	for (int f = 0; f < F.rows(); f++)
	{
		//if (f == 243058 || f == 288792)
		//{
		//	printf("Debug!Stop!\n");
		//}

		int v1_idx = F(f, 0);
		int v2_idx = F(f, 1);
		int v3_idx = F(f, 2);
		//printf("%d %d %d\n", v1_idx, v2_idx, v3_idx);

		Eigen::Vector3d v1 = V.row(v1_idx);
		Eigen::Vector3d v2 = V.row(v2_idx);
		Eigen::Vector3d v3 = V.row(v3_idx);
		//std::cout << v1 << std::endl;
		//std::cout << v2 << std::endl;
		//std::cout << v3 << std::endl;



		Eigen::Vector3d n = N.row(f);
		Eigen::Vector3d z_axis(0, 0, 1);
		double dot_product = n.dot(z_axis);
		double threshold1 = std::abs(dot_product - 1.0);
		double threshold2 = std::abs(dot_product - 0.0);
		//printf("%f\n", threshold1);
		//printf("%f\n", threshold2);
		if (threshold1 < 0.001)
		{
			if (std::abs(v1.z() - z_plane) > 0.05 && std::abs(v2.z() - z_plane) > 0.05 && std::abs(v3.z() - z_plane) > 0.05)
			{
				// on the original face
			}
			else
			{
				deleted_faces.push_back(f);
			}
		}
		else if (threshold2 < 0.001)
		{
			if (std::abs(v1.z() - z_plane) > 0.05 && std::abs(v2.z() - z_plane) > 0.05 && std::abs(v3.z() - z_plane) > 0.05)
			{
				// on the original face
			}
			else
			{
				deleted_faces.push_back(f);
			}
		}
	}

	std::vector<Eigen::Vector3d> new_Vertices;
	std::vector<Eigen::Vector3i> new_Faces;

	std::map<int, int> old_V_to_new_V;
	for (int f = 0; f < F.rows(); f++)
	{
		if (std::find(deleted_faces.begin(), deleted_faces.end(), f) == deleted_faces.end())
		{
			int v1_idx = F(f, 0);
			int v2_idx = F(f, 1);
			int v3_idx = F(f, 2);

			Eigen::Vector3d v1 = V.row(v1_idx);
			Eigen::Vector3d v2 = V.row(v2_idx);
			Eigen::Vector3d v3 = V.row(v3_idx);

			new_Vertices.push_back(v1);
			new_Vertices.push_back(v2);
			new_Vertices.push_back(v3);
			
			int cur_v_idx = new_Vertices.size() - 1;

			if (old_V_to_new_V.find(v1_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v1_idx, cur_v_idx - 2));
			}

			if (old_V_to_new_V.find(v2_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v2_idx, cur_v_idx - 1));
			}

			if (old_V_to_new_V.find(v3_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v3_idx, cur_v_idx));
			}

			Eigen::Vector3i new_f;
			new_f[0] = old_V_to_new_V.at(v1_idx);
			new_f[1] = old_V_to_new_V.at(v2_idx);
			new_f[2] = old_V_to_new_V.at(v3_idx);

			new_Faces.push_back(new_f);
		}
	}


	new_V.resize(new_Vertices.size(), 3);
	for (int v = 0; v < new_Vertices.size(); v++)
	{
		new_V.row(v) = new_Vertices.at(v);
	}

	new_F.resize(new_Faces.size(), 3);
	for (int f = 0; f < new_Faces.size(); f++)
	{
		new_F.row(f) = new_Faces.at(f);
	}
}




void remove_extra2(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & new_V1,
	Eigen::MatrixXi & new_F1,
	Eigen::MatrixXd & new_V2,
	Eigen::MatrixXi & new_F2)
{

	printf("Remove extra ----------->\n");

	std::vector<int> left_vertices;
	
	std::vector<int> left_faces1;
	std::vector<int> left_faces2;

	for (int f_idx = 0; f_idx < F1.rows(); f_idx++)
	{
		int v1_idx = F1(f_idx, 0);
		int v2_idx = F1(f_idx, 1);
		int v3_idx = F1(f_idx, 2);

		Eigen::Vector3d v1_1 = V1.row(v1_idx);
		Eigen::Vector3d v2_1 = V1.row(v2_idx);
		Eigen::Vector3d v3_1 = V1.row(v3_idx);

		Eigen::Vector3d v1_2 = V2.row(v1_idx);
		Eigen::Vector3d v2_2 = V2.row(v2_idx);
		Eigen::Vector3d v3_2 = V2.row(v3_idx);


		double z1_1 = v1_1.z();
		double z1_2 = v1_2.z();
		double z2_1 = v2_1.z();
		double z2_2 = v2_2.z();
		double z3_1 = v3_1.z();
		double z3_2 = v3_2.z();

		//double z1_1 = v1_1.y();
		//double z1_2 = v1_2.y();
		//double z2_1 = v2_1.y();
		//double z2_2 = v2_2.y();
		//double z3_1 = v3_1.y();
		//double z3_2 = v3_2.y();

		if (z1_1 < z1_2 || z2_1 < z2_2 || z3_1 < z3_2)
		{
			continue;
		}
		else
		{
			left_faces1.push_back(f_idx);
		}
	}


	//for (int f_idx = 0; f_idx < F2.rows(); f_idx++)
	//{
	//	int v1_idx = F2(f_idx, 0);
	//	int v2_idx = F2(f_idx, 1);
	//	int v3_idx = F2(f_idx, 2);
	//
	//	Eigen::Vector3d v1_1 = V1.row(v1_idx);
	//	Eigen::Vector3d v2_1 = V1.row(v2_idx);
	//	Eigen::Vector3d v3_1 = V1.row(v3_idx);
	//
	//	Eigen::Vector3d v1_2 = V2.row(v1_idx);
	//	Eigen::Vector3d v2_2 = V2.row(v2_idx);
	//	Eigen::Vector3d v3_2 = V2.row(v3_idx);
	//
	//	double z1_1 = v1_1.z();
	//	double z1_2 = v1_2.z();
	//	double z2_1 = v2_1.z();
	//	double z2_2 = v2_2.z();
	//	double z3_1 = v3_1.z();
	//	double z3_2 = v3_2.z();
	//
	//	if (z1_1 < z1_2 || z2_1 < z2_2 || z3_1 < z3_2)
	//	{
	//		continue;
	//	}
	//	else
	//	{
	//		left_faces2.push_back(f_idx);
	//	}
	//}


	std::vector<Eigen::Vector3d> new_Vertices1;
	std::vector<Eigen::Vector3d> new_Vertices2;

	std::vector<Eigen::Vector3i> new_Faces;

	std::map<int, int> old_V_to_new_V;
	for (int f = 0; f < F1.rows(); f++)
	{
		if (std::find(left_faces1.begin(), left_faces1.end(), f) != left_faces1.end())
		{
			int v1_idx = F1(f, 0);
			int v2_idx = F1(f, 1);
			int v3_idx = F1(f, 2);

			Eigen::Vector3d v1_1 = V1.row(v1_idx);
			Eigen::Vector3d v2_1 = V1.row(v2_idx);
			Eigen::Vector3d v3_1 = V1.row(v3_idx);

			Eigen::Vector3d v1_2 = V2.row(v1_idx);
			Eigen::Vector3d v2_2 = V2.row(v2_idx);
			Eigen::Vector3d v3_2 = V2.row(v3_idx);

			new_Vertices1.push_back(v1_1);
			new_Vertices1.push_back(v2_1);
			new_Vertices1.push_back(v3_1);

			new_Vertices2.push_back(v1_2);
			new_Vertices2.push_back(v2_2);
			new_Vertices2.push_back(v3_2);

			int cur_v_idx = new_Vertices1.size() - 1;

			if (old_V_to_new_V.find(v1_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v1_idx, cur_v_idx - 2));
			}

			if (old_V_to_new_V.find(v2_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v2_idx, cur_v_idx - 1));
			}

			if (old_V_to_new_V.find(v3_idx) == old_V_to_new_V.end())
			{
				old_V_to_new_V.insert(std::pair<int, int>(v3_idx, cur_v_idx));
			}

			Eigen::Vector3i new_f;
			new_f[0] = old_V_to_new_V.at(v1_idx);
			new_f[1] = old_V_to_new_V.at(v2_idx);
			new_f[2] = old_V_to_new_V.at(v3_idx);

			new_Faces.push_back(new_f);
		}
	}

	new_V1.resize(new_Vertices1.size(), 3);
	for (int v = 0; v < new_Vertices1.size(); v++)
	{
		new_V1.row(v) = new_Vertices1.at(v);
	}

	new_V2.resize(new_Vertices2.size(), 3);
	for (int v = 0; v < new_Vertices2.size(); v++)
	{
		new_V2.row(v) = new_Vertices2.at(v);
	}

	new_F1.resize(new_Faces.size(), 3);
	new_F2.resize(new_Faces.size(), 3);
	for (int f = 0; f < new_Faces.size(); f++)
	{
		new_F1.row(f) = new_Faces.at(f);
		new_F2.row(f) = new_Faces.at(f);
	}


	//new_Vertices.clear();
	//new_Faces.clear();
	//old_V_to_new_V.clear();
	//
	//for (int f = 0; f < F2.rows(); f++)
	//{
	//	if (std::find(left_faces2.begin(), left_faces2.end(), f) != left_faces2.end())
	//	{
	//		int v1_idx = F2(f, 0);
	//		int v2_idx = F2(f, 1);
	//		int v3_idx = F2(f, 2);
	//
	//		Eigen::Vector3d v1 = V2.row(v1_idx);
	//		Eigen::Vector3d v2 = V2.row(v2_idx);
	//		Eigen::Vector3d v3 = V2.row(v3_idx);
	//
	//		new_Vertices.push_back(v1);
	//		new_Vertices.push_back(v2);
	//		new_Vertices.push_back(v3);
	//
	//		int cur_v_idx = new_Vertices.size() - 1;
	//
	//		if (old_V_to_new_V.find(v1_idx) == old_V_to_new_V.end())
	//		{
	//			old_V_to_new_V.insert(std::pair<int, int>(v1_idx, cur_v_idx - 2));
	//		}
	//
	//		if (old_V_to_new_V.find(v2_idx) == old_V_to_new_V.end())
	//		{
	//			old_V_to_new_V.insert(std::pair<int, int>(v2_idx, cur_v_idx - 1));
	//		}
	//
	//		if (old_V_to_new_V.find(v3_idx) == old_V_to_new_V.end())
	//		{
	//			old_V_to_new_V.insert(std::pair<int, int>(v3_idx, cur_v_idx));
	//		}
	//
	//		Eigen::Vector3i new_f;
	//		new_f[0] = old_V_to_new_V.at(v1_idx);
	//		new_f[1] = old_V_to_new_V.at(v2_idx);
	//		new_f[2] = old_V_to_new_V.at(v3_idx);
	//
	//		new_Faces.push_back(new_f);
	//	}
	//}
	//
	//new_V2.resize(new_Vertices.size(), 3);
	//for (int v = 0; v < new_Vertices.size(); v++)
	//{
	//	new_V2.row(v) = new_Vertices.at(v);
	//}
	//
	//new_F2.resize(new_Faces.size(), 3);
	//for (int f = 0; f < new_Faces.size(); f++)
	//{
	//	new_F2.row(f) = new_Faces.at(f);
	//}


	//// V1 is above
	//for (int v_idx = 0; v_idx < V1.rows(); v_idx++)
	//{
	//	Eigen::Vector3d v1 = V1.row(v_idx);
	//	Eigen::Vector3d v2 = V2.row(v_idx);
	//
	//	double z1 = v1.z();
	//	double z2 = v2.z();
	//
	//	if (z1 < z2)
	//	{
	//		continue;
	//	}
	//	else
	//	{
	//		left_vertices.push_back(v_idx);
	//	}
	//}
	//
	//new_V1.resize(left_vertices.size(), 3);
	//new_V2.resize(left_vertices.size(), 3);
	//int cur_v = 0;
	//for (int v_idx = 0; v_idx < V1.rows(); v_idx++)
	//{
	//	if (std::find(left_vertices.begin(), left_vertices.end(), v_idx) != left_vertices.end())
	//	{
	//		new_V1.row(cur_v) = V1.row(v_idx);
	//		new_V2.row(cur_v) = V2.row(v_idx);
	//		cur_v += 1;
	//	}
	//}
}



void export_points_simple(
	Eigen::MatrixXd & V,
	std::string & file)
{
	FILE *model_file;
	model_file = fopen(file.c_str(), "w");

	if (model_file)
	{
		// Write V
		for (int i = 0; i < V.rows(); i++)
		{
			Eigen::Vector3d v = V.row(i);
			fprintf(model_file, "v %f %f %f\n", v[0], v[1], v[2]);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;

}




void flip_face_orientation(
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & new_F)
{
	new_F.resize(F.rows(), 3);
	for (int f_idx = 0; f_idx < F.rows(); f_idx++)
	{
		Eigen::Vector3i face = F.row(f_idx);
		new_F(f_idx, 0) = face[2];
		new_F(f_idx, 1) = face[1];
		new_F(f_idx, 2) = face[0];
	}
}



void fill_gap(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & new_V,
	Eigen::MatrixXi & new_F)
{
	printf("Filling the gap ----------->\n");

	new_V.resize(V1.rows() + V2.rows(), 3);
	int cur_i = 0;
	for (int i = 0; i < V1.rows(); i++)
	{
		new_V.row(cur_i) = V1.row(i);
		cur_i += 1;
	}
	for (int i = 0; i < V2.rows(); i++)
	{
		new_V.row(cur_i) = V2.row(i);
		cur_i += 1;
	}


	std::vector<Eigen::Vector3i> new_faces;
	
	std::vector<std::vector<int>> hole_loops;
	igl::boundary_loop(F1, hole_loops);

	for (int h = 0; h < hole_loops.size(); h++)
	{
		std::vector<int> hole = hole_loops.at(h);
		
		for (int i = 0; i < hole.size(); i++)
		{
			int v1_idx = hole.at(i);
			int v2_idx;
			if (i == hole.size() - 1)
			{
				v2_idx = hole.at(0);
			}
			else
			{
				v2_idx = hole.at(i + 1);
			}

			Eigen::Vector3i tri1(v1_idx, v1_idx + V1.rows(), v2_idx);
			Eigen::Vector3i tri2(v1_idx + V1.rows(), v2_idx + V1.rows(), v2_idx);

			new_faces.push_back(tri1);
			new_faces.push_back(tri2);
		}
		
	}

	int total_faces = F1.rows() + F2.rows() + new_faces.size();
	new_F.resize(total_faces, 3);
	int cur_f = 0;
	for (int f = 0; f < F1.rows(); f++)
	{
		new_F.row(cur_f) = F1.row(f);
		cur_f += 1;
	}
	for (int f = 0; f < F2.rows(); f++)
	{
		Eigen::Vector3i face = F2.row(f);
		Eigen::Vector3i new_face(face[0] + V1.rows(), face[1] + V1.rows(), face[2] + V1.rows());
		new_F.row(cur_f) = new_face;
		cur_f += 1;
	}
	for (int f = 0; f < new_faces.size(); f++)
	{
		new_F.row(cur_f) = new_faces.at(f);
		cur_f += 1;
	}
}



void remove_orthogonal_faces(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new)
{
	Eigen::MatrixXd N;
	igl::per_face_normals(V, F, N);

	Eigen::Vector3d axis(0.0, 0.0, 1.0);

	std::vector<int> left_faces;
	for (int i = 0; i < F.rows(); i++)
	{

		Eigen::Vector3d n = N.row(i);
		double dot_product = n.dot(axis);
		double angle_radian = acos(dot_product);
		double angle = angle_radian * (180.0 / M_PI);

		/*
		if (i == 204935)
		{
			printf("Stop!Debug!\n");

			Eigen::Vector3i tri = F.row(i);
			printf("tri: (%d, %d, %d)\n", tri.x(), tri.y(), tri.z());
			printf("normals: (%f, %f, %f)\n", n.x(), n.y(), n.z());
			printf("dot product: %f\n", dot_product);
			printf("angle: %f\n", angle);


			Eigen::Vector3d normal;
			get_tri_normal(i, V, F, normal);
			double dot_product2 = normal.dot(axis);

			printf("normals: (%f, %f, %f)\n", normal.x(), normal.y(), normal.z());
			printf("dot product: %f\n", dot_product2);

			double angle_radian2 = acos(dot_product2);
			double angle2 = angle_radian2 * (180.0 / M_PI);
			printf("angle: %f\n", angle2);
		}
		*/

		if (std::abs(angle - 90.0) <= 5.0)
		{
			continue;
		}
		else
		{
			left_faces.push_back(i);
		}
	}


	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int f = 0; f < left_faces.size(); f++)
	{
		int f_idx = left_faces.at(f);
		Eigen::VectorXi face = F.row(f_idx);

		int old_v1_idx = face[0];
		int old_v2_idx = face[1];
		int old_v3_idx = face[2];

		Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
		Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
		Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

		if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v1);
			int new_v1_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
		}

		if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v2);
			int new_v2_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
		}

		if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
		{
			Vs.push_back(v3);
			int new_v3_idx = Vs.size() - 1;

			old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
		}


		Eigen::Vector3i tri;
		tri[0] = old_V_to_new_V.at(old_v1_idx);
		tri[1] = old_V_to_new_V.at(old_v2_idx);
		tri[2] = old_V_to_new_V.at(old_v3_idx);

		Fs.push_back(tri);
	}


	V_new.resize(Vs.size(), 3);
	F_new.resize(Fs.size(), 3);

	// Write V
	for (int i = 0; i < Vs.size(); i++)
	{
		Eigen::Vector3d v = Vs.at(i);
		V_new.row(i) = v;
	}

	// Write F
	for (int i = 0; i < Fs.size(); i++)
	{
		Eigen::Vector3i f = Fs.at(i);
		F_new.row(i) = f;
	}
}



void remove_more_faces(
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<Eigen::MatrixXd> & Vs,
	std::vector<Eigen::MatrixXi> & Fs,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new)
{

	/*
	int total_num_V = 0, total_num_F = 0;
	for (int i = 0; i < Vs.size(); i++)
	{
		total_num_V += Vs.at(i).rows();
		total_num_F += Fs.at(i).rows();
	}
	printf("Total number of vertices: %d\n", total_num_V);
	printf("Total number of faces: %d\n", total_num_F);

	Eigen::MatrixXd V_all;
	Eigen::MatrixXi F_all;
	V_all.resize(total_num_V, 3);
	F_all.resize(total_num_F, 3);
	int v_count = 0;
	for (int i = 0; i < Vs.size(); i++)
	{
		for (int r = 0; r < Vs.at(i).rows(); r++)
		{
			V_all.row(v_count) = Vs.at(i).row(r);
			v_count += 1;
		}
	}
	int f_count = 0;
	v_count = 0;
	for (int i = 0; i < Fs.size(); i++)
	{
		if (i != 0)
			v_count += Vs.at(i - 1).rows();

		for (int r = 0; r < Fs.at(i).rows(); r++)
		{
			Eigen::Vector3i new_f;
			new_f.x() = Fs.at(i).row(r).x() + v_count;
			new_f.y() = Fs.at(i).row(r).y() + v_count;
			new_f.z() = Fs.at(i).row(r).z() + v_count;
			
			F_all.row(f_count) = new_f;
			f_count += 1;
		}
	}
	*/


	std::vector<std::vector<int>> remove_tris;
	remove_tris.resize(dirs.size());

	for (int i = 0; i < dirs.size(); i++)
	{
		//int start_tri_id = 0;
		//for (int j = 0; j < i; j++)
		//{
		//	start_tri_id += Fs.at(j).rows();
		//}
		//int end_tri_id = start_tri_id + Fs.at(i).rows();


		Eigen::Vector3d dir = dirs.at(i);

		// Get rotation matrix
		Eigen::Vector3d z(0.0, 0.0, 1.0);
		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
		double dot_product = dir.dot(z);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(z);
			u.normalize();
			double theta = acos(dir.dot(z));
			get_rotation_m(u, theta, rotation);
		}


		// Get the ray origins
		Eigen::Vector3d model_bb_min = Vs.at(i).colwise().minCoeff();
		Eigen::Vector3d model_bb_max = Vs.at(i).colwise().maxCoeff();

		double x_max = model_bb_max.x();
		double x_min = model_bb_min.x();
		double y_max = model_bb_max.y();
		double y_min = model_bb_min.y();

		Eigen::MatrixXd ray_origins;
		int grid_size = 512;
		double step_size_x = (x_max - x_min) / grid_size;
		double step_size_y = (y_max - y_min) / grid_size;

		double start_x = x_min - step_size_x / 2.0;
		double start_y = y_min - step_size_y / 2.0;

		int ray_count = 512 * 512;
		ray_origins.resize(ray_count, 3);

		int ray_idx = 0;
		for (int m = 0; m < grid_size; m++)
		{
			for (int n = 0; n < grid_size; n++)
			{
				Eigen::Vector3d origin;
				origin.x() = start_x + step_size_x * n;
				origin.y() = start_y + step_size_y * m;
				origin.z() = model_bb_max.z();

				ray_origins.row(ray_idx) = origin;
				ray_idx += 1;
			}
		}

		
		// Occlusion test
		std::vector<std::vector<std::vector<hit_info>>> all_intersections;

		for (int m_idx = 0; m_idx < Vs.size(); m_idx++)
		{
			Eigen::MatrixXd V = Vs.at(m_idx);
			Eigen::MatrixXi F = Fs.at(m_idx);

			Eigen::MatrixXd rotated_V = V * rotation;

			std::string new_f = "D:/research/DHF_magic_eric/train_precomputed/bimba/aligned_removed_more/bimba_debug_part" + std::to_string(m_idx) + ".obj";
			igl::writeOBJ(new_f, rotated_V, F);

			/// ===========================================================================
			/// Ray tracing
			printf("Occlusion test ----------->\n");

			std::vector<std::vector<hit_info>> intersections;
			intersections.resize(ray_origins.rows());

			// Initialize embree
			igl::embree::EmbreeIntersector embree;
			embree.init(rotated_V.cast<float>(), F.cast<int>());

			for (int r = 0; r < ray_origins.rows(); r++)
			{
				// Shoot ray
				Eigen::RowVector3d ray_pos = ray_origins.row(r);
				//std::cout << "idx: " << r << std::endl;
				//std::cout << "ray pos: " << ray_pos << std::endl;

				Eigen::RowVector3d ray_dir(0, 0, -1);

				std::vector<igl::Hit> hits;
				int num_hits;
				embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), hits, num_hits);


				std::vector<hit_info> hit_infos;

				for (int h = 0; h < hits.size(); h++)
				{
					igl::Hit a_hit = hits.at(h);
					int tri_id = a_hit.id;
					double t = a_hit.t;

					hit_info a_hit_info;
					a_hit_info.t = t;
					a_hit_info.tri_id = tri_id;

					hit_infos.push_back(a_hit_info);
				}

				intersections.at(r) = hit_infos;
			}

			all_intersections.push_back(intersections);
		}


		std::vector<std::set<int>> remove_tri_ids;
		remove_tri_ids.resize(dirs.size());

		for (int r = 0; r < ray_origins.rows(); r++)
		{
			
			std::vector<std::vector<hit_info>> intersections = all_intersections.at(i);

			std::vector<hit_info> cur_intersect = intersections.at(r);
			if (cur_intersect.size() == 0)
			{
				continue;
			}
			else
			{
				for (int m_idx = 0; m_idx < dirs.size(); m_idx++)
				{
					if (m_idx != i)
					{
						std::vector<hit_info> other_intersect = all_intersections.at(m_idx).at(r);

						if (other_intersect.size() == 0)
						{
							continue;
						}
						else
						{
							for (int h = 0; h < other_intersect.size();)
							{
								if (h < cur_intersect.size() && (h + 1) < cur_intersect.size() &&
									h < other_intersect.size() && (h + 1) < other_intersect.size())
								{
									hit_info cur_hit_info1 = cur_intersect.at(h);
									hit_info cur_hit_info2 = cur_intersect.at(h + 1);

									hit_info other_hit_info1 = other_intersect.at(h);
									hit_info other_hit_info2 = other_intersect.at(h + 1);

									if (cur_hit_info1.t < other_hit_info1.t)
									{
										remove_tri_ids.at(i).insert(cur_hit_info1.tri_id);
									}

									if (other_hit_info1.t < cur_hit_info1.t)
									{
										remove_tri_ids.at(m_idx).insert(other_hit_info1.tri_id);
									}

									if (cur_hit_info2.t < other_hit_info2.t)
									{
										remove_tri_ids.at(m_idx).insert(other_hit_info2.tri_id);
									}

									if (other_hit_info2.t < cur_hit_info2.t)
									{
										remove_tri_ids.at(i).insert(cur_hit_info2.tri_id);
									}

									h += 2;
								}
							}
						}
					}
				}
			}
		}

		for (int k = 0; k < remove_tri_ids.size(); k++)
		{
			for each (int ids in remove_tri_ids.at(k))
			{
				remove_tris.at(k).push_back(ids);
			}
		}

		break;
	}


	for (int i = 0; i < dirs.size(); i++)
	{

		Eigen::MatrixXd V = Vs.at(i);
		Eigen::MatrixXi F = Fs.at(i);

		std::vector<int> cur_remove_tris = remove_tris.at(i);

		std::vector<Eigen::Vector3d> Vs_new;
		std::vector<Eigen::Vector3i> Fs_new;

		std::map<int, int> old_V_to_new_V;

		for (int f = 0; f < F.rows(); f++)
		{
			if (std::find(cur_remove_tris.begin(), cur_remove_tris.end(), f) == cur_remove_tris.end())
			{
				Eigen::VectorXi face = F.row(f);

				int old_v1_idx = face[0];
				int old_v2_idx = face[1];
				int old_v3_idx = face[2];

				Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
				Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
				Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

				if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
				{
					Vs_new.push_back(v1);
					int new_v1_idx = Vs_new.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
				}

				if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
				{
					Vs_new.push_back(v2);
					int new_v2_idx = Vs_new.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
				}

				if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
				{
					Vs_new.push_back(v3);
					int new_v3_idx = Vs_new.size() - 1;

					old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
				}


				Eigen::Vector3i tri;
				tri[0] = old_V_to_new_V.at(old_v1_idx);
				tri[1] = old_V_to_new_V.at(old_v2_idx);
				tri[2] = old_V_to_new_V.at(old_v3_idx);

				Fs_new.push_back(tri);
			}
		}


		V_new.resize(Vs_new.size(), 3);
		F_new.resize(Fs_new.size(), 3);

		// Write V
		for (int i = 0; i < Vs_new.size(); i++)
		{
			Eigen::Vector3d v = Vs_new.at(i);
			V_new.row(i) = v;
		}

		// Write F
		for (int i = 0; i < Fs_new.size(); i++)
		{
			Eigen::Vector3i f = Fs_new.at(i);
			F_new.row(i) = f;
		}

		std::string remove_f = "D:/research/DHF_magic_eric/train_precomputed/bimba/aligned_removed_more/bimba_debug_part" + std::to_string(i) + ".obj";
		igl::writeOBJ(remove_f, V_new, F_new);
	}
}



void combine_meshes(
	std::vector<Eigen::MatrixXd> & Vs,
	std::vector<Eigen::MatrixXi> & Fs,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new)
{
	int V_total = 0, F_total = 0;
	for (int i = 0; i < Vs.size(); i++)
	{
		V_total += Vs.at(i).rows();
		F_total += Fs.at(i).rows();
	}

	V_new.resize(V_total, 3);
	F_new.resize(F_total, 3);

	int v_count = 0;
	for (int i = 0; i < Vs.size(); i++)
	{
		for (int r = 0; r < Vs.at(i).rows(); r++)
		{
			V_new.row(v_count) = Vs.at(i).row(r);
			v_count += 1;
		}
	}

	int f_count = 0;
	int add_idx = 0;
	for (int i = 0; i < Fs.size(); i++)
	{
		//printf("F idx: %d\n", i);
		//printf("add_idx: %d\n", add_idx);

		for (int r = 0; r < Fs.at(i).rows(); r++)
		{
			Eigen::Vector3i new_f;
			new_f.x() = Fs.at(i).row(r).x() + add_idx;
			new_f.y() = Fs.at(i).row(r).y() + add_idx;
			new_f.z() = Fs.at(i).row(r).z() + add_idx;

			F_new.row(f_count) = new_f;
			f_count += 1;
		}

		add_idx += Vs.at(i).rows();
	}
}



void combine_two_meshes(
	Eigen::MatrixXd & V1,
	Eigen::MatrixXi & F1,
	Eigen::MatrixXd & V2,
	Eigen::MatrixXi & F2,
	Eigen::MatrixXd & V_new,
	Eigen::MatrixXi & F_new)
{
	int V_total = V1.rows() + V2.rows();
	int F_total = F1.rows() + F2.rows();

	V_new.resize(V_total, 3);
	F_new.resize(F_total, 3);

	int v_count = 0;
	for (int r = 0; r < V1.rows(); r++)
	{
		V_new.row(v_count) = V1.row(r);
		v_count += 1;
	}
	for (int r = 0; r < V2.rows(); r++)
	{
		V_new.row(v_count) = V2.row(r);
		v_count += 1;
	}

	int f_count = 0;
	int add_idx = 0;
	for (int r = 0; r < F1.rows(); r++)
	{
		Eigen::Vector3i new_f;
		new_f.x() = F1.row(r).x() + add_idx;
		new_f.y() = F1.row(r).y() + add_idx;
		new_f.z() = F1.row(r).z() + add_idx;

		F_new.row(f_count) = new_f;
		f_count += 1;
	}
	add_idx += V1.rows();
	for (int r = 0; r < F2.rows(); r++)
	{
		Eigen::Vector3i new_f;
		new_f.x() = F2.row(r).x() + add_idx;
		new_f.y() = F2.row(r).y() + add_idx;
		new_f.z() = F2.row(r).z() + add_idx;

		F_new.row(f_count) = new_f;
		f_count += 1;
	}
}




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
	std::string modelname)
{

	// Create stock geometry
	Eigen::MatrixXd V_stock;
	Eigen::MatrixXi F_stock;
	create_default_slice_geometry(V_stock, F_stock);

	V_stock = V_stock / 100.0;


	/// ===========================================================================
	/// Ray tracing
	printf("Occlusion test for entire model for all directions ----------->\n");

	double occlusion_test_thickness = 100000.0;  // No slice thickness limitation
	printf("  Thickness used for occlusion test: %f\n", occlusion_test_thickness);

	Eigen::MatrixXi F_accessibility;
	Eigen::MatrixXd hit_pos_distances;
	Eigen::MatrixXd hit_neg_distances;

	occlusion_test_model(
		dirs,
		V, F, F_areas,
		ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
		F_accessibility,
		hit_pos_distances,
		hit_neg_distances);
	printf("  Finish occlusion test!\n\n");


	/// ===========================================================================
	/// Compute cost per dir

	// record the number of dirs that are not accessible for that face
	std::vector<int> non_accessible_dirs_per_face;  
	double avg_non_accessible_dirs = get_num_dir_face(F_accessibility,
													  dirs,
													  non_accessible_dirs_per_face,
													  V, F,
													  basedir, modelname);

	// Get weighted area
	printf("Compute cost per direction ----------->\n");

	std::vector<Eigen::Matrix3d> dir_rotations(dirs.size());
	std::vector<double> dir_length(dirs.size());


	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);
		Eigen::VectorXi accessibility = F_accessibility.col(d_i);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();
		
		Eigen::Vector3d near_hit_pos;
		Eigen::Vector3d far_hit_pos;


		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}


		// Rotate the model
		Eigen::MatrixXd rotated_V = V * rotation;

		std::string f = debug_basedir + "/" + modelname + "_dir_" + std::to_string(d_i) + "_rotated.obj";
		igl::writeOBJ(f, rotated_V, F);


		Eigen::Vector3d model_bb_min = rotated_V.colwise().minCoeff();
		Eigen::Vector3d model_bb_max = rotated_V.colwise().maxCoeff();
		double max_z = model_bb_max.z();
		double min_z = model_bb_min.z();


		/*
		Eigen::MatrixXd current_V_normal;
		Eigen::MatrixXd current_F_normal;
		igl::per_face_normals_stable(rotated_V, F, current_F_normal);
		compute_vertex_normal(rotated_V, F, F_areas, current_F_normal, current_V_normal);

		// Move stock to near outside
		double translate_len = max_z - (-1.0) + 1.0;
		Eigen::Vector3d translation_near(0, 0, translate_len);
		Eigen::MatrixXd current_V_stock_near = V_stock.rowwise() + translation_near.transpose();

		int closest_near_hit_v_idx = -1;
		double closest_near_hit_t = -10000.0;

		Eigen::Vector3d ray_dir(0, 0, -1);

		double t = ray_intersect_mesh_embree1(rotated_V, current_V_normal, ray_dir, current_V_stock_near, F_stock, closest_near_hit_v_idx);
		if (t > 0 && t < 1000000.0)
		{
			closest_near_hit_t = t;
		}
		else
		{
			std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
			exit(1);
		}

		f = debug_basedir + "/" + modelname + "_dir_" + std::to_string(d_i) + "_stock_near.obj";
		igl::writeOBJ(f, current_V_stock_near, F_stock);


		// Move stock to far outside
		translate_len = 1.0 - min_z + 1.0;
		Eigen::Vector3d translation_far(0, 0, translate_len);
		Eigen::MatrixXd current_V_stock_far = V_stock.rowwise() - translation_far.transpose();

		int closest_far_hit_v_idx = -1;
		double closest_far_hit_t = -10000.0;

		Eigen::Vector3d ray_dir_reverse = -1.0 * ray_dir;

		t = ray_intersect_mesh_embree1(rotated_V, current_V_normal, ray_dir_reverse, current_V_stock_far, F_stock, closest_far_hit_v_idx);
		if (t > 0 && t < 1000000.0)
		{
			closest_far_hit_t = t;
		}
		else
		{
			std::cout << "Error! Cannot find the first intersection between mesh and slice!" << std::endl;
			exit(1);
		}
		
		double len = current_V_stock_near.colwise().minCoeff().z() - current_V_stock_far.colwise().maxCoeff().z();
		double total_length_test = len - closest_near_hit_t - closest_far_hit_t;

		printf("dir length test: dir %d - length %f\n", d_i, total_length_test);

		f = debug_basedir + "/" + modelname + "_dir_" + std::to_string(d_i) + "_stock_far.obj";
		igl::writeOBJ(f, current_V_stock_far, F_stock);
		*/


		double total_length = max_z - min_z;
		//printf("dir length bbox: dir %d - length %f\n", d_i, total_length);

		dir_rotations.at(d_i) = rotation;
		dir_length.at(d_i) = total_length;
	}


	std::vector<std::pair<int, double>> ranked_dirs_cost;
	std::vector<std::vector<int>> dirs_dropped_blocked_faces;

	// chosen direction is completely accessible from some directions
	std::string modelname_dir = modelname + "_dir";
	int chosen_dir_idx = get_dirs_cost_simple2(
		V, F, F_areas, F_accessibility,
		dirs,
		non_accessible_dirs_per_face,
		dir_length,
		ranked_dirs_cost,
		dirs_dropped_blocked_faces,
		area_tolerance,
		avg_non_accessible_dirs,
		slice_level, model_compo_id,
		debug_basedir, modelname_dir);
	printf("  Finish computing cost per dir!\n\n");


	/// ===========================================================================
	/// Graphcut

	// If the part is not occluded, finish
	if (chosen_dir_idx > -1)
	{
		// Export the direction
		Eigen::Vector3d chosen_dir = dirs.at(chosen_dir_idx);

		std::string outfile = basedir + "/" + modelname + "_dir_" + std::to_string(chosen_dir_idx) + ".obj";
		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";

		Eigen::Matrix3d rot = dir_rotations.at(chosen_dir_idx);
		Eigen::MatrixXd V_rotated = V * rot;
		igl::writeOBJ(outfile, V_rotated, F);

		//Eigen::MatrixXd scaled_V = (1.0 / 75.0) * V;
		//Eigen::Vector3d bb_max = scaled_V.colwise().maxCoeff();
		//Eigen::Vector3d center = bb_max / 2.0;
		//Eigen::MatrixXd center_V = scaled_V.rowwise() - center.transpose();
		//Eigen::MatrixXd rotated_V = (rot * V.transpose()).transpose();
		//igl::writeOBJ(outfile, rotated_V, F);

		FILE *f = fopen(dirfile.c_str(), "w");
		fprintf(f, "dir %d: %f %f %f\n", chosen_dir_idx, chosen_dir.x(), chosen_dir.y(), chosen_dir.z());
		fclose(f);


		Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
		Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

		double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
		double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
		double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

		std::string bbfile = basedir + "/" + modelname + "_dir_" + std::to_string(chosen_dir_idx) + "_bb.txt";
		FILE *bbf = fopen(bbfile.c_str(), "w");
		fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
		fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
		fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
		fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
		fclose(bbf);
	}
	else
	{
		printf("Labeling ----------->\n");

		std::vector<std::pair<int, std::vector<int>>> sorted_dirs_by_faces;
		std::vector<int> faces_labeled_dir;

		std::string outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level);
		labeling_new_simple(
			V, F, F_accessibility,
			dirs,
			ranked_dirs_cost,
			debug_basedir, outname_prefix,
			sorted_dirs_by_faces,
			faces_labeled_dir);
		printf("  Finish labeling!\n\n");


		printf("Merging ----------->\n");
		std::vector<std::pair<int, std::vector<int>>> new_sorted_dirs_by_faces;
		check_regions(
			F_accessibility,
			sorted_dirs_by_faces,
			new_sorted_dirs_by_faces,
			faces_labeled_dir);

		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new";
		std::vector<int> dirs_idx_gc;
		for (std::pair<int, std::vector<int>> a_pair : new_sorted_dirs_by_faces)
		{
			dirs_idx_gc.push_back(a_pair.first);
		}
		simple_export_to_OBJ_GC(dirs_idx_gc, basedir, outname_prefix, V, F, dirs, faces_labeled_dir);
		printf("  Finish merging!\n\n");

		// Export
		std::string mtlfile = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new.mtl";

		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
		FILE *f = fopen(dirfile.c_str(), "w");

		for (int i = 0; i < new_sorted_dirs_by_faces.size(); i++)
		{
			int dir_idx = new_sorted_dirs_by_faces.at(i).first;

			std::vector<int> faces = new_sorted_dirs_by_faces.at(i).second;

			Eigen::Vector3d dir = dirs.at(dir_idx);
			fprintf(f, "dir %d: %f %f %f\n", dir_idx, dir.x(), dir.y(), dir.z());

			Eigen::Matrix3d rot = dir_rotations.at(dir_idx);

			std::string partfilename = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_hole.obj";
			std::string partfilename2 = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_hole.obj";

			Eigen::MatrixXd V_rotated;
			V_rotated = V * rot;

			//Eigen::MatrixXd scaled_V = (1.0 / 75.0) * V;
			//Eigen::Vector3d bb_max = scaled_V.colwise().maxCoeff();
			//Eigen::Vector3d center = bb_max / 2.0;
			//Eigen::MatrixXd center_V = scaled_V.rowwise() - center.transpose();
			//Eigen::MatrixXd rotatedV = (rot * center_V.transpose()).transpose();
			//export_to_OBJ_GC(rotatedV, F, faces, basedir, partfilename);
			//export_to_OBJ_dir(dir_idx, rotatedV, F, F_accessibility, basedir, partfilename, mtlfile);
			//export_to_OBJ_dir(dir_idx, center_V, F, F_accessibility, basedir, partfilename2, mtlfile);

			export_to_OBJ_dir(dir_idx, V_rotated, F, F_accessibility, basedir, partfilename, mtlfile);
			export_to_OBJ_dir(dir_idx, V, F, F_accessibility, basedir, partfilename2, mtlfile);


			partfilename = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned.obj";
			partfilename2 = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + ".obj";
			igl::writeOBJ(partfilename, V_rotated, F);
			igl::writeOBJ(partfilename2, V, F);


			//// Fill holes
			//Eigen::MatrixXd new_V;
			//Eigen::MatrixXi new_F;
			//fill_holes(dir_idx, rotatedV, F, F_accessibility, new_V, new_F, basedir, modelname);

			//Eigen::Vector3d new_bb_min = new_V.colwise().minCoeff();
			//Eigen::Vector3d new_bb_max = new_V.colwise().maxCoeff();

			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			std::string bbfile = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fclose(bbf);

			//std::string fillfilename = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_filled.obj";
			//igl::writeOBJ(fillfilename, new_V, new_F);
		}

		fclose(f);


		// Check if the other two directions are covered
		std::vector<int> left_faces;
		for (int i = 1; i < new_sorted_dirs_by_faces.size(); i++)
		{
			std::vector<int>faces = new_sorted_dirs_by_faces.at(i).second;
			for (int f = 0; f < faces.size(); f++)
			{
				left_faces.push_back(faces.at(f));
			}
		}
		printf("left faces: %d\n", left_faces.size());

		std::vector<int> nonblocked_dirs;
		for (int i = 0; i < dirs.size(); i++)
		{
			bool isblocked = false;
			for (int f = 0; f < left_faces.size(); f++)
			{
				int f_idx = left_faces.at(f);
				if (F_accessibility(f_idx, i) == 2)
				{
					// blocked
					isblocked = true;
					break;
				}
			}

			if (!isblocked)
			{
				nonblocked_dirs.push_back(i);
			}
		}
		printf("non blocked dirs: %d\n", nonblocked_dirs.size());
	}
}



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
	std::string modelname)
{

	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct1 = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second < elem2.second;
	};


	std::multiset<std::pair<int, double>, decltype(compFunct1)> dirs_cost_set(compFunct1);

	dirs_dropped_blocked_faces.resize(dirs.size());

	std::vector<double> dirs_weighted_blocked_area(dirs.size());

	// Record the directions that have no blocked area
	std::vector<int> dirs_complete;

	// area of only the faces that are inaccessible
	std::vector<double> inaccessible_area(dirs.size(), 0.0);

	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		Eigen::VectorXi accessibility = F_accessibility.col(d_idx);
		Eigen::Vector3d dir = dirs.at(d_idx);

		std::vector<int> dropped_blocked_faces;
		std::vector<int> half_dropped_blocked_faces;

		// Get the blocked faces
		double blocked_area = 0.0;
		std::vector<int> blocked_F;
		blocked_F.clear();
		for (int f = 0; f < accessibility.rows(); f++)
		{
			if (accessibility(f) == 2)
			{
				blocked_F.push_back(f);
				blocked_area += (0.5 * F_areas(f));
			}
		}
		inaccessible_area.at(d_idx) = blocked_area;


		double weighted_blocked_area = 0.0;
		double dropped_weighted_blocked_area = 0.0;

		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi blocked_F_matrix;
			blocked_F_matrix.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				blocked_F_matrix.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(blocked_F_matrix, blocked_components);

			int n_components = blocked_components.maxCoeff() + 1;


			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_face_ids;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_face_ids.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < blocked_F_matrix.rows(); i++)
			{
				int c_idx = blocked_components[i];
				blocked_component_faces.at(c_idx).push_back(blocked_F_matrix.row(i));
				blocked_component_face_ids.at(c_idx).push_back(blocked_F.at(i));
				blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
			}


			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> face_ids = blocked_component_face_ids.at(comp);
				double area = blocked_component_area.at(comp);

				if (area > area_tolerance)
				{
					// If blocked arae is above area_tolerance
					for (int f = 0; f < faces.size(); f++)
					{
						int f_idx = face_ids.at(f);

						double weighted_area = 0.5 * F_areas(f_idx) * std::max(face_num_non_accessible_dirs.at(f_idx) / avg_dir_count, 1.0);
						//double weighted_area = 0.5 * F_areas(f_idx) * (face_num_non_accessible_dirs.at(f_idx) / avg_dir_count);

						weighted_blocked_area += weighted_area;
					}
				}
				else
				{
					// Blocked face area is too small to consider
					// Drop those faces
					for (int f = 0; f < face_ids.size(); f++)
					{
						int f_idx = face_ids.at(f);

						dropped_blocked_faces.push_back(f_idx);

						double weighted_area = 0.5 * F_areas(f_idx) * std::max(face_num_non_accessible_dirs.at(f_idx) / avg_dir_count, 1.0);
						//double weighted_area = 0.5 * F_areas(f_idx) * (face_num_non_accessible_dirs.at(f_idx) / avg_dir_count);

						dropped_weighted_blocked_area += weighted_area;
					}
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			if (weighted_blocked_area == 0)
			{
				printf("Direction %d: All blocked areas are smaller than area epsilon!\n", d_idx);
				dirs_complete.push_back(d_idx);

				dirs_weighted_blocked_area.at(d_idx) = dropped_weighted_blocked_area;
			}
			else
			{

				dirs_weighted_blocked_area.at(d_idx) = weighted_blocked_area;

				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info)
				{
					outname = basedir + "/" +
						std::to_string(slice_level) + "_" +
						modelname + "_" +
						std::to_string(model_compo_id) + "_" +
						std::to_string(d_idx) + "_surface_seg.obj";
					std::string mtuname = modelname + "_surface_seg.mtl";
					std::string mtufilename = basedir + "/" + mtuname;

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
						fprintf(mtu_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
						fclose(mtu_file);

						// Create OBJ mesh file
						fprintf(file, "mtllib %s\n", mtuname.c_str());

						// Write V
						for (int i = 0; i < (int)V.rows(); i++)
							fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

						// Write F
						for (int f = 0; f < (int)F.rows(); f++)
						{
							if (F_accessibility(f, d_idx) == 2)
							{
								if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
									fprintf(file, "%s", "usemtl pink\n");
								else
									fprintf(file, "%s", "usemtl red\n");
							}
							else
							{
								fprintf(file, "%s", "usemtl gray\n");
							}

							fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
						}

						fclose(file);
					}
					else
						std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				}

			}
		}
		else
		{
			// If there is no blocked faces	

			printf("Direction %d: no blocked faces!\n", d_idx);
			dirs_complete.push_back(d_idx);

			dirs_weighted_blocked_area.at(d_idx) = 0;
		}
	}


	double radius = get_mesh_radius(V);
	double weighted_surface_area = 0.0;
	for (int f = 0; f < F.rows(); f++)
	{
		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		//double weighted_area = F_areas(f) * 0.5 * (face_num_non_accessible_dirs.at(f) / avg_dir_count);

		weighted_surface_area += weighted_area;
	}


	if (dirs_complete.size() > 0)
	{
		if (dirs_complete.size() == 1)
		{
			printf("\nDirection %d has no occluded parts! Choose this direction!\n", dirs_complete.at(0));
			return dirs_complete.at(0);
		}
		else
		{
			// Get the direction with less slices
			int best_d = -1;

			//double best_num_slice_term = 1000.0;

			double best_dropped_weighted_area = 1000000.0;

			for (int i = 0; i < dirs_complete.size(); i++)
			{
				int idx = dirs_complete.at(i);

				double dropped_weighted_blocked_area = dirs_weighted_blocked_area.at(idx);
				if (dropped_weighted_blocked_area < best_dropped_weighted_area)
				{
					best_d = idx;
					best_dropped_weighted_area = dropped_weighted_blocked_area;
				}
				else if (dropped_weighted_blocked_area == best_dropped_weighted_area)
				{
					double best_dir_length = dir_lengths.at(best_d);
					double best_num_slice_term = best_dir_length / (2.0 * radius);

					double dir_length = dir_lengths.at(idx);
					double num_slice_term = dir_length / (2.0 * radius);

					if (num_slice_term < best_num_slice_term)
					{
						best_d = dirs_complete.at(i);
					}
				}
			}

			printf("\nDirection %d has no occluded parts and least slices! Choose this direction!\n", best_d);
			return best_d;
		}
	}
	else
	{
		// Compute and rank the cost
		std::string dir_filename = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(model_compo_id) + "_dir_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			double blocked_weighted_area = dirs_weighted_blocked_area.at(d_idx);
			double area_term = blocked_weighted_area / weighted_surface_area;

			double cost = area_term;

			if (print_debug_info)
			{
				fprintf(dir_file,
					"dir %d: cost = %f; area term = %f; weighted blocked area = %f; actually blocked area = %f\n",
					d_idx,
					cost,
					area_term,
					blocked_weighted_area,
					inaccessible_area.at(d_idx));
			}

			std::pair<int, double> a_dir_cost(d_idx, cost);
			dirs_cost_set.insert(a_dir_cost);
		}

		ranked_dir_cost.resize(dirs_cost_set.size());
		int idx = 0;
		fprintf(dir_file, "\nRanked dirs: \n");
		for (std::pair<int, double> elem : dirs_cost_set)
		{
			ranked_dir_cost.at(idx) = elem;
			fprintf(dir_file, "%d: dir %d - cost %f\n", idx, elem.first, elem.second);
			idx++;
		}

		fclose(dir_file);

		return -1;
	}
}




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
	std::string modelname)
{

	// Create stock geometry
	Eigen::MatrixXd V_stock;
	Eigen::MatrixXi F_stock;
	create_default_slice_geometry(V_stock, F_stock);

	V_stock = V_stock / 100.0;


	/// ===========================================================================
	/// Ray tracing
	printf("Occlusion test for entire model for all directions ----------->\n");

	double occlusion_test_thickness = 100000.0;  // No slice thickness limitation
	printf("  Thickness used for occlusion test: %f\n", occlusion_test_thickness);

	Eigen::MatrixXi F_accessibility;
	Eigen::MatrixXd hit_pos_distances;
	Eigen::MatrixXd hit_neg_distances;

	occlusion_test_model(
		dirs,
		V, F, F_areas,
		ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
		F_accessibility,
		hit_pos_distances,
		hit_neg_distances);
	printf("  Finish occlusion test!\n\n");


	/// ===========================================================================
	/// Compute cost per dir

	// record the number of dirs that are not accessible for that face
	std::vector<int> non_accessible_dirs_per_face;
	double avg_non_accessible_dirs = get_num_dir_face(F_accessibility,
		dirs,
		non_accessible_dirs_per_face,
		V, F,
		basedir, modelname);

	// Get weighted area
	printf("Compute cost per direction ----------->\n");

	std::vector<Eigen::Matrix3d> dir_rotations(dirs.size());
	std::vector<double> dir_length(dirs.size());


	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);
		Eigen::VectorXi accessibility = F_accessibility.col(d_i);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

		Eigen::Vector3d near_hit_pos;
		Eigen::Vector3d far_hit_pos;


		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}


		// Rotate the model
		Eigen::MatrixXd rotated_V = (rotation * V.transpose()).transpose();


		/* OUTPUT YELLOW/GREY STRIPS */
		if (print_debug_info)
		{
			std::string f = debug_basedir + "/" + modelname + "_dir_" + std::to_string(d_i) + "_rotated.obj";

			std::string mtuname = modelname + "_dir_surface_seg.mtl";

			FILE *file;
			file = fopen(f.c_str(), "w");

			if (file)
			{
				// Create OBJ mesh file
				fprintf(file, "mtllib %s\n", mtuname.c_str());

				// Write V
				for (int i = 0; i < (int)rotated_V.rows(); i++)
					fprintf(file, "v %f %f %f\n", rotated_V(i, 0), rotated_V(i, 1), rotated_V(i, 2));

				// Write F
				for (int f = 0; f < (int)F.rows(); f++)
				{
					if (F_accessibility(f, d_i) == 2)
					{
						fprintf(file, "%s", "usemtl red\n");
					}
					else
					{
						fprintf(file, "%s", "usemtl gray\n");
					}

					fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
				}

				fclose(file);
			}
			else
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
		}

		Eigen::Vector3d model_bb_min = rotated_V.colwise().minCoeff();
		Eigen::Vector3d model_bb_max = rotated_V.colwise().maxCoeff();
		double max_z = model_bb_max.z();
		double min_z = model_bb_min.z();

		double total_length = max_z - min_z;
		//printf("dir length bbox: dir %d - length %f\n", d_i, total_length);

		dir_rotations.at(d_i) = rotation;
		dir_length.at(d_i) = total_length;
	}


	std::vector<std::pair<int, double>> ranked_dirs_cost;
	std::vector<std::vector<int>> dirs_dropped_blocked_faces;

	// chosen direction is completely accessible from some directions
	std::string modelname_dir = modelname + "_dir";
	int chosen_dir_idx = get_dirs_cost_simple2(
		V, F, F_areas, F_accessibility,
		dirs,
		non_accessible_dirs_per_face,
		dir_length,
		ranked_dirs_cost,
		dirs_dropped_blocked_faces,
		area_tolerance,
		avg_non_accessible_dirs,
		slice_level, model_compo_id,
		debug_basedir, modelname_dir);
	printf("  Finish computing cost per dir!\n\n");


	/// ===========================================================================
	/// Graphcut

	// If the part is not occluded, finish
	if (chosen_dir_idx > -1)
	{
		// Export the direction
		Eigen::Vector3d chosen_dir = dirs.at(chosen_dir_idx);

		std::string outfile = basedir + "/" + modelname + "_dir_" + std::to_string(chosen_dir_idx) + ".obj";
		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";

		Eigen::Matrix3d rot = dir_rotations.at(chosen_dir_idx);
		Eigen::MatrixXd V_rotated = (rot * V.transpose()).transpose();

		igl::writeOBJ(outfile, V_rotated, F);

		FILE *f = fopen(dirfile.c_str(), "w");
		fprintf(f, "dir %d: %f %f %f\n", chosen_dir_idx, chosen_dir.x(), chosen_dir.y(), chosen_dir.z());
		fclose(f);


		Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
		Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

		double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
		double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
		double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

		std::string bbfile = basedir + "/" + modelname + "_dir_" + std::to_string(chosen_dir_idx) + "_bb.txt";
		FILE *bbf = fopen(bbfile.c_str(), "w");
		fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
		fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
		fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
		fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
		fclose(bbf);
	}
	else
	{
		printf("Labeling ----------->\n");

		std::vector<std::pair<int, std::vector<int>>> sorted_dirs_by_faces;
		std::vector<int> faces_labeled_dir;

		std::string outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level);
		labeling_new_simple(
			V, F, F_accessibility,
			dirs,
			ranked_dirs_cost,
			debug_basedir, outname_prefix,
			sorted_dirs_by_faces,
			faces_labeled_dir);
		printf("  Finish labeling!\n\n");


		printf("Merging ----------->\n");
		std::vector<std::pair<int, std::vector<int>>> new_sorted_dirs_by_faces;
		check_regions(
			F_accessibility,
			sorted_dirs_by_faces,
			new_sorted_dirs_by_faces,
			faces_labeled_dir);

		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new";
		std::vector<int> dirs_idx_gc;
		for (std::pair<int, std::vector<int>> a_pair : new_sorted_dirs_by_faces)
		{
			dirs_idx_gc.push_back(a_pair.first);
		}
		simple_export_to_OBJ_GC(dirs_idx_gc, basedir, outname_prefix, V, F, dirs, faces_labeled_dir);
		printf("  Finish merging!\n\n");


		// Eexport the dir with the largest surface
		printf("Export the largest surface direction ----------->\n\n");

		int dir_idx = new_sorted_dirs_by_faces.at(0).first;
		Eigen::Matrix3d rot = dir_rotations.at(dir_idx);

		Eigen::MatrixXd V_rotated;
		V_rotated = (rot * V.transpose()).transpose();

		std::string mtlfile = modelname + "_GC_level_" + std::to_string(slice_level) + "_compo_" + std::to_string(model_compo_id) + "_new.mtl";
		std::string partfilename = outname_prefix + "_part_" + std::to_string(0) + "_dir_" + std::to_string(dir_idx) + "_aligned_hole.obj";
		std::string partfilename2 = outname_prefix + "_part_" + std::to_string(0) + "_dir_" + std::to_string(dir_idx) + "_hole.obj";

		export_to_OBJ_dir(dir_idx, V_rotated, F, F_accessibility, basedir, partfilename, mtlfile);
		export_to_OBJ_dir(dir_idx, V, F, F_accessibility, basedir, partfilename2, mtlfile);

		partfilename = basedir + "/" + outname_prefix + "_part_" + std::to_string(0) + "_dir_" + std::to_string(dir_idx) + "_aligned.obj";
		partfilename2 = basedir + "/" + outname_prefix + "_part_" + std::to_string(0) + "_dir_" + std::to_string(dir_idx) + ".obj";
		igl::writeOBJ(partfilename, V_rotated, F);
		igl::writeOBJ(partfilename2, V, F);


		/// Second round of GC
		// Collect left faces
		std::vector<int> left_faces_after_GC;
		for (int i = 1; i < new_sorted_dirs_by_faces.size(); i++)
		{
			std::vector<int> faces = new_sorted_dirs_by_faces.at(i).second;
			for (int f = 0; f < faces.size(); f++)
			{
				left_faces_after_GC.push_back(faces.at(f));
			}
		}

		// Convert left faces to matrix
		Eigen::MatrixXi left_F_matrix;
		left_F_matrix.resize(left_faces_after_GC.size(), 3);
		for (int i = 0; i < left_faces_after_GC.size(); i++)
			left_F_matrix.row(i) = F.row(left_faces_after_GC.at(i));

		// Divide left faces into connected component
		Eigen::VectorXi left_components;
		igl::facet_components(left_F_matrix, left_components);

		int n_components = left_components.maxCoeff() + 1;

		// Check if the left area is big eough
		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> left_component_faces;
		std::vector<std::vector<int>> left_component_face_ids;
		std::vector<double> left_component_area;
		left_component_faces.resize(n_components);
		left_component_face_ids.resize(n_components);
		left_component_area.resize(n_components, 0.0);

		for (int i = 0; i < left_F_matrix.rows(); i++)
		{
			int c_idx = left_components[i];
			left_component_faces.at(c_idx).push_back(left_F_matrix.row(i));
			left_component_face_ids.at(c_idx).push_back(left_faces_after_GC.at(i));
			left_component_area.at(c_idx) += (0.5 * F_areas(left_faces_after_GC.at(i)));
		}

		double total_area = 0.0;
		for (int f = 0; f < F.rows(); f++)
		{
			total_area += (0.5 * F_areas[f]);
		}
		double drop_area_tolerance = total_area * 0.001;  // drop below 0.1%

		std::vector<int> actual_left_faces;
		for (int comp = 0; comp < n_components; comp++)
		{
			std::vector<Eigen::Vector3i> faces = left_component_faces.at(comp);
			std::vector<int> face_ids = left_component_face_ids.at(comp);
			double area = left_component_area.at(comp);
			
			double area_percentage = area / total_area * 100.0;
			printf("compo %d: area %f area_percentage %f\n", comp, area, area_percentage);

			if (area > drop_area_tolerance)
			{
				// If blocked arae is above area_tolerance
				for (int f = 0; f < face_ids.size(); f++)
				{
					int f_idx = face_ids.at(f);
					actual_left_faces.push_back(f_idx);
				}
			}
		}


		// Second labeling
		printf("Second Labeling ----------->\n");

		std::sort(actual_left_faces.begin(), actual_left_faces.end());

		std::vector<std::pair<int, std::vector<int>>> second_sorted_dirs_by_faces;
		std::vector<int> second_faces_labeled_dir;

		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level+1);
		second_labeling_new_simple(
			V, F, F_accessibility,
			actual_left_faces,
			dirs,
			ranked_dirs_cost,
			debug_basedir, outname_prefix,
			second_sorted_dirs_by_faces,
			second_faces_labeled_dir);
		printf("  Finish second labeling!\n\n");


		std::vector<int> second_dirs_idx_gc;
		for (std::pair<int, std::vector<int>> a_pair : second_sorted_dirs_by_faces)
		{
			second_dirs_idx_gc.push_back(a_pair.first);
		}

		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level + 1) + "_compo_" + std::to_string(model_compo_id) + "_new";
		simple_export_to_OBJ_GC_2nd(second_dirs_idx_gc, actual_left_faces, second_faces_labeled_dir, V, F, basedir, outname_prefix);


		printf("Merging ----------->\n");
		std::vector<std::pair<int, std::vector<int>>> new_second_sorted_dirs_by_faces;
		check_regions2(
			F_accessibility,
			second_sorted_dirs_by_faces,
			new_second_sorted_dirs_by_faces,
			second_faces_labeled_dir);


		std::vector<int> new_second_dirs_idx_gc;
		for (std::pair<int, std::vector<int>> a_pair : new_second_sorted_dirs_by_faces)
		{
			new_second_dirs_idx_gc.push_back(a_pair.first);
		}

		outname_prefix = modelname + "_GC_level_" + std::to_string(slice_level + 1) + "_compo_" + std::to_string(model_compo_id) + "_new_merge";
		simple_export_to_OBJ_GC_2nd(second_dirs_idx_gc, actual_left_faces, second_faces_labeled_dir, V, F, basedir, outname_prefix);




		return;



		// Export
		std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
		FILE *f = fopen(dirfile.c_str(), "w");

		for (int i = 0; i < new_sorted_dirs_by_faces.size(); i++)
		{
			int dir_idx = new_sorted_dirs_by_faces.at(i).first;

			std::vector<int> faces = new_sorted_dirs_by_faces.at(i).second;

			Eigen::Vector3d dir = dirs.at(dir_idx);
			fprintf(f, "dir %d: %f %f %f\n", dir_idx, dir.x(), dir.y(), dir.z());

			Eigen::Matrix3d rot = dir_rotations.at(dir_idx);

			std::string partfilename = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_hole.obj";
			std::string partfilename2 = outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_hole.obj";

			Eigen::MatrixXd V_rotated;
			V_rotated = V * rot;

			export_to_OBJ_dir(dir_idx, V_rotated, F, F_accessibility, basedir, partfilename, mtlfile);
			export_to_OBJ_dir(dir_idx, V, F, F_accessibility, basedir, partfilename2, mtlfile);


			partfilename = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned.obj";
			partfilename2 = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + ".obj";
			igl::writeOBJ(partfilename, V_rotated, F);
			igl::writeOBJ(partfilename2, V, F);


			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			std::string bbfile = basedir + "/" + outname_prefix + "_part_" + std::to_string(i) + "_dir_" + std::to_string(dir_idx) + "_aligned_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fclose(bbf);

		}

		fclose(f);


		// Check if the other two directions are covered
		std::vector<int> left_faces;
		for (int i = 1; i < new_sorted_dirs_by_faces.size(); i++)
		{
			std::vector<int>faces = new_sorted_dirs_by_faces.at(i).second;
			for (int f = 0; f < faces.size(); f++)
			{
				left_faces.push_back(faces.at(f));
			}
		}
		printf("left faces: %d\n", left_faces.size());

		std::vector<int> nonblocked_dirs;
		for (int i = 0; i < dirs.size(); i++)
		{
			bool isblocked = false;
			for (int f = 0; f < left_faces.size(); f++)
			{
				int f_idx = left_faces.at(f);
				if (F_accessibility(f_idx, i) == 2)
				{
					// blocked
					isblocked = true;
					break;
				}
			}

			if (!isblocked)
			{
				nonblocked_dirs.push_back(i);
			}
		}
		printf("non blocked dirs: %d\n", nonblocked_dirs.size());
	}
}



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
	std::vector<int> & faces_labeled_dir)
{

	// Initialize
	sorted_dirs_by_faces.clear();

	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F, TTA, TTiA);

	// Store the labels for each face
	faces_labeled_dir.resize(faces.size(), -1);

	try
	{
		//std::cout << "Constructing neighbors..." << std::endl;

		int n_nodes = faces.size();
		int n_labels = dirs.size();
		GCoptimizationGeneralGraph *gc = new GCoptimizationGeneralGraph(n_nodes, n_labels);

		for (int n = 0; n < faces.size(); n++)
		{
			int f_idx = faces.at(n);
			
			for (int i = 0; i < 3; i++)
			{
				int neigh_f = TTA(f_idx, i);
				printf("neighbors: (%d, %d)\n", f_idx, neigh_f);

				if (neigh_f != -1)
				{
					std::vector<int>::iterator it = std::find(faces.begin(), faces.end(), neigh_f);
					if (it != faces.end())
					{
						int neigh_n = it - faces.begin();
						printf("neighbors idx: (%d, %d)\n", n, neigh_n);

						gc->setNeighbors(n, neigh_n);

						for (int j = 0; j < 3; j++)
						{
							if (TTA(neigh_f, j) == f_idx)
								TTA(neigh_f, j) = -1;
						}
					}
				}
			}
		}

		std::vector<double> costs(n_labels);
		for (int i = 0; i < ranked_dirs_cost.size(); i++)
		{
			//printf("dir %d: cost %f\n", ranked_dirs_cost.at(i).first, ranked_dirs_cost.at(i).second);
			costs.at(ranked_dirs_cost.at(i).first) = ranked_dirs_cost.at(i).second;
		}

		//std::cout << "\nAssign unary cost..." << std::endl;
		// Set data terms
		for (int label = 0; label < n_labels; label++)
		{
			for (int f = 0; f < faces.size(); f++)
			{
				int f_idx = faces.at(f);

				double cost = 0.0;

				if (F_accessibility(f_idx, label) == 2)
				{
					cost = 10000.0;
				}
				else
				{
					cost = costs.at(label);
				}

				gc->setDataCost(f, label, cost);
			}
		}
		//std::cout << "\nAssign binary cost...\n" << std::endl;

		// The default smooth cost: if label_i == label_j, cost = 0; otherwise, cost = 1
		// Smooth cost
		SmoothData data(dirs);
		gc->setSmoothCost(&s_smooth_func_simple, (void*)&data);


		// Solve the graph cut problem
		double energy = gc->swap(-1);
		//std::cout << "graph cut energy: " << energy << std::endl;

		// Get the labels for each face
		for (int t = 0; t < faces.size(); t++)
			faces_labeled_dir.at(t) = gc->whatLabel(t);
	}
	catch (GCException e)
	{
		std::cout << "\n\n!!!GRAPH-CUT EXCEPTION!!!\nCheck logfile\n\n" << std::endl;
		e.Report();
	}


	// Find the unique labels
	std::unordered_map<int, int> num_faces_per_label;    //<label, #faces> pair
	for (int i = 0; i < faces.size(); i++)
	{
		int label = faces_labeled_dir.at(i);
		if (num_faces_per_label.find(label) != num_faces_per_label.end())
			num_faces_per_label.at(label) += 1;
		else
			num_faces_per_label.insert(std::pair<int, int>(label, 1));
	}


	// Sort the labels by faces
	std::map<int, int> idx_map;
	std::vector<std::pair<int, int>> sorted_labels;

	for (std::pair<int, int> a_pair : num_faces_per_label)
	{
		//printf("label %d: %d faces\n", a_pair.first, a_pair.second);
		sorted_labels.push_back(std::pair<int, int>(a_pair.first, a_pair.second));
	}

	std::sort(sorted_labels.begin(), sorted_labels.end(), [=](std::pair<int, int>& a, std::pair<int, int>& b)
	{
		return a.second > b.second;
	});

	// Store faces
	for (std::pair<int, int> a_pair : sorted_labels)
	{
		std::vector<int> faces;
		sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(a_pair.first, faces));

		idx_map.insert(std::pair<int, int>(a_pair.first, sorted_dirs_by_faces.size() - 1));
	}

	for (int i = 0; i < faces.size(); i++)
	{
		int f_idx = faces.at(i);
		int label = faces_labeled_dir.at(i);
		//printf("%d\n", label);

		int idx = idx_map.at(label);
		sorted_dirs_by_faces.at(idx).second.push_back(f_idx);
	}
}



/// =========================================================
/// Export mesh with labels (from graph-cut) to obj file
void simple_export_to_OBJ_GC_2nd(
	std::vector<int> & unique_labels,
	std::vector<int> & faces,
	std::vector<int> & face_labels,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string & basedir,
	std::string & modelname)
{
	FILE *mtu_file, *model_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = modelname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + ".obj";
	printf("  Save model to %s\n", file_name.c_str());

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	model_file = fopen(file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && model_file)
	{
		// Create MTU color map
		for (int i = 0; i < unique_labels.size(); i++)
		{
			float red = rand_num(gen);
			float green = rand_num(gen);
			float blue = rand_num(gen);
			fprintf(mtu_file, "newmtl %s\nKd %f %f %f\n", std::to_string(unique_labels.at(i)), red, green, blue);
		}
		fprintf(mtu_file, "newmtl grey\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(model_file, "mtllib %s\n", mtu_name.c_str());

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			fprintf(model_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			std::vector<int>::iterator it = std::find(faces.begin(), faces.end(), i);
			if (it == faces.end())
			{
				std::string mtl = "usemtl grey\n";
				fprintf(model_file, "%s", mtl);
				fprintf(model_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
			}
			else
			{
				int idx = it - faces.begin();
				int label = face_labels.at(idx);

				std::string mtl = "usemtl " + std::to_string(label) + "\n";
				fprintf(model_file, "%s", mtl);
				fprintf(model_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
			}
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void check_regions2(
	Eigen::MatrixXi & F_accessibility,
	std::vector<std::pair<int, std::vector<int>>> & sorted_dirs_by_faces,
	std::vector<std::pair<int, std::vector<int>>> & new_sorted_dirs_by_faces,
	std::vector<int> & faces_labeled_dir)
{

	int start_idx = sorted_dirs_by_faces.size() - 1;

	std::vector<int> removed_idx;
	std::vector<std::vector<int>> removed_faces(sorted_dirs_by_faces.size());

	for (int i = start_idx; i >= 0; i--)
	{
		std::vector<int> faces = sorted_dirs_by_faces.at(i).second;

		int count = 0;
		std::vector<int> is_removed(faces.size(), -1);

		for (int f = 0; f < faces.size(); f++)
		{
			int f_idx = faces.at(f);
			for (int j = 0; j < sorted_dirs_by_faces.size(); j++)
			{
				if (i != j && std::find(removed_idx.begin(), removed_idx.end(), j) == removed_idx.end())
				{
					int dir_idx = sorted_dirs_by_faces.at(j).first;
					if (F_accessibility(f_idx, dir_idx) != 2)
					{
						sorted_dirs_by_faces.at(j).second.push_back(f_idx);

						count += 1;
						is_removed.at(f) = dir_idx;

						break;
					}
				}
			}
		}

		removed_faces.at(i) = is_removed;

		if (count > 0)
		{
			removed_idx.push_back(i);
		}
	}

	for (int i = 0; i < sorted_dirs_by_faces.size(); i++)
	{
		if (std::find(removed_idx.begin(), removed_idx.end(), i) == removed_idx.end())
		{
			int dir_idx = sorted_dirs_by_faces.at(i).first;
			std::vector<int> faces = sorted_dirs_by_faces.at(i).second;

			new_sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(dir_idx, faces));
		}
		else
		{
			int dir_idx = sorted_dirs_by_faces.at(i).first;
			std::vector<int> faces = sorted_dirs_by_faces.at(i).second;
			std::vector<int> removed = removed_faces.at(i);

			std::vector<int> new_faces;
			for (int f = 0; f < faces.size(); f++)
			{
				int f_idx = faces.at(f);
				int new_dir_idx = removed.at(f);

				//if (f_idx == 10)
				//{
				//	printf("Stop!Debug!\n");
				//}

				if (new_dir_idx != -1)
				{
					//faces_labeled_dir.at(f_idx) = new_dir_idx;
					faces_labeled_dir.at(f) = new_dir_idx;
				}
				else
				{
					new_faces.push_back(f_idx);
				}

			}

			if (new_faces.size() > 0)
				new_sorted_dirs_by_faces.push_back(std::pair<int, std::vector<int>>(dir_idx, new_faces));

			printf("    Removed idx: %d (%d faces)\n", dir_idx, (faces.size() - new_faces.size()));
		}
	}
}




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
	std::string modelname)
{

	/// ===========================================================================
	/// Ray tracing
	printf("Occlusion test for entire model for all directions ----------->\n");

	double occlusion_test_thickness = 100000.0;  // No slice thickness limitation
	printf("  Thickness used for occlusion test: %f\n", occlusion_test_thickness);

	Eigen::MatrixXi F_accessibility;
	Eigen::MatrixXd hit_pos_distances;
	Eigen::MatrixXd hit_neg_distances;

	occlusion_test_model(
		dirs,
		V, F, F_areas,
		ray_offset, occlusion_test_thickness, n_samples_per_area_unit,
		F_accessibility,
		hit_pos_distances,
		hit_neg_distances);
	printf("  Finish occlusion test!\n\n");


	/// ===========================================================================
	/// Compute cost per dir

	// Record the number of dirs that are not accessible for that face
	std::vector<int> non_accessible_dirs_per_face;
	double avg_non_accessible_dirs = get_num_dir_face(F_accessibility,
													  dirs,
													  non_accessible_dirs_per_face,
													  V, F,
													  basedir, modelname);


	double total_visible_area = 0.0;
	std::vector<int> all_blocked_faces;
	for (int f_idx = 0; f_idx < non_accessible_dirs_per_face.size(); f_idx++)
	{
		if (non_accessible_dirs_per_face.at(f_idx) == dirs.size())
		{
			all_blocked_faces.push_back(f_idx);
		}
		else
		{
			total_visible_area += (0.5 * F_areas[f_idx]);
		}
	}

	/*
	// Export the visible faces
	std::string visible_surface = basedir + "/" + modelname + "_visible_surface.obj";
	export_visible_surface(V, F, all_blocked_faces, visible_surface);
	*/


	// Get the rotations
	std::vector<Eigen::Matrix3d> dir_rotations(dirs.size());
	std::vector<double> dir_length(dirs.size());

	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);
		Eigen::VectorXi accessibility = F_accessibility.col(d_i);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

		Eigen::Vector3d near_hit_pos;
		Eigen::Vector3d far_hit_pos;


		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}


		// Rotate the model
		Eigen::MatrixXd rotated_V = (rotation * V.transpose()).transpose();

		/* OUTPUT YELLOW/GREY STRIPS */
		if (print_debug_info)
		{

			std::string f = debug_basedir + "/" + modelname + "_dir_" + std::to_string(d_i) + "_rotated.obj";
			std::string debug_mtlfile = modelname + "_surface_seg.mtl";
			std::string debug_mtlfilename = debug_basedir + "/" + debug_mtlfile;

			FILE *debug_mtl_file;
			debug_mtl_file = fopen(debug_mtlfilename.c_str(), "w");

			if (debug_mtl_file)
			{
				// Create MTU color map
				fprintf(debug_mtl_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
				fprintf(debug_mtl_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
				fprintf(debug_mtl_file, "newmtl red\nKd 1.0 0.2 0.2\n");
				fprintf(debug_mtl_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
				fprintf(debug_mtl_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
				fclose(debug_mtl_file);
			}

			FILE *file;
			file = fopen(f.c_str(), "w");

			if (file)
			{
				// Create OBJ mesh file
				fprintf(file, "mtllib %s\n", debug_mtlfile.c_str());

				// Write V
				for (int i = 0; i < (int)rotated_V.rows(); i++)
					fprintf(file, "v %f %f %f\n", rotated_V(i, 0), rotated_V(i, 1), rotated_V(i, 2));

				// Write F
				for (int f = 0; f < (int)F.rows(); f++)
				{
					if (F_accessibility(f, d_i) == 2)
					{
						fprintf(file, "%s", "usemtl red\n");
					}
					else
					{
						fprintf(file, "%s", "usemtl gray\n");
					}

					fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
				}

				fclose(file);
			}
			else
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
		}

		Eigen::Vector3d model_bb_min = rotated_V.colwise().minCoeff();
		Eigen::Vector3d model_bb_max = rotated_V.colwise().maxCoeff();
		double max_z = model_bb_max.z();
		double min_z = model_bb_min.z();

		double total_length = max_z - min_z;
		//printf("dir length bbox: dir %d - length %f\n", d_i, total_length);

		dir_rotations.at(d_i) = rotation;
		dir_length.at(d_i) = total_length;
	}


	// Greedy approach
	std::vector<int> left_faces;
	for (int f = 0; f < F.rows(); f++)
	{
		left_faces.push_back(f);
	}

	std::vector<int> selected_dirs;
	std::vector<std::vector<int>> selected_dirs_faces;
	std::string mtlfile = modelname + ".mtl";

	std::vector<double> selected_dirs_areas;
	
	int level = 0;
	int last_left_faces = left_faces.size();

	std::vector<bool> is_covered_faces(F.rows(), false);

	std::vector<int> hole_faces;

	while (left_faces.size() > 0)
	{
		printf("Level %d: Compute cost per direction ----------->\n", level);
		printf("    #left faces: %d\n", left_faces.size());

		std::vector<std::pair<int, double>> ranked_dirs_cost;
		std::vector<std::vector<int>> dirs_dropped_blocked_faces;

		// chosen direction is completely accessible from some directions
		int chosen_dir_idx = get_dirs_cost_simple_new(
			left_faces,
			V, F, F_areas, F_accessibility,
			dirs,
			non_accessible_dirs_per_face,
			dir_length,
			ranked_dirs_cost,
			dirs_dropped_blocked_faces,
			area_tolerance,
			avg_non_accessible_dirs,
			level,
			debug_basedir, modelname);
		printf("  Finish computing cost per dir!\n\n");

		// Export
		if (chosen_dir_idx > -1)
		{
			// Export the direction
			Eigen::Vector3d chosen_dir = dirs.at(chosen_dir_idx);

			Eigen::Matrix3d rot = dir_rotations.at(chosen_dir_idx);
			Eigen::MatrixXd V_rotated = (rot * V.transpose()).transpose();

			/*
			std::string outfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + ".obj";
			std::string outfile2 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_aligned.obj";

			igl::writeOBJ(outfile, V, F);
			igl::writeOBJ(outfile2, V_rotated, F);

			outfile = modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_aligned_hole.obj";
			outfile2 = modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_hole.obj";

			export_to_OBJ_dir(chosen_dir_idx, V_rotated, F, F_accessibility, basedir, outfile, mtlfile);
			export_to_OBJ_dir(chosen_dir_idx, V, F, F_accessibility, basedir, outfile2, mtlfile);
			
			double covered_area = 0.0;
			for (int f = 0; f < F.rows(); f++)
			{
				if (F_accessibility(f, chosen_dir_idx) != 2)
				{
					if (!is_covered_faces.at(f))
					{
						is_covered_faces.at(f) = true;
						covered_area += (0.5 * F_areas(f));
					}
				}
			}
			*/

			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			std::string bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fclose(bbf);

			// Add selected direction
			selected_dirs.push_back(chosen_dir_idx);
			//selected_dirs_areas.push_back(covered_area);

			
			std::vector<int> covered_faces;
			for (int f_idx = 0; f_idx < left_faces.size(); f_idx++)
			{
				int f = left_faces.at(f_idx);

				if (F_accessibility(f, chosen_dir_idx) == 2)
				{
					continue;
				}
				else
				{
					covered_faces.push_back(f);
				}
			}
			selected_dirs_faces.push_back(covered_faces);
			

			left_faces.clear();
			break;
		}
		else
		{
			int lowest_cost_dir_idx = ranked_dirs_cost.at(0).first;

			Eigen::Matrix3d rotation = dir_rotations.at(lowest_cost_dir_idx);
			Eigen::MatrixXd V_rotated = (rotation * V.transpose()).transpose();

			/*
			std::string partfilename = modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + "_aligned_hole.obj";
			std::string partfilename2 = modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + "_hole.obj";

			export_to_OBJ_dir(lowest_cost_dir_idx, V_rotated, F, F_accessibility, basedir, partfilename, mtlfile);
			export_to_OBJ_dir(lowest_cost_dir_idx, V, F, F_accessibility, basedir, partfilename2, mtlfile);
			*/


			if (level == 0 && hole_faces.size() == 0)
			{
				for (int f = 0; f < F.rows(); f++)
				{
					if (F_accessibility(f, lowest_cost_dir_idx) == 2)
					{
						//if (non_accessible_dirs_per_face.at(f) < dirs.size())
						//{
							hole_faces.push_back(f);
						//}
					}
				}
			}
			else
			{
				std::vector<int> level_hole_faces;

				for (int f = 0; f < hole_faces.size(); f++)
				{
					int f_idx = hole_faces.at(f);

					if (F_accessibility(f_idx, lowest_cost_dir_idx) == 2)
					{
						level_hole_faces.push_back(f_idx);
					}
				}

				hole_faces = level_hole_faces;
			}

			/*
			printf("Output left faces\n");
			std::string left_filename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + "_left.obj";
			std::vector<Eigen::Vector3d> left_vs_output;
			std::vector<Eigen::Vector3i> left_fs_output;

			for (int f_idx = 0; f_idx < hole_faces.size(); f_idx++)
			{
				int f = hole_faces.at(f_idx);

				Eigen::Vector3i f_vs = F.row(f);

				int v0_idx = f_vs[0];
				int v1_idx = f_vs[1];
				int v2_idx = f_vs[2];

				Eigen::Vector3d v0 = V.row(v0_idx);
				Eigen::Vector3d v1 = V.row(v1_idx);
				Eigen::Vector3d v2 = V.row(v2_idx);

				std::map<int, int> old_vs_to_new_vs;
				if (old_vs_to_new_vs.find(v0_idx) == old_vs_to_new_vs.end())
				{
					left_vs_output.push_back(v0);
					old_vs_to_new_vs.insert(std::pair<int, int>(v0_idx, left_vs_output.size() - 1));
				}
				if (old_vs_to_new_vs.find(v1_idx) == old_vs_to_new_vs.end())
				{
					left_vs_output.push_back(v1);
					old_vs_to_new_vs.insert(std::pair<int, int>(v1_idx, left_vs_output.size() - 1));
				}
				if (old_vs_to_new_vs.find(v2_idx) == old_vs_to_new_vs.end())
				{
					left_vs_output.push_back(v2);
					old_vs_to_new_vs.insert(std::pair<int, int>(v2_idx, left_vs_output.size() - 1));
				}

				Eigen::Vector3i new_left_f;
				new_left_f[0] = old_vs_to_new_vs[v0_idx];
				new_left_f[1] = old_vs_to_new_vs[v1_idx];
				new_left_f[2] = old_vs_to_new_vs[v2_idx];

				left_fs_output.push_back(new_left_f);
			}


			FILE *left_file = fopen(left_filename.c_str(), "w");
			if (left_file)
			{
				// Write V
				for (int i = 0; i < left_vs_output.size(); i++)
				{
					Eigen::Vector3d v = left_vs_output.at(i);
					fprintf(left_file, "v %f %f %f\n", v[0], v[1], v[2]);
				}

				// Write F
				for (int i = 0; i < left_fs_output.size(); i++)
				{
					Eigen::Vector3i f = left_fs_output.at(i);
					fprintf(left_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
				}

				fclose(left_file);
			}
			else
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;



			partfilename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + "_aligned.obj";
			partfilename2 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + ".obj";
			igl::writeOBJ(partfilename, V_rotated, F);
			igl::writeOBJ(partfilename2, V, F);


			double covered_area = 0.0;
			for (int f = 0; f < F.rows(); f++)
			{
				if (F_accessibility(f, lowest_cost_dir_idx) != 2)
				{
					if (!is_covered_faces.at(f))
					{
						is_covered_faces.at(f) = true;
						covered_area += (0.5 * F_areas(f));
					}
				}
			}
			*/

			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			std::string bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(lowest_cost_dir_idx) + "_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fclose(bbf);

			// Add selected direction
			selected_dirs.push_back(lowest_cost_dir_idx);
			//selected_dirs_areas.push_back(covered_area);


			// Get the left faces 
			std::vector<int> total_left_faces;
			std::vector<int> covered_faces;
			for (int f_idx = 0; f_idx < left_faces.size(); f_idx++)
			{
				int f = left_faces.at(f_idx);

				if (F_accessibility(f, lowest_cost_dir_idx) == 2 && non_accessible_dirs_per_face.at(f) < dirs.size())
				{
					total_left_faces.push_back(f);
				}
				else
				{
					covered_faces.push_back(f);
				}
			}


			// Store covered faces
			selected_dirs_faces.push_back(covered_faces);

			// Convert left faces to matrix
			Eigen::MatrixXi left_F_matrix;
			left_F_matrix.resize(total_left_faces.size(), 3);
			for (int i = 0; i < total_left_faces.size(); i++)
				left_F_matrix.row(i) = F.row(total_left_faces.at(i));

			// Divide left faces into connected component
			Eigen::VectorXi left_components;
			igl::facet_components(left_F_matrix, left_components);

			int n_components = left_components.maxCoeff() + 1;

			// Check if the left area is big eough
			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> left_component_faces;
			std::vector<std::vector<int>> left_component_face_ids;
			std::vector<double> left_component_area;
			left_component_faces.resize(n_components);
			left_component_face_ids.resize(n_components);
			left_component_area.resize(n_components, 0.0);

			for (int i = 0; i < left_F_matrix.rows(); i++)
			{
				int c_idx = left_components[i];
				left_component_faces.at(c_idx).push_back(left_F_matrix.row(i));
				left_component_face_ids.at(c_idx).push_back(total_left_faces.at(i));
				left_component_area.at(c_idx) += (0.5 * F_areas(total_left_faces.at(i)));
			}

			double total_area = 0.0;
			for (int f = 0; f < F.rows(); f++)
			{
				total_area += (0.5 * F_areas[f]);
			}
			double drop_area_tolerance = total_area * 0.001;  // drop below 0.1%
			//double drop_area_tolerance = total_area * 0.0001;  // drop below 0.01%
			if (level > 0)
			{
				drop_area_tolerance = 0.0;
			}
			
			left_faces.clear();

			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = left_component_faces.at(comp);
				std::vector<int> face_ids = left_component_face_ids.at(comp);
				double area = left_component_area.at(comp);

				double area_percentage = area / total_area * 100.0;

				if (area > drop_area_tolerance)
				{
					// If blocked arae is above area_tolerance
					for (int f_idx = 0; f_idx < face_ids.size(); f_idx++)
					{
						int f = face_ids.at(f_idx);
						left_faces.push_back(f);
					}
				}
				else
				{
					//printf("left compo %d: area %f area_percentage - %f [DROP]\n", comp, area, area_percentage);
				}
			}
		}

		if (left_faces.size() > 0)
		{

			// Show left faces
			if (print_debug_info)
			{
				FILE *left_file;
				std::string left_filename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_left_faces.obj";
				left_file = fopen(left_filename.c_str(), "w");

				std::vector<Eigen::Vector3d> left_Vs;
				std::vector<Eigen::Vector3i> left_Fs;

				std::map<int, int> old_V_to_new_V;

				for (int f_idx = 0; f_idx < left_faces.size(); f_idx++)
				{
					int f = left_faces.at(f_idx);

					Eigen::VectorXi face = F.row(f);

					int old_v1_idx = face[0];
					int old_v2_idx = face[1];
					int old_v3_idx = face[2];

					Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
					Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
					Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

					if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
					{
						left_Vs.push_back(v1);
						int new_v1_idx = left_Vs.size() - 1;

						old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
					}

					if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
					{
						left_Vs.push_back(v2);
						int new_v2_idx = left_Vs.size() - 1;

						old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
					}

					if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
					{
						left_Vs.push_back(v3);
						int new_v3_idx = left_Vs.size() - 1;

						old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
					}


					Eigen::Vector3i tri;
					tri[0] = old_V_to_new_V.at(old_v1_idx);
					tri[1] = old_V_to_new_V.at(old_v2_idx);
					tri[2] = old_V_to_new_V.at(old_v3_idx);

					left_Fs.push_back(tri);
				}

				if (left_file)
				{
					// Write V
					for (int i = 0; i < left_Vs.size(); i++)
					{
						Eigen::Vector3d v = left_Vs.at(i);
						fprintf(left_file, "v %f %f %f\n", v[0], v[1], v[2]);
					}

					// Write F
					for (int i = 0; i < left_Fs.size(); i++)
					{
						Eigen::Vector3i f = left_Fs.at(i);
						fprintf(left_file, "f %d %d %d\n", f[0] + 1, f[1] + 1, f[2] + 1);
					}

					fclose(left_file);
				}
				else
					std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			}


			bool is_all_blocked = true;
			for (int i = 0; i < left_faces.size(); i++)
			{
				int f = left_faces.at(i);
				int num_non_accessible_dirs = non_accessible_dirs_per_face.at(f);

				if (num_non_accessible_dirs < 52)
				{
					is_all_blocked = false;
					break;
				}
			}

			if (!is_all_blocked)
			{
				level += 1;
				last_left_faces = left_faces.size();
			}
			else
			{
				printf("\nLeft parts are all blocked!\n");
				break;
			}
		}
	}

	printf("\n#selected directions: %d\n", selected_dirs.size());

	std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
	std::string rotationfile = basedir + "/" + modelname + "_rotations.txt";
	std::string areafile = basedir + "/" + modelname + "_dir_areas.txt";
	std::string mtlfile_full = basedir + "/" + mtlfile;

	FILE *mtl_file = fopen(mtlfile_full.c_str(), "w");
	FILE *f = fopen(dirfile.c_str(), "w");
	FILE *rot_f = fopen(rotationfile.c_str(), "w");
	FILE *area_f = fopen(areafile.c_str(), "w");

	for (int i = 0; i < selected_dirs.size(); i++)
	{
		int dir_idx = selected_dirs.at(i);
		Eigen::Vector3d dir = dirs.at(dir_idx);
		fprintf(f, "dir %d: %f %f %f\n", dir_idx, dir.x(), dir.y(), dir.z());

		//double dir_area = selected_dirs_areas.at(i);
		//double percentage = dir_area / total_visible_area * 100.0;
		//fprintf(area_f, "dir %d -> area: %f, percentage: %f, total visible area: %f\n", dir_idx, dir_area, percentage, total_visible_area);
		//printf("dir %d -> area: %f, percentage: %f, total visible area: %f\n", dir_idx, dir_area, percentage, total_visible_area);

		Eigen::Matrix3d rot = dir_rotations.at(dir_idx);
		fprintf(rot_f, "dir %d rotation:\n", dir_idx);
		fprintf(rot_f, "%f %f %f\n", rot(0, 0), rot(0, 1), rot(0, 2));
		fprintf(rot_f, "%f %f %f\n", rot(1, 0), rot(1, 1), rot(1, 2));
		fprintf(rot_f, "%f %f %f\n", rot(2, 0), rot(2, 1), rot(2, 2));

		float red = rand_num(gen);
		float green = rand_num(gen);
		float blue = rand_num(gen);
		fprintf(mtl_file, "newmtl %s\nKd %f %f %f\n", std::to_string(dir_idx), red, green, blue);
	}
	fclose(f);
	fclose(area_f);
	fclose(rot_f);
	fclose(mtl_file);


	// Create OBJ mesh file
	/*
	std::string file_name = basedir + "/" + modelname + "_dirs.obj";
	FILE *model_file = fopen(file_name.c_str(), "w");
	fprintf(model_file, "mtllib %s\n", mtlfile.c_str());

	// Write V
	for (int i = 0; i < (int)V.rows(); i++)
	{
		fprintf(model_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
	}

	// Write F
	for (int i = 0; i < selected_dirs_faces.size(); i++)
	{
		std::vector<int> faces = selected_dirs_faces.at(i);
		for (int f_idx = 0; f_idx < faces.size(); f_idx++)
		{
			int f = faces.at(f_idx);

			fprintf(model_file, "usemtl %s\n", std::to_string(selected_dirs.at(i)));
			fprintf(model_file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
		}
	}
	
	fclose(model_file);
	*/
}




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
	std::string modelname)
{

	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct1 = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second < elem2.second;
	};
	std::multiset<std::pair<int, double>, decltype(compFunct1)> dirs_cost_set(compFunct1);


	// Record dropped face idxs for each direction
	dirs_dropped_blocked_faces.resize(dirs.size());

	// Record the weighted area of dropped faces for each direction 
	std::vector<double> dirs_weighted_blocked_area(dirs.size());

	// Record the directions that have no blocked area
	std::vector<int> dirs_complete;

	// area of only the faces that are inaccessible
	std::vector<double> inaccessible_area(dirs.size(), 0.0);


	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		Eigen::VectorXi accessibility = F_accessibility.col(d_idx);
		Eigen::Vector3d dir = dirs.at(d_idx);

		std::vector<int> dropped_blocked_faces;
		std::vector<int> half_dropped_blocked_faces;

		double blocked_area = 0.0;
		std::vector<int> blocked_faces;
		blocked_faces.clear();

		for (int f_idx = 0; f_idx < left_faces.size(); f_idx++)
		{
			int f = left_faces.at(f_idx);
			//if (accessibility(f) == 2)
			if (accessibility(f) == 2 && face_num_non_accessible_dirs.at(f) < dirs.size())
			{
				blocked_faces.push_back(f);
				blocked_area += (0.5 * F_areas(f));
			}
		}

		inaccessible_area.at(d_idx) = blocked_area;


		double weighted_blocked_area = 0.0;
		double dropped_weighted_blocked_area = 0.0;

		if (blocked_faces.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi blocked_F_matrix;
			blocked_F_matrix.resize(blocked_faces.size(), 3);
			for (int i = 0; i < blocked_faces.size(); i++)
				blocked_F_matrix.row(i) = F.row(blocked_faces.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(blocked_F_matrix, blocked_components);

			int n_components = blocked_components.maxCoeff() + 1;
			//printf("dir %d -> #blocked components: %d\n", d_idx, n_components);

			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_face_ids;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_face_ids.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < blocked_F_matrix.rows(); i++)
			{
				int c_idx = blocked_components[i];
				blocked_component_faces.at(c_idx).push_back(blocked_F_matrix.row(i));
				blocked_component_face_ids.at(c_idx).push_back(blocked_faces.at(i));
				blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_faces.at(i)));
			}

			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> face_ids = blocked_component_face_ids.at(comp);
				double area = blocked_component_area.at(comp);

				if (area > area_tolerance)
				{
					// If blocked arae is above area_tolerance
					for (int f_idx = 0; f_idx < faces.size(); f_idx++)
					{
						int f = face_ids.at(f_idx);

						double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
						//double weighted_area = 0.5 * F_areas(f) * (face_num_non_accessible_dirs.at(f) / avg_dir_count);

						weighted_blocked_area += weighted_area;
					}
				}
				else
				{
					// Blocked face area is too small to consider
					// Drop those faces
					for (int f_idx = 0; f_idx < face_ids.size(); f_idx++)
					{
						int f = face_ids.at(f_idx);

						dropped_blocked_faces.push_back(f);

						double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
						//double weighted_area = 0.5 * F_areas(f) * (face_num_non_accessible_dirs.at(f) / avg_dir_count);

						dropped_weighted_blocked_area += weighted_area;
					}
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			if (weighted_blocked_area == 0)
			{
				printf("Direction %d: All blocked areas are smaller than area threshold!\n", d_idx);
				dirs_complete.push_back(d_idx);

				dirs_weighted_blocked_area.at(d_idx) = dropped_weighted_blocked_area;


				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info && level == 0)
				{
					outname = basedir + "/" +
						std::to_string(level) + "_" +
						modelname + "_dir_" +
						std::to_string(d_idx) + "_surface_seg.obj";
					std::string mtlname = modelname + "_surface_seg.mtl";

					FILE *file;
					file = fopen(outname.c_str(), "w");

					if (file)
					{
						// Create OBJ mesh file
						fprintf(file, "mtllib %s\n", mtlname.c_str());

						// Write V
						for (int i = 0; i < (int)V.rows(); i++)
							fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

						// Write F
						for (int f = 0; f < (int)F.rows(); f++)
						{
							if (F_accessibility(f, d_idx) == 2)
							{
								if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
									fprintf(file, "%s", "usemtl pink\n");
								else
									fprintf(file, "%s", "usemtl red\n");
							}
							else
							{
								fprintf(file, "%s", "usemtl gray\n");
							}

							fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
						}

						fclose(file);
					}
					else
						std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				}
			}
			else
			{
				dirs_weighted_blocked_area.at(d_idx) = weighted_blocked_area;

				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info && level == 0)
				{
					outname = basedir + "/" +
							  std::to_string(level) + "_" +
							  modelname + "_dir_" +  
							  std::to_string(d_idx) + "_surface_seg.obj";
					std::string mtlname = modelname + "_surface_seg.mtl";

					FILE *file;
					file = fopen(outname.c_str(), "w");

					if (file)
					{
						// Create OBJ mesh file
						fprintf(file, "mtllib %s\n", mtlname.c_str());

						// Write V
						for (int i = 0; i < (int)V.rows(); i++)
							fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

						// Write F
						for (int f = 0; f < (int)F.rows(); f++)
						{
							if (F_accessibility(f, d_idx) == 2)
							{
								if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
									fprintf(file, "%s", "usemtl pink\n");
								else
									fprintf(file, "%s", "usemtl red\n");
							}
							else
							{
								fprintf(file, "%s", "usemtl gray\n");
							}

							fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
						}

						fclose(file);
					}
					else
						std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				}
			}
		}
		else
		{
			// If there is no blocked faces	

			printf("Direction %d: no blocked faces!\n", d_idx);
			dirs_complete.push_back(d_idx);

			dirs_weighted_blocked_area.at(d_idx) = 0;
		}
	}


	double total_weighted_surface_area = 0.0;
	for (int f_idx = 0; f_idx < left_faces.size(); f_idx++)
	{
		int f = left_faces.at(f_idx);

		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		//double weighted_area = F_areas(f) * 0.5 * (face_num_non_accessible_dirs.at(f) / avg_dir_count);

		total_weighted_surface_area += weighted_area;
	}


	if (dirs_complete.size() > 0)
	{
		if (dirs_complete.size() == 1)
		{
			printf("\nDirection %d has no occluded parts! Choose this direction!\n", dirs_complete.at(0));
			return dirs_complete.at(0);
		}
		else
		{
			// Get the direction with smallest bbox on z-axis
			int best_dir = -1;

			double best_dropped_weighted_area = 1000000.0;

			for (int i = 0; i < dirs_complete.size(); i++)
			{
				int dir_idx = dirs_complete.at(i);

				double dropped_weighted_blocked_area = dirs_weighted_blocked_area.at(dir_idx);
				if (dropped_weighted_blocked_area < best_dropped_weighted_area)
				{
					best_dir = dir_idx;
					best_dropped_weighted_area = dropped_weighted_blocked_area;
				}
				else if (dropped_weighted_blocked_area == best_dropped_weighted_area)
				{
					double best_dir_length = dir_lengths.at(best_dir);
					double dir_length = dir_lengths.at(dir_idx);

					if (dir_length < best_dir_length)
					{
						best_dir = dirs_complete.at(i);
					}
				}
			}

			printf("\nDirection %d has no occluded parts and least slices! Choose this direction!\n", best_dir);
			return best_dir;
		}
	}
	else
	{
		// Compute and rank the cost
		std::string dir_filename = basedir + "/" +
								   std::to_string(level) + "_" +
								   modelname + "_dir_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			double blocked_weighted_area = dirs_weighted_blocked_area.at(d_idx);
			double area_term = blocked_weighted_area / total_weighted_surface_area;

			double cost = area_term;

			if (print_debug_info)
			{
				fprintf(dir_file,
					"dir %d: cost = %f; area term = %f; weighted blocked area = %f; actually blocked area = %f\n",
					d_idx,
					cost,
					area_term,
					blocked_weighted_area,
					inaccessible_area.at(d_idx));
			}

			std::pair<int, double> a_dir_cost(d_idx, cost);
			dirs_cost_set.insert(a_dir_cost);
		}

		ranked_dir_cost.resize(dirs_cost_set.size());
		int idx = 0;
		fprintf(dir_file, "\nRanked dirs: \n");
		for (std::pair<int, double> elem : dirs_cost_set)
		{
			ranked_dir_cost.at(idx) = elem;
			fprintf(dir_file, "%d: dir %d - cost %f\n", idx, elem.first, elem.second);
			idx++;
		}
		fclose(dir_file);

		return -1;
	}
}




void export_visible_surface(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & all_blocked_faces,
	std::string &filename)
{

	std::vector<Eigen::Vector3d> Vs;
	std::vector<Eigen::Vector3i> Fs;

	std::map<int, int> old_V_to_new_V;

	for (int f = 0; f < F.rows(); f++)
	{
		if (std::find(all_blocked_faces.begin(), all_blocked_faces.end(), f) == all_blocked_faces.end())
		{
			Eigen::VectorXi face = F.row(f);

			int old_v1_idx = face[0];
			int old_v2_idx = face[1];
			int old_v3_idx = face[2];

			Eigen::Vector3d v1 = V.row(old_v1_idx).transpose();
			Eigen::Vector3d v2 = V.row(old_v2_idx).transpose();
			Eigen::Vector3d v3 = V.row(old_v3_idx).transpose();

			if (old_V_to_new_V.find(old_v1_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v1);
				int new_v1_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v1_idx, new_v1_idx));
			}

			if (old_V_to_new_V.find(old_v2_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v2);
				int new_v2_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v2_idx, new_v2_idx));
			}

			if (old_V_to_new_V.find(old_v3_idx) == old_V_to_new_V.end())
			{
				Vs.push_back(v3);
				int new_v3_idx = Vs.size() - 1;

				old_V_to_new_V.insert(std::pair<int, int>(old_v3_idx, new_v3_idx));
			}


			Eigen::Vector3i tri;
			tri[0] = old_V_to_new_V.at(old_v1_idx);
			tri[1] = old_V_to_new_V.at(old_v2_idx);
			tri[2] = old_V_to_new_V.at(old_v3_idx);

			Fs.push_back(tri);
		}
	}


	Eigen::MatrixXd V_new;
	Eigen::MatrixXi F_new;
	V_new.resize(Vs.size(), 3);
	F_new.resize(Fs.size(), 3);

	// Write V
	for (int i = 0; i < Vs.size(); i++)
	{
		Eigen::Vector3d v = Vs.at(i);
		V_new.row(i) = v;
	}

	// Write F
	for (int i = 0; i < Fs.size(); i++)
	{
		Eigen::Vector3i f = Fs.at(i);
		F_new.row(i) = f;
	}

	igl::writeOBJ(filename, V_new, F_new);
}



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
	std::vector<Eigen::Vector3d> & visible_points_normals)
{
	// Read sampled points
	Eigen::MatrixXd points_V;
	Eigen::MatrixXi points_F;
	igl::readOBJ(sampled_points_file, points_V, points_F);

	std::vector<int> points_V_f_idx;
	std::ifstream idx_f(sampled_points_idx_file);
	int f;
	while (idx_f >> f)
	{
		points_V_f_idx.push_back(f);
	}

	// Vertices + sampled points
	int total_sampled_points = V.rows() + points_V.rows();

	printf("\nSampled points:\n");
	printf("# V: %d\n", V.rows());
	printf("# sampled points: %d\n", points_V.rows());
	printf("# total sampled point: %d\n\n", total_sampled_points);


	Eigen::MatrixXd ray_points(total_sampled_points, 3);

	int ray_point_idx = 0;
	for (int i = 0; i < V.rows(); i++)
	{
		ray_points.row(ray_point_idx) = V.row(i);
		ray_point_idx += 1;
	}
	for (int i = 0; i < points_V.rows(); i++)
	{
		ray_points.row(ray_point_idx) = points_V.row(i);
		ray_point_idx += 1;
	}


	// Calculate normals for offset
	Eigen::MatrixXd N_faces;
	igl::per_face_normals(V, F, N_faces);

	Eigen::MatrixXd N_vertices;
	compute_vertex_normal(V, F, F_areas, N_faces, N_vertices);


	/// ===========================================================================
	/// Ray tracing
	printf("Occlusion test ----------->\n");
	printf("  ray offest: %f\n", ray_offset);

	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	std::vector<int> invisible_points;
	std::vector<bool> is_visible_points(total_sampled_points, true);

	std::vector<std::vector<ray_hit_count>> ray_hits;
	ray_hits.resize(total_sampled_points);

	for (int r = 0; r < ray_points.rows(); r++)
	{
		std::vector<ray_hit_count> dir_num_hits;
		dir_num_hits.resize(ray_directions.size());

		for (int d = 0; d < ray_directions.size(); d++)
		{
			// Offset rays
			Eigen::RowVector3d ray_pos1;
			Eigen::RowVector3d ray_pos2;
			if (r < V.rows())
			{
				ray_pos1 = ray_points.row(r) + ray_offset * N_vertices.row(r);
				ray_pos2 = ray_points.row(r) - ray_offset * N_vertices.row(r);
			}
			else
			{
				int f_idx = points_V_f_idx.at((r - V.rows()));
				ray_pos1 = ray_points.row(r) + ray_offset * N_faces.row(f_idx);
				ray_pos2 = ray_points.row(r) - ray_offset * N_faces.row(f_idx);
			}

			Eigen::RowVector3d ray_dir = ray_directions.at(d).transpose();

			ray_hit_count a_ray_hit_count;

			std::vector<igl::Hit> hits;
			int num_hits;

			embree.intersectRay(ray_pos1.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
			a_ray_hit_count.ray_hit0 = hits.size();

			hits.clear();
			num_hits = -1;
			embree.intersectRay(ray_pos2.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
			a_ray_hit_count.ray_hit2 = hits.size();

			// Reverse ray direction
			ray_dir = -1.0 * ray_dir;

			hits.clear();
			num_hits = -1;
			embree.intersectRay(ray_pos1.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
			a_ray_hit_count.ray_hit1 = hits.size();

			hits.clear();
			num_hits = -1;
			embree.intersectRay(ray_pos2.cast<float>(), ray_dir.cast<float>(), hits, num_hits);
			a_ray_hit_count.ray_hit3 = hits.size();

			dir_num_hits.at(d) = a_ray_hit_count;
		}

		ray_hits.at(r) = dir_num_hits;

		bool is_all_blocked = true;
		for (int d = 0; d < dir_num_hits.size(); d++)
		{
			ray_hit_count a_ray_hit = dir_num_hits.at(d);
			if (a_ray_hit.ray_hit0 == 0 || a_ray_hit.ray_hit1 == 0 || a_ray_hit.ray_hit2 == 0 || a_ray_hit.ray_hit3 == 0)
			{
				is_all_blocked = false;
				break;
			}
		}

		if (is_all_blocked)
		{
			invisible_points.push_back(r);
			is_visible_points.at(r) = false;
		}
	}


	// Collect visible points
	int num_visible_points = total_sampled_points - invisible_points.size();
	printf("\n# final visible points: %d\n", num_visible_points);

	visible_points.resize(num_visible_points);
	visible_points_hits.resize(num_visible_points);
	visible_points_tris.resize(num_visible_points);
	visible_points_normals.resize(num_visible_points);

	printf("\nCollecting visible points ----------->\n");

	int check_invisible_points = 0;

	int new_point_idx = 0;
	for (int r = 0; r < ray_points.rows(); r++)
	{
		//if (std::find(invisible_points.begin(), invisible_points.end(), r) == invisible_points.end())
		if (is_visible_points.at(r))
		{
			point3D a_point(ray_points(r, 0), ray_points(r, 1), ray_points(r, 2));
			a_point.idx = new_point_idx;

			visible_points.at(new_point_idx) = a_point;

			visible_points_hits.at(new_point_idx) = ray_hits.at(r);

			if (r < V.rows())
			{
				visible_points_tris.at(new_point_idx) = r;
				visible_points_normals.at(new_point_idx) = N_vertices.row(r);
			}
			else
			{
				int f_idx = points_V_f_idx.at((r - V.rows()));
				visible_points_tris.at(new_point_idx) = f_idx;
				visible_points_normals.at(new_point_idx) = N_faces.row(f_idx);
			}

			new_point_idx += 1;
		}
		else
		{
			check_invisible_points += 1;
		}
	}
	assert(invisible_points.size() == check_invisible_points);
}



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
	std::string modelname)
{

	// Get visible points
	std::vector<point3D> visible_points;
	std::vector<std::vector<ray_hit_count>> visible_points_hits;
	std::vector<int> visible_points_tris;
	std::vector<Eigen::Vector3d> visible_points_normals;


	/// Test points
	//visible_points.push_back(point3D(1., 1., 1., 0));
	//visible_points.push_back(point3D(1., 0., 1., 1));
	//visible_points.push_back(point3D(2., 1., 3., 2));
	//visible_points.push_back(point3D(2., 1., 1., 3));
	//visible_points.push_back(point3D(3., 1., 0., 4));
	//visible_points.push_back(point3D(1., 1., 2., 5));
	//visible_points.push_back(point3D(3., 2., 1., 6));
	//visible_points.push_back(point3D(1., 3., 2., 7));
	//
	//std::sort(visible_points.begin(), visible_points.end(), compareX());
	//
	//for (int i = 0; i < visible_points.size(); i++)
	//{
	//	visible_points.at(i).idx_sort = i;
	//	printf("point %d (%f, %f, %f) \n", visible_points.at(i).idx, visible_points.at(i).x, visible_points.at(i).y, visible_points.at(i).z);
	//}
	//visible_points.clear();


	printf("Checking visible points ----------->\n");
	unsigned long start_time = timeGetTime();

	check_visible_points(
		sampled_points_obj_file,
		sampled_points_idx_file,
		V, F, F_areas, 
		dirs,
		ray_offset,
		visible_points,
		visible_points_hits,
		visible_points_tris,
		visible_points_normals);

	unsigned long end_time = timeGetTime();
	unsigned long deltaTicks = end_time - start_time;
	printf("TIME: %d\n\n", deltaTicks);


	// Sort the points
	printf("Sorting visible points ----------->\n");
	start_time = timeGetTime();
	
	//std::sort(visible_points.begin(), visible_points.end(), compareAll);
	std::sort(visible_points.begin(), visible_points.end(), compareX());
	
	end_time = timeGetTime();
	deltaTicks = end_time - start_time;
	printf("TIME: %d\n\n", deltaTicks);

	for (int i = 0; i < visible_points.size(); i++)
	{
		visible_points.at(i).idx_sort = i;
		//printf("point %d (%f, %f, %f) \n", visible_points.at(i).idx, visible_points.at(i).x, visible_points.at(i).y, visible_points.at(i).z);
	}
	

	//std::sort(visible_points.begin(), visible_points.end(), compareX());
	//for (int i = 0; i < visible_points.size(); i++)
	//{
	//	printf("point %d (%f, %f, %f) \n", visible_points.at(i).idx, visible_points.at(i).x, visible_points.at(i).y, visible_points.at(i).z);
	//}
	//
	//std::sort(visible_points.begin(), visible_points.end(), compareY());
	//for (int i = 0; i < visible_points.size(); i++)
	//{
	//	printf("point %d (%f, %f, %f) \n", visible_points.at(i).idx, visible_points.at(i).x, visible_points.at(i).y, visible_points.at(i).z);
	//}
	//
	//std::sort(visible_points.begin(), visible_points.end(), compareZ());
	//for (int i = 0; i < visible_points.size(); i++)
	//{
	//	printf("point %d (%f, %f, %f) \n", visible_points.at(i).idx, visible_points.at(i).x, visible_points.at(i).y, visible_points.at(i).z);
	//}


	// Export
	printf("Export visible points ----------->\n");
	start_time = timeGetTime();

	std::string visible_points_file = basedir + "/" + modelname + "_points_1M_visible.obj";
	std::string visible_points_idx_file = basedir + "/" + modelname + "_points_1M_visible_idx.txt";

	FILE *new_f, *new_idx_f;
	new_f = fopen(visible_points_file.c_str(), "w");
	new_idx_f = fopen(visible_points_idx_file.c_str(), "w");

	if (new_f && new_idx_f)
	{
		// Write V
		for (int i = 0; i < visible_points.size(); i++)
		{
			point3D v = visible_points.at(i);
			fprintf(new_f, "v %f %f %f\n", v.x, v.y, v.z);

			fprintf(new_idx_f, "%d\n", visible_points_tris.at(i));
		}

		fclose(new_f);
		fclose(new_idx_f);
	}
	end_time = timeGetTime();
	deltaTicks = end_time - start_time;
	printf("TIME: %d\n\n", deltaTicks);

	
	//// Construct octree
	//printf("Construct octree ----------->\n\n");
	//std::vector<std::vector<int>> O_PI;
	//Eigen::MatrixXi O_CH;
	//Eigen::MatrixXd O_CN;
	//Eigen::VectorXd O_W;
	//igl::octree(visible_points, O_PI, O_CH, O_CN, O_W);
	//
	//printf("Compute top 1000 nearest neighbor ----------->\n\n");
	//Eigen::MatrixXi KNN_1000;
	//igl::knn(visible_points, 1000, O_PI, O_CH, O_CN, O_W, KNN_1000);


	// Get the rotations
	std::vector<Eigen::Matrix3d> dir_rotations(dirs.size());
	std::vector<double> dir_length(dirs.size());

	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);

		Eigen::Matrix3d rotation = Eigen::Matrix3d::Identity();

		Eigen::Vector3d near_hit_pos;
		Eigen::Vector3d far_hit_pos;


		// Get rotation matrix
		Eigen::Vector3d pole(0.0, 0.0, 1.0);
		// If the slicing dir is not parallel to pole
		double dot_product = dir.dot(pole);
		if (dot_product != 1.0 && dot_product != -1.0)
		{
			Eigen::Vector3d u = dir.cross(pole);
			u.normalize();
			double theta = acos(dir.dot(pole));
			get_rotation_m(u, theta, rotation);
		}


		// Rotate the model
		Eigen::MatrixXd rotated_V = (rotation * V.transpose()).transpose();

		Eigen::Vector3d model_bb_min = rotated_V.colwise().minCoeff();
		Eigen::Vector3d model_bb_max = rotated_V.colwise().maxCoeff();
		double max_z = model_bb_max.z();
		double min_z = model_bb_min.z();

		double total_length = max_z - min_z;
		//printf("dir length bbox: dir %d - length %f\n", d_i, total_length);

		dir_rotations.at(d_i) = rotation;
		dir_length.at(d_i) = total_length;
	}


	// Greedy approach
	std::vector<idx_pair> left_points;
	for (int p = 0; p < visible_points.size(); p++)
	{
		left_points.push_back(idx_pair(visible_points.at(p).idx, visible_points.at(p).idx_sort));
	}

	std::vector<int> selected_dirs;
	std::vector<std::vector<int>> selected_dirs_covered_points;

	int level = 0;
	int last_left_points = left_points.size();

	std::vector<bool> is_covered_points(visible_points.size(), false);

	while (left_points.size() > 0)
	{
		printf("=================================================\n");
		printf("Level %d: Selecting direction ----------->\n", level);
		printf("    #last round left points: %d\n", left_points.size());

		//int count1 = 0;
		//int count2 = 0;
		//for (int i = 0; i < is_covered_points.size(); i++)
		//{
		//	if (is_covered_points.at(i))
		//		count1 += 1;
		//	else
		//		count2 += 1;
		//}
		//printf("  #last round covered points: %d\n", count1);
		//printf("  #last round left points: %d\n", count2);

		std::vector<double> dirs_left_points;
		std::vector<std::vector<int>> dirs_covered_points;

		start_time = timeGetTime();

		// chosen direction greedyly
		int chosen_dir_idx = get_dirs_greedy_by_points(
			left_points,
			visible_points,
			visible_points_hits,
			visible_points_normals,
			dirs,
			dir_length,
			dirs_left_points,
			dirs_covered_points,
			level,
			basedir, debug_basedir, modelname);
		printf("  Finish selecting dir!\n");

		end_time = timeGetTime();
		deltaTicks = end_time - start_time;
		printf("TIME: %d\n\n", deltaTicks);

		// Export
		if (chosen_dir_idx > -1)
		{
			// Export the direction
			printf("Done! All points are visible!\n");
			printf("Exporting dir %d ----------->\n", chosen_dir_idx);
		

			Eigen::Vector3d chosen_dir = dirs.at(chosen_dir_idx);

			Eigen::Matrix3d rot = dir_rotations.at(chosen_dir_idx);
			Eigen::MatrixXd V_rotated = (rot * V.transpose()).transpose();

			std::string outfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + ".obj";
			std::string outfile2 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_aligned.obj";

			igl::writeOBJ(outfile, V, F);
			igl::writeOBJ(outfile2, V_rotated, F);

			Eigen::Matrix3d rot2;
			rot2 << 0.7, -0.7, 0,
					0.7, 0.7, 0,
					0, 0, 1;
			Eigen::MatrixXd V_rotated2 = (rot2 * V_rotated.transpose()).transpose();
			std::string outfile3 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_aligned2.obj";
			igl::writeOBJ(outfile3, V_rotated2, F);

			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			double axis_max = x_max;
			if (axis_max < y_max) axis_max = y_max;
			if (axis_max < z_max) axis_max = z_max;

			std::string bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			//fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			//fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			//fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			//fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", axis_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, axis_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, axis_max);
			fclose(bbf);


			new_bb_min = V_rotated2.colwise().minCoeff();
			new_bb_max = V_rotated2.colwise().maxCoeff();

			x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			axis_max = x_max;
			if (axis_max < y_max) axis_max = y_max;
			if (axis_max < z_max) axis_max = z_max;

			bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(chosen_dir_idx) + "_bb2.txt";
			bbf = fopen(bbfile.c_str(), "w");
			//fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			//fprintf(bbf, "%f %f %f\n", x_max, 0.0, 0.0);
			//fprintf(bbf, "%f %f %f\n", 0.0, y_max, 0.0);
			//fprintf(bbf, "%f %f %f\n", 0.0, 0.0, z_max);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", axis_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, axis_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, axis_max);
			fclose(bbf);


			// Add selected direction
			selected_dirs.push_back(chosen_dir_idx);
			selected_dirs_covered_points.push_back(dirs_covered_points.at(chosen_dir_idx));

			left_points.clear();
			break;
		}
		else
		{
			int most_cover_dir_idx = -chosen_dir_idx - 1;

			printf("Exporting dir %d ----------->\n", most_cover_dir_idx);

			Eigen::Matrix3d rotation = dir_rotations.at(most_cover_dir_idx);
			Eigen::MatrixXd V_rotated = (rotation * V.transpose()).transpose();

			std::string partfilename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(most_cover_dir_idx) + "_aligned.obj";
			std::string partfilename2 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(most_cover_dir_idx) + ".obj";
			igl::writeOBJ(partfilename, V_rotated, F);
			igl::writeOBJ(partfilename2, V, F);

			Eigen::Matrix3d rot2;
			rot2 << 0.7, -0.7, 0,
					0.7, 0.7, 0,
					0, 0, 1;
			Eigen::MatrixXd V_rotated2 = (rot2 * V_rotated.transpose()).transpose();
			std::string partfilename3 = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(most_cover_dir_idx) + "_aligned2.obj";
			igl::writeOBJ(partfilename3, V_rotated2, F);


			Eigen::Vector3d new_bb_min = V_rotated.colwise().minCoeff();
			Eigen::Vector3d new_bb_max = V_rotated.colwise().maxCoeff();

			double x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			double y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			double z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			double axis_max = x_max;
			if (axis_max < y_max) axis_max = y_max;
			if (axis_max < z_max) axis_max = z_max;

			std::string bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(most_cover_dir_idx) + "_bb.txt";
			FILE *bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", axis_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, axis_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, axis_max);
			fclose(bbf);

			
			// New rotate
			new_bb_min = V_rotated2.colwise().minCoeff();
			new_bb_max = V_rotated2.colwise().maxCoeff();

			x_max = std::abs(new_bb_min.x()) < std::abs(new_bb_max.x()) ? abs(new_bb_max.x()) : abs(new_bb_min.x());
			y_max = std::abs(new_bb_min.y()) < std::abs(new_bb_max.y()) ? abs(new_bb_max.y()) : abs(new_bb_min.y());
			z_max = std::abs(new_bb_min.z()) < std::abs(new_bb_max.z()) ? abs(new_bb_max.z()) : abs(new_bb_min.z());

			axis_max = x_max;
			if (axis_max < y_max) axis_max = y_max;
			if (axis_max < z_max) axis_max = z_max;

			bbfile = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_dir_" + std::to_string(most_cover_dir_idx) + "_bb2.txt";
			bbf = fopen(bbfile.c_str(), "w");
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", axis_max, 0.0, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, axis_max, 0.0);
			fprintf(bbf, "%f %f %f\n", 0.0, 0.0, axis_max);
			fclose(bbf);

			// Add selected direction
			selected_dirs.push_back(most_cover_dir_idx);

			// Get the left points
			printf("Get left points ----------->\n");
			start_time = timeGetTime();

			std::vector<int> selected_dir_covered_points;
			selected_dir_covered_points.clear();

			std::vector<int> &most_covered_points = dirs_covered_points.at(most_cover_dir_idx);
			for (int p_idx = 0; p_idx < most_covered_points.size(); p_idx++)
			{
				int p_sort = most_covered_points.at(p_idx);

				if (!is_covered_points.at(p_sort))
				{
					is_covered_points.at(p_sort) = true;
					selected_dir_covered_points.push_back(p_sort);
				}
			}
			
			selected_dirs_covered_points.push_back(selected_dir_covered_points);


			std::vector<idx_pair> current_left_points;
			current_left_points.clear();

			for (int p = 0; p < is_covered_points.size(); p++)
			{
				if (!is_covered_points.at(p))
				{
					int p_original = visible_points.at(p).idx;
					current_left_points.push_back(idx_pair(p_original, p));
				}
			}
			printf("  #current left points: %d\n", current_left_points.size());

			end_time = timeGetTime();
			deltaTicks = end_time - start_time;
			printf("TIME: %d\n\n", deltaTicks);
			
			// Show left points
			//if (print_debug_info)
			//{
				printf("  Export current left points ----------->\n");

				FILE *left_file;
				FILE *current_covered_file;
				std::string left_filename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_left_points.obj";
				std::string current_covered_filename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_before_covered_points.obj";
				left_file = fopen(left_filename.c_str(), "w");
				current_covered_file = fopen(current_covered_filename.c_str(), "w");

				if (current_covered_file)
				{
					// Write V
					for (int i = 0; i < selected_dir_covered_points.size(); i++)
					{
						int p = selected_dir_covered_points.at(i);

						point3D v = visible_points.at(p);
						fprintf(current_covered_file, "v %f %f %f\n", v.x, v.y, v.z);
					}

					fclose(current_covered_file);
				}

				if (left_file)
				{
					// Write V
					for (int i = 0; i < current_left_points.size(); i++)
					{
						int p = current_left_points.at(i).idx_sort;

						point3D v = visible_points.at(p);
						fprintf(left_file, "v %f %f %f\n", v.x, v.y, v.z);
					}

					fclose(left_file);
				}
			//}
		
			printf("Deleting close points ----------->\n");
			std::vector<idx_pair> deleted_left_points;
			left_points.clear();

			start_time = timeGetTime();
			
			delete_close_left_points2(
				range_threshold,
				visible_points,
				is_covered_points,
				current_left_points,
				deleted_left_points,
				left_points);

			end_time = timeGetTime();
			deltaTicks = end_time - start_time;
			printf("TIME: %d\n\n", deltaTicks);


			//delete_close_left_points(
			//	range_threshold, 
			//	visible_points, 
			//	selected_dir_covered_points, 
			//	current_left_points, 
			//	deleted_left_points, 
			//	left_points);


			//delete_close_left_points_octree(
			//	range_threshold,
			//	visible_points,
			//	KNN_1000,
			//	is_covered_points,
			//	current_left_points,
			//	deleted_left_points,
			//	left_points);


			int idx = selected_dirs_covered_points.size() - 1;
			for (int p_idx = 0; p_idx < deleted_left_points.size(); p_idx++)
			{
				int p = deleted_left_points.at(p_idx).idx_sort;
				selected_dirs_covered_points.at(idx).push_back(p);
				if (!is_covered_points.at(p))
				{
					is_covered_points.at(p) = true;
				}
			}
			
			printf("  #deleted left points: %d\n", deleted_left_points.size());
			printf("  #final left points: %d\n\n", left_points.size());
		}

		if (left_points.size() > 0)
		{
			// Show left points
			//if (print_debug_info)
			//{
				printf("Export left points ----------->\n");

				FILE *left_file;
				std::string left_filename = basedir + "/" + modelname + "_level_" + std::to_string(level) + "_final_left_points.obj";
				left_file = fopen(left_filename.c_str(), "w");

				if (left_file)
				{
					// Write V
					for (int i = 0; i < left_points.size(); i++)
					{
						int p = left_points.at(i).idx_sort;

						point3D v = visible_points.at(p);
						fprintf(left_file, "v %f %f %f\n", v.x, v.y, v.z);
					}

					fclose(left_file);
				}
				else
					std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			//}
		}

		if (last_left_points == left_points.size())
		{
			printf("Last round of left points = current round of left points!\n");
			break;
		}

		if (left_points.size() < 0.005 * visible_points.size())
		{
			printf("The left points = %d, < 0.005 of visible points!\n", left_points.size());
			break;
		}

		if ((last_left_points - left_points.size()) < 0.005 * visible_points.size())
		{
			printf("This round only cover < 0.005 of visible points! Stop!\n");
			break;
		}

		last_left_points = left_points.size();

		level += 1;
	}

	printf("\n#selected directions: %d\n", selected_dirs.size());

	std::string dirfile = basedir + "/" + modelname + "_dirs.txt";
	std::string rotationfile = basedir + "/" + modelname + "_dirs_rotations.txt";
	std::string countfile = basedir + "/" + modelname + "_dirs_count_points.txt";

	FILE *f = fopen(dirfile.c_str(), "w");
	FILE *rot_f = fopen(rotationfile.c_str(), "w");
	FILE *count_f = fopen(countfile.c_str(), "w");

	for (int i = 0; i < selected_dirs.size(); i++)
	{
		int dir_idx = selected_dirs.at(i);
		Eigen::Vector3d dir = dirs.at(dir_idx);
		fprintf(f, "dir %d: %f %f %f\n", dir_idx, dir.x(), dir.y(), dir.z());

		int dir_count_points = selected_dirs_covered_points.at(i).size();
		double percentage = (dir_count_points * 1.0) / (visible_points.size());
		fprintf(count_f, "dir %d -> points: %d, percentage: %f, total visible points: %d\n", dir_idx, dir_count_points, percentage, visible_points.size());
		printf("dir %d -> points: %d, percentage: %f, total visible points: %d\n", dir_idx, dir_count_points, percentage, visible_points.size());

		Eigen::Matrix3d rot = dir_rotations.at(dir_idx);
		fprintf(rot_f, "dir %d rotation:\n", dir_idx);
		fprintf(rot_f, "%f %f %f\n", rot(0, 0), rot(0, 1), rot(0, 2));
		fprintf(rot_f, "%f %f %f\n", rot(1, 0), rot(1, 1), rot(1, 2));
		fprintf(rot_f, "%f %f %f\n", rot(2, 0), rot(2, 1), rot(2, 2));
	}
	fclose(f);
	fclose(count_f);
	fclose(rot_f);


	// Create OBJ mesh file
	std::string file_name = basedir + "/" + modelname + "_dirs_points.obj";
	FILE *model_file = fopen(file_name.c_str(), "w");

	std::vector<std::vector<float>> selected_colors;
	selected_colors.resize(selected_dirs.size());

	for (int i = 0; i < selected_dirs.size(); i++)
	{
		float red = rand_num(gen);
		float green = rand_num(gen);
		float blue = rand_num(gen);

		selected_colors.at(i).push_back(red);
		selected_colors.at(i).push_back(green);
		selected_colors.at(i).push_back(blue);
	}

	// Write V
	int total_covered_points = 0;
	for (int i = 0; i < selected_dirs_covered_points.size(); i++)
	{
		std::string covered_file = basedir + "/" + modelname + "_level_" + std::to_string(i) + "_dir_" + std::to_string(selected_dirs.at(i)) + "_covered_points.obj";
		FILE *covered_f = fopen(covered_file.c_str(), "w");

		std::vector<int> covered_points = selected_dirs_covered_points.at(i);
		total_covered_points += covered_points.size();

		for (int p_idx = 0; p_idx < covered_points.size(); p_idx++)
		{
			int p = covered_points.at(p_idx);

			point3D p_pos = visible_points.at(p);
			fprintf(model_file, "v %f %f %f %f %f %f\n", p_pos.x, p_pos.y, p_pos.z, selected_colors.at(i).at(0), selected_colors.at(i).at(1), selected_colors.at(i).at(2));

			fprintf(covered_f, "v %f %f %f %f %f %f\n", p_pos.x, p_pos.y, p_pos.z, selected_colors.at(i).at(0), selected_colors.at(i).at(1), selected_colors.at(i).at(2));
		}

		fclose(covered_f);
	}
	printf("\nTotal covered points: %d\n", total_covered_points);


	std::vector<int> final_left_points;
	for (int i = 0; i < is_covered_points.size(); i++)
	{
		if (!is_covered_points.at(i))
		{
			final_left_points.push_back(i);

			point3D p_pos = visible_points.at(i);
			fprintf(model_file, "v %f %f %f %f %f %f\n", p_pos.x, p_pos.y, p_pos.z, 1.0, 0.0, 0.0);
		}
	}
	printf("Final left points: %d\n", final_left_points.size());

	int total_points = total_covered_points + final_left_points.size();
	printf("Total points: %d, visible points: %d\n", total_points, visible_points.size());

	fclose(model_file);
}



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
	std::string modelname)
{

	// Record the directions that could see all points
	std::vector<int> dirs_complete;
	std::vector<int> dirs_complete_under_threshold;

	dirs_left_points.resize(dirs.size());
	dirs_covered_points.resize(dirs.size());

	std::vector<std::vector<int>> dirs_all_covered_points;
	std::vector<std::vector<int>> dirs_half_covered_points;
	dirs_all_covered_points.resize(dirs.size());
	dirs_half_covered_points.resize(dirs.size());

	std::vector<std::vector<std::pair<int, double>>> dirs_points_cost;
	dirs_points_cost.resize(dirs.size());

	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		Eigen::Vector3d dir = dirs.at(d_idx);
		
		std::vector<int> covered_points;

		std::vector<int> all_covered_points;
		std::vector<int> half_covered_points;

		std::vector<std::pair<int, double>> points_cost;
		
		for (int p_idx = 0; p_idx < left_points.size(); p_idx++)
		{
			int p_original = left_points.at(p_idx).idx;
			int p_sort = left_points.at(p_idx).idx_sort;

			ray_hit_count a_ray_hit = visible_points_hits.at(p_original).at(d_idx);
			if (a_ray_hit.ray_hit0 == 0 || a_ray_hit.ray_hit1 == 0 ||
				a_ray_hit.ray_hit2 == 0 || a_ray_hit.ray_hit3 == 0)
			{
				Eigen::Vector3d normal = visible_points_normals.at(p_original);

				double dot_product = dir.dot(normal);
				double angle_radian = acos(dot_product);
				double angle = angle_radian * (180.0 / M_PI);

				double angle_diff = std::abs(angle - 90.0);
				double angle_diff_radian = angle_diff / (180.0 / M_PI);

				double cost = 1.0;
				if (angle_diff <= 20.0)
				{
					cost = gaussian(angle_diff_radian, 0.35, 0.1);  // radian 0.35 ~= 20 degree
				}


				if (std::abs(angle - 90.0) <= 5.0)
				{
					half_covered_points.push_back(p_sort);
				}
				else
				{
					all_covered_points.push_back(p_sort);
				}

				covered_points.push_back(p_sort);
				points_cost.push_back(std::pair<int, double>(p_sort, cost));
			}
		}

		dirs_covered_points.at(d_idx) = covered_points;

		dirs_all_covered_points.at(d_idx) = all_covered_points;
		dirs_half_covered_points.at(d_idx) = half_covered_points;
		//printf("dir %d: cover %d points\n", d_idx, covered_points.size());

		dirs_points_cost.at(d_idx) = points_cost;

		if (print_debug_info && level == 0)
		{
			std::string outname = debug_basedir + "/" +
								  std::to_string(level) + "_" +
								  modelname + "_dir_" +
								  std::to_string(d_idx) + "_covered_points.obj";

			FILE *file;
			file = fopen(outname.c_str(), "w");

			if (file)
			{
				for (int p_idx = 0; p_idx < all_covered_points.size(); p_idx++)
				{
					int p = all_covered_points.at(p_idx);

					point3D p_pos = visible_points.at(p);
					fprintf(file, "v %f %f %f %f %f %f\n", p_pos.x, p_pos.y, p_pos.z, 0.0, 1.0, 0.0);
				}
				for (int p_idx = 0; p_idx < half_covered_points.size(); p_idx++)
				{
					int p = half_covered_points.at(p_idx);

					point3D p_pos = visible_points.at(p);
					fprintf(file, "v %f %f %f %f %f %f\n", p_pos.x, p_pos.y, p_pos.z, 1.0, 1.0, 0.0);
				}

				fclose(file);
			}
		}

		//int num_covered_points = covered_points.size();
		//int diff_num_points = left_points.size() - covered_points.size();
		//double num_covered_points = all_covered_points.size() * 1.0 + half_covered_points.size() * 0.5;
		//double diff_num_points = left_points.size() * 1.0 - num_covered_points;

		double num_covered_points = 0.0;
		for (int i = 0; i < points_cost.size(); i++)
		{
			num_covered_points += points_cost.at(i).second;
		}
		double diff_num_points = left_points.size() * 1.0 - num_covered_points;


		//if (num_covered_points == left_points.size())
		if (num_covered_points == (left_points.size() * 1.0))
		{
			// All points are visible
			printf("Direction %d: all points are visible!\n", d_idx);
			dirs_complete.push_back(d_idx);
			dirs_left_points.at(d_idx) = 0.0;
		}
		else if (diff_num_points < (0.0001 * left_points.size()))
		{
			// Under 0.01% of left_points
			printf("Direction %d: invisible points are under 0.01% of total left points!\n", d_idx);
			dirs_complete_under_threshold.push_back(d_idx);

			double num_left_points = left_points.size() * 1.0 - covered_points.size() * 1.0;
			dirs_left_points.at(d_idx) = num_left_points;
		}
		else
		{
			dirs_left_points.at(d_idx) = diff_num_points;
		}
	}

	if (dirs_complete.size() > 0)
	{
		if (dirs_complete.size() == 1)
		{
			printf("\nDirection %d has no occluded points! Choose this direction!\n", dirs_complete.at(0));
			return dirs_complete.at(0);
		}
		else
		{
			// Get the direction with smallest bbox on z-axis
			int best_dir = -1;
			double best_dir_length = 1000000.0;

			for (int i = 0; i < dirs_complete.size(); i++)
			{
				int dir_idx = dirs_complete.at(i);

				double dir_length = dirs_lengths.at(dir_idx);
				if (dir_length < best_dir_length)
				{
					best_dir = dirs_complete.at(i);
				}
			}

			printf("\nDirection %d has no occluded points and least slices! Choose this direction!\n", best_dir);
			return best_dir;
		}
	}
	else if (dirs_complete_under_threshold.size() > 0)
	{
		int best_dir = -1;
		double best_num_left_points = 1000000.0;

		for (int i = 0; i < dirs_complete_under_threshold.size(); i++)
		{
			int dir_idx = dirs_complete.at(i);

			double num_left_points = dirs_left_points.at(dir_idx);
			if (num_left_points < best_num_left_points)
			{
				best_dir = dir_idx;
				best_num_left_points = num_left_points;
			}
			else if (num_left_points == best_num_left_points)
			{
				double best_dir_length = dirs_lengths.at(best_dir);
				double dir_length = dirs_lengths.at(dir_idx);

				if (dir_length < best_dir_length)
				{
					best_dir = dirs_complete.at(i);
				}
			}
		}

		printf("\nDirection %d has no occluded points and least slices! Choose this direction!\n", best_dir);
		return best_dir;
	}
	else
	{
		std::string dir_filename = debug_basedir + "/level_" +
								   std::to_string(level) + "_" +
								   modelname + "_dir_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		int best_dir = -1;
		double best_num_left_points = 100000000.0;

		printf("\n");
		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			int num_all_covered_points = dirs_all_covered_points.at(d_idx).size();
			int num_half_covered_points = dirs_half_covered_points.at(d_idx).size();
			
			double num_left_points = dirs_left_points.at(d_idx);

			if (num_left_points < best_num_left_points)
			{
				best_dir = d_idx;
				best_num_left_points = num_left_points;
			}

			//printf("dir %d: left points = %d\n", d_idx, num_left_points);
			//fprintf(dir_file, "dir %d: covered points = %d, half covered points = %d, left points = %f\n", d_idx, num_all_covered_points, num_half_covered_points, num_left_points);
			fprintf(dir_file, "dir %d: left points cost = %f\n", d_idx, num_left_points);

		}
		printf("\n");

		fclose(dir_file);

		printf("Best dir: %d\n", best_dir);

		return -(best_dir + 1);
	}
}



void delete_close_left_points(
	double range_threshold,
	Eigen::MatrixXd & visible_points,
	std::vector<int> & covered_points,
	std::vector<int> & left_points,
	std::vector<int> & deleted_left_points,
	std::vector<int> & final_left_points)
{
	for (int p_idx = 0; p_idx < left_points.size(); p_idx++)
	{
		int p = left_points.at(p_idx);
		//printf("p %d ", p);
		//if (p == 27815 || p == 19361)
		//{
		//	printf("Stop!Debug!\n");
		//}
		Eigen::Vector3d p_pos = visible_points.row(p);

		bool is_left = true;

		for (int n_idx = 0; n_idx < covered_points.size(); n_idx++)
		{
			int p_n = covered_points.at(n_idx);
			Eigen::Vector3d p_n_pos = visible_points.row(p_n);

			double dis = (p_pos - p_n_pos).norm();
			if (dis <= range_threshold)
			{
				// if the p is close to one of p_n
				deleted_left_points.push_back(p);
				is_left = false;
				break;
			}
		}

		if (is_left)
		{
			final_left_points.push_back(p);
		}
	}
}



void delete_close_left_points2(
	double range_threshold,
	std::vector<point3D> & visible_points,
	std::vector<bool> & is_covered_points,
	std::vector<idx_pair> & left_points,
	std::vector<idx_pair> & deleted_left_points,
	std::vector<idx_pair> & final_left_points)
{

	for (int p_idx = 0; p_idx < left_points.size(); p_idx++)
	{
		int p_sort = left_points.at(p_idx).idx_sort;

		point3D p_pos = visible_points.at(p_sort);

		// Binary search for x-axis
		float p_pos_x = p_pos.x;
		float p_pos_x_lower = p_pos_x - range_threshold;
		float p_pos_x_higher = p_pos_x + range_threshold;
		
		int p_pos_x_lower_idx = std::lower_bound(visible_points.begin(), visible_points.end(), p_pos_x_lower, compareX()) - visible_points.begin();
		int p_pos_x_higher_idx = std::upper_bound(visible_points.begin(), visible_points.end(), p_pos_x_higher, compareX()) - visible_points.begin();

		std::vector<point3D> visible_points_in_X_range;
		for (int i = p_pos_x_lower_idx; i < p_pos_x_higher_idx; i++)
		{
			visible_points_in_X_range.push_back(visible_points.at(i));
		}
		std::sort(visible_points_in_X_range.begin(), visible_points_in_X_range.end(), compareY());
		//printf("  #points in X range: %d\n", visible_points_in_X_range.size());

		// Binary search for y-axis
		float p_pos_y = p_pos.y;
		float p_pos_y_lower = p_pos_y - range_threshold;
		float p_pos_y_higher = p_pos_y + range_threshold;

		int p_pos_y_lower_idx = std::lower_bound(visible_points_in_X_range.begin(), visible_points_in_X_range.end(), p_pos_y_lower, compareY()) - visible_points_in_X_range.begin();
		int p_pos_y_higher_idx = std::upper_bound(visible_points_in_X_range.begin(), visible_points_in_X_range.end(), p_pos_y_higher, compareY()) - visible_points_in_X_range.begin();

		std::vector<point3D> visible_points_in_Y_range;
		for (int i = p_pos_y_lower_idx; i < p_pos_y_higher_idx; i++)
		{
			visible_points_in_Y_range.push_back(visible_points_in_X_range.at(i));
		}
		std::sort(visible_points_in_Y_range.begin(), visible_points_in_Y_range.end(), compareZ());
		//printf("    #points in Y range: %d\n", visible_points_in_Y_range.size());

		// Binary search for z-axis
		float p_pos_z = p_pos.z;
		float p_pos_z_lower = p_pos_z - range_threshold;
		float p_pos_z_higher = p_pos_z + range_threshold;

		int p_pos_z_lower_idx = std::lower_bound(visible_points_in_Y_range.begin(), visible_points_in_Y_range.end(), p_pos_z_lower, compareZ()) - visible_points_in_Y_range.begin();
		int p_pos_z_higher_idx = std::upper_bound(visible_points_in_Y_range.begin(), visible_points_in_Y_range.end(), p_pos_z_higher, compareZ()) - visible_points_in_Y_range.begin();

		std::vector<point3D> visible_points_in_Z_range;
		for (int i = p_pos_z_lower_idx; i < p_pos_z_higher_idx; i++)
		{
			visible_points_in_Z_range.push_back(visible_points_in_Y_range.at(i));
		}
		//printf("      #points in Z range: %d\n", visible_points_in_Z_range.size());

		
		bool is_left = true;
		for (int i = 0; i < visible_points_in_Z_range.size(); i++)
		{
			point3D n_pos = visible_points_in_Z_range.at(i);

			float x_2 = (n_pos.x - p_pos.x) * (n_pos.x - p_pos.x);
			float y_2 = (n_pos.y - p_pos.y) * (n_pos.y - p_pos.y);
			float z_2 = (n_pos.z - p_pos.z) * (n_pos.z - p_pos.z);

			float dis = sqrt(x_2 + y_2 + z_2);
			if (dis <= range_threshold)
			{
				// in the range
				int n_pos_sort_idx = n_pos.idx_sort;

				if (is_covered_points.at(n_pos_sort_idx))
				{
					deleted_left_points.push_back(idx_pair(p_pos.idx, p_pos.idx_sort));
					is_left = false;
					break;
				}
			}
		}
		
		if (is_left)
		{
			final_left_points.push_back(idx_pair(p_pos.idx, p_pos.idx_sort));
		}
	}
}


void delete_close_left_points_octree(
	double range_threshold,
	Eigen::MatrixXd & visible_points,
	Eigen::MatrixXi & KNN_1000,
	std::vector<bool> & is_covered,
	std::vector<int> & left_points,
	std::vector<int> & deleted_left_points,
	std::vector<int> & final_left_points)
{
	for (int p_idx = 0; p_idx < left_points.size(); p_idx++)
	{
		int p = left_points.at(p_idx);
		Eigen::Vector3d p_pos = visible_points.row(p);

		bool is_left = true;

		Eigen::VectorXi neighbors = KNN_1000.row(p);
		for (int n_idx = 0; n_idx < neighbors.size(); n_idx++)
		{
			int p_n = neighbors(n_idx);
			Eigen::Vector3d p_n_pos = visible_points.row(p_n);

			double dis = (p_pos - p_n_pos).norm();
			if (dis <= range_threshold)
			{
				if (is_covered.at(p_n))
				{
					// if the p is close to one of p_n
					deleted_left_points.push_back(p);
					is_left = false;
					break;
				}
			}
		}


		if (is_left)
		{
			final_left_points.push_back(p);
		}
	}
}




