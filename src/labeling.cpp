#include "labeling.h"

extern bool print_debug_info;
extern double avg_f_area;
extern double avg_edge_len;


double s_smooth_func(int s1, int s2, int l1, int l2, void *ptr)
{
	SmoothData *data = (SmoothData*)ptr;

	// Smooth function
	if (l1 == l2)
		return 0.0;
	else
		return 2.0;
}



/// ==================================================================
/// Graph cut labeling
/// - label based on accessibility
void labeling(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & ranked_near,
	std::vector<int> & ranked_far,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc)
{
	// Initialize
	dirs_idx_gc.clear();
	
	// Defining a lambda function to compare two pairs. It will compare two pairs using second field
	auto compFunct = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second > elem2.second;
	};

	// Compute the number of accessible faces for each direction
	std::set<std::pair<int, int>, decltype(compFunct)> accessible(compFunct);
	for (int i = 0; i < dirs.size(); i++)
	{
		int n_faces = 0;
		for (int f = 0; f < F.rows(); f++)
		{
			if (F_accessibility(f, i) != 2)
				n_faces++;
		}
		accessible.insert(std::pair<int, int>(i, n_faces));
	}
	//for (std::pair<int, int> element : accessible)
	//	std::cout << "dir_idx " <<  element.first << " : " << element.second << " accessible faces" << std::endl;
	//std::cout << std::endl;


	/// Output the accessibility of ranked directions
	//for (int i = 0; i < ranked_near.size(); i++)
	//{
	//	int dir_idx = ranked_near.at(i);
	//	std::string mtuname = basedir + "/near_ranking/bimba.mtl";
	//	std::string outname = basedir + "/near_ranking/bimba_near_" + std::to_string(i) + "_" + std::to_string(dir_idx) + ".obj";
	//	Eigen::VectorXi accessibility = F_accessibility.col(dir_idx);
	//	export_ranked_dirs(outname, mtuname, V, F, accessibility);
	//
	//	outname = basedir + "/near_ranking/bimba_near_" + std::to_string(i) + "_" + std::to_string(dir_idx) + "_dir.obj";
	//	export_directions(outname, dirs.at(dir_idx), V, F, accessibility);
	//}
	//
	//for (int j = 0; j < ranked_far.size(); j++)
	//{
	//	int dir_idx = ranked_far.at(j);
	//	std::string mtuname = basedir + "/far_ranking/bimba.mtl";
	//	std::string outname = basedir + "/far_ranking/bimba_far_" + std::to_string(j) + "_" + std::to_string(dir_idx) + ".obj";
	//	Eigen::VectorXi accessibility = F_accessibility.col(dir_idx);
	//	export_ranked_dirs(outname, mtuname, V, F, accessibility);
	//
	//	outname = basedir + "/far_ranking/bimba_far_" + std::to_string(j) + "_" + std::to_string(dir_idx) + "_dir.obj";
	//	export_directions(outname, dirs.at(dir_idx), V, F, accessibility);
	//}


	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F, TTA, TTiA);

	// Store the labels for each face
	std::vector<int> labels(F.rows(), -1);

	try
	{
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

		// Compute cost for each label
		double cost_unit = 1.0 / n_labels;
		std::vector<std::pair<double, double>> dir_ranking_costs;
		dir_ranking_costs.resize(n_labels);
		for (int i = 0; i < n_labels; i++)
		{
			std::pair<double, double> a_dir_ranking_cost(0.0, 0.0);
			dir_ranking_costs.at(i) = a_dir_ranking_cost;
		}

		for (int i = 0; i < n_labels; i++)
			dir_ranking_costs.at(ranked_near.at(i)).first += cost_unit * i;

		
		for (int i = 0; i < n_labels; i++)
			dir_ranking_costs.at(ranked_far.at(i)).second += cost_unit * i;


		double close_cost = 0.5 * cost_unit;
		std::vector<std::pair<double, double>> dir_close_costs;
		dir_close_costs.resize(n_labels);
		for (int i = 0; i < n_labels; i++)
		{
			std::pair<double, double> a_dir_close_cost(0.0, 0.0);
			dir_close_costs.at(i) = a_dir_close_cost;
		}

		std::vector<int> chosen_dirs_near;
		std::vector<int> chosen_dirs_far;

		for (int i = 0; i < n_labels; i++)
		{
			Eigen::Vector3d cur_dir = dirs.at(ranked_near.at(i));
			
			bool close_to_chosen_dir = false;
			for (int j = 0; j < chosen_dirs_near.size(); j++)
			{
				Eigen::Vector3d chosen_dir = dirs.at(chosen_dirs_near.at(j));
				if (std::abs(cur_dir.dot(chosen_dir)) > cos(M_PI / 9.0))
				{
					close_to_chosen_dir = true;
					break;
				}
			}
			if (close_to_chosen_dir)
				dir_close_costs.at(ranked_near.at(i)).first = close_cost;
			else
			{
				dir_close_costs.at(ranked_near.at(i)).first = 0.0;
				chosen_dirs_near.push_back(ranked_near.at(i));
			}
		}

		for (int i = 0; i < n_labels; i++)
		{
			Eigen::Vector3d cur_dir = dirs.at(ranked_far.at(i));

			bool close_to_chosen_dir = false;
			for (int j = 0; j < chosen_dirs_far.size(); j++)
			{
				Eigen::Vector3d chosen_dir = dirs.at(chosen_dirs_far.at(j));
				if (std::abs(cur_dir.dot(chosen_dir)) > cos(M_PI / 9.0))
				{
					close_to_chosen_dir = true;
					break;
				}
			}
			if (close_to_chosen_dir)
				dir_close_costs.at(ranked_near.at(i)).second = close_cost;
			else
			{
				dir_close_costs.at(ranked_near.at(i)).second = 0.0;
				chosen_dirs_far.push_back(ranked_far.at(i));
			}
		}
		
		
		// Defining a lambda function to compare two pairs. It will compare two pairs using second field
		auto compFunct = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
		{
			return elem1.second < elem2.second;
		};
		std::set<std::pair<int, double>, decltype(compFunct)> dir_cost(compFunct);

		for (int i = 0; i < n_labels; i++)
		{
			//printf("dir %d => [near rank cost: %f; far rank cost: %f; near close cost: %f; far close cost: %f]\n",
			//	i,
			//	dir_ranking_costs.at(i).first, dir_ranking_costs.at(i).second,
			//	dir_close_costs.at(i).first, dir_close_costs.at(i).second);

			double total_cost = dir_ranking_costs.at(i).first +
				dir_ranking_costs.at(i).second +
				dir_close_costs.at(i).first +
				dir_close_costs.at(i).second;
			std::pair<int, double> a_dir_cost(i, total_cost);
			dir_cost.insert(a_dir_cost);
		}
		//std::cout << std::endl;
		

		/// Output ranked directions
		//int rank = 0;
		//for (std::pair<int, double> elem : dir_cost)
		//{
		//	std::cout << "dir " << elem.first << " : " << elem.second << std::endl;
		//	
		//	int dir_idx = elem.first;
		//	std::string mtuname = basedir + "/bimba.mtl";
		//	std::string outname = basedir + "/bimba_cost_" + std::to_string(rank) + "_" + std::to_string(dir_idx) + ".obj";
		//	Eigen::VectorXi accessibility = F_accessibility.col(dir_idx);
		//	export_ranked_dirs(outname, mtuname, V, F, accessibility);
		//	rank++;
		//}


		// Set data terms
		for (int t = 0; t < F.rows(); t++)
		{
			for (int label = 0; label < n_labels; label++)
			{
				double cost = 0.0;

				// - if a face is blocked along with this direction (label)
				//	 the cost is very high assigning this direction (label) to this face
				// - if a face is not blocked along with this direction (label)
				//   the cost is 0
				if (F_accessibility(t, label) == 2)
					cost = 10000.0;
				else
				{
					cost += dir_ranking_costs.at(label).first + dir_ranking_costs.at(label).second;
					cost += dir_close_costs.at(label).first + dir_close_costs.at(label).second;
				}

				gc->setDataCost(t, label, cost);
			}
		}


		//// The default smooth cost: if label_i == label_j, cost = 0; otherwise, cost = 1
		//// Smooth cost
		//SmoothData data(dirs);	
		//gc->setSmoothCost(&s_smooth_func, (void*) &data);


		// Solve the graph cut problem
		double energy = gc->swap(-1);
		//std::cout << "graph cut energy: " << energy << std::endl;

		// Get the labels for each face
		for (int t = 0; t < F.rows(); t++)
			labels.at(t) = gc->whatLabel(t);

	}
	catch (GCException e)
	{
		//std::cout << "\n\n!!!GRAPH-CUT EXCEPTION!!!\nCheck logfile\n\n" << std::endl;
		e.Report();
	}


	// Find the unique labels
	std::map<int, int> n_faces_to_label;
	for (int i = 0; i < F.rows(); i++)
	{
		int label = labels.at(i);
		if (n_faces_to_label.find(label) != n_faces_to_label.end())
			n_faces_to_label.at(label) += 1;
		else
			n_faces_to_label.insert(std::pair<int, int>(label, 1));
	}
	
	for (std::pair<int, int> element : n_faces_to_label)
	{
		//printf("label %d: %d faces\n", element.first, element.second);
		dirs_idx_gc.push_back(element.first);
	}

	simple_export_to_OBJ_GC(dirs_idx_gc, basedir, modelname, V, F, dirs, labels);
}




/// ==================================================================
/// Ranking the label based on how far it can go without 
/// encountering blocked areas
void rank_labels_by_dis(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double surface_area,
	std::vector<bool> & is_cutting_face,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<int> & ranked_near,
	std::vector<int> & ranked_far)
{
	// Initialize
	ranked_near.resize(dirs.size());
	ranked_far.resize(dirs.size());

	// Defining a lambda function to compare two pairs. It will compare two pairs using second field
	auto compFunct = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second > elem2.second;
	};

	std::set<std::pair<int, double>, decltype(compFunct)> dir_near(compFunct);
	std::set<std::pair<int, double>, decltype(compFunct)> dir_far(compFunct);

	for (int d_i = 0; d_i < dirs.size(); d_i++)
	{
		Eigen::Vector3d dir = dirs.at(d_i);
		Eigen::VectorXi accessibility = F_accessibility.col(d_i);

		Eigen::Vector3d near_hit_pos = dir_near_hit_pos.at(d_i);
		Eigen::Vector3d far_hit_pos = dir_far_hit_pos.at(d_i);

		double near_dis = 10000.0, far_dis = 10000.0;

		// Get the blocked faces
		std::vector<int> blocked_F;
		blocked_F.clear();
		for (int f = 0; f < accessibility.rows(); f++)
		{
			if (accessibility(f) == 2)
				blocked_F.push_back(f);
		}

		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi F_blocked;
			F_blocked.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				F_blocked.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(F_blocked, blocked_components);
			int n_components = blocked_components.maxCoeff() + 1;

			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < blocked_components.rows(); i++)
			{
				int c_idx = blocked_components[i];
				blocked_component_faces.at(c_idx).push_back(F_blocked.row(i));

				if (!is_cutting_face.at(blocked_F.at(i)))
					blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
			}

			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				double area = blocked_component_area.at(comp);
				if (area > 0.0005 * surface_area)
				{
					for (int f = 0; f < faces.size(); f++)
					{
						Eigen::Vector3i face = faces.at(f);
						for (int iter = 0; iter < 3; iter++)
						{
							Eigen::Vector3d v = V.row(face(iter));

							Eigen::Vector3d v_near = v - near_hit_pos;
							Eigen::Vector3d v_far = v - far_hit_pos;

							double dis_near = v_near.dot(dir);
							double dis_far = v_far.dot(-1.0 * dir);

							if (dis_near < near_dis)
								near_dis = dis_near;

							if (dis_far < far_dis)
								far_dis = dis_far;
						}
					}
				}
			}
		}

		// If there is no blocked faces
		// the near_dis and far_dis will be default 10000
		dir_near.insert(std::pair<int, double>(d_i, near_dis));
		dir_far.insert(std::pair<int, double>(d_i, far_dis));
	}

	//std::cout << "Distance ranking from near: " << std::endl;
	int idx = 0;
	for (std::pair<int, double> elem : dir_near)
	{
		//std::cout << "dir " << elem.first << " : " << elem.second << std::endl;
		ranked_near.at(idx) = elem.first;
		idx++;
	}
	//std::cout << std::endl;
	//std::cout << "Distance ranking from far: " << std::endl;
	idx = 0;
	for (std::pair<int, double> elem : dir_far)
	{
		//std::cout << "dir " << elem.first << " : " << elem.second << std::endl;
		ranked_far.at(idx) = elem.first;
		idx++;
	}
}




int get_cost_dirs(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double area_tolerance,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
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
	bool rounding,
	int slice_level,
	int m_c_idx,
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
				if (!is_cutting_face.at(f))
				{
					blocked_F.push_back(f);
					blocked_area += (0.5 * F_areas(f));
				}
			}
		}
		inaccessible_area.at(d_idx) = blocked_area;

		// If there is no blocked face
		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi F_blocked;
			F_blocked.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				F_blocked.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(F_blocked, blocked_components);
			int n_components = blocked_components.maxCoeff() + 1;


			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_faces_idx;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_faces_idx.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < F_blocked.rows(); i++)
			{
				if (!is_cutting_face.at(blocked_F.at(i)))
				{
					int c_idx = blocked_components[i];
					blocked_component_faces.at(c_idx).push_back(F_blocked.row(i));
					blocked_component_faces_idx.at(c_idx).push_back(blocked_F.at(i));
					blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
				}
			}

			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> faces_idx = blocked_component_faces_idx.at(comp);

				double area = blocked_component_area.at(comp);
				if (area > area_tolerance)
				{
					double start_dis = 10000.0;
					double end_dis = -10000.0;

					for (int f = 0; f < faces.size(); f++)
					{
						if (!is_cutting_face.at(faces_idx.at(f)))
						{
							//Eigen::Vector3i face = faces.at(f);
							//int f_idx = faces_idx.at(f);
							//
							//for (int v = 0; v < 3; v++)
							//{
							//	Eigen::Vector3d v_i = V.row(F(f_idx, v));
							//	Eigen::Vector3d dis_vec = v_i - near_pos;
							//	double distance = dis_vec.dot(dir);
							//
							//	if (distance < start_dis)
							//		start_dis = distance;
							//
							//	if (distance > end_dis)
							//		end_dis = distance;
							//}

							Eigen::Vector3d f_centroid;
							get_tri_centroid(faces_idx.at(f), V, F, f_centroid);

							Eigen::Vector3d dis_vec = f_centroid - near_pos;
							double distance = dis_vec.dot(dir);

							if (distance < start_dis)
								start_dis = distance;

							if (distance > end_dis)
								end_dis = distance;
						}
					}

					std::pair<double, double> interval(start_dis, end_dis);
					blocked_interval_set.insert(interval);
				}
				else
				{
					//if (area > 0.5 * area_tolerance)
					//{
					//	for (int f = 0; f < faces_idx.size(); f++)
					//		half_dropped_blocked_faces.push_back(faces_idx.at(f));
					//}
					//else
					//{
					//	for (int f = 0; f < faces_idx.size(); f++)
					//		dropped_blocked_faces.push_back(faces_idx.at(f));
					//}

					for (int f = 0; f < faces_idx.size(); f++)
						dropped_blocked_faces.push_back(faces_idx.at(f));
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			/* OUTPUT START END POSITIONS AND PATH*/
			//if (print_debug_info)
			//{
				//Eigen::RowVector3d rotated_near_pos;
				//Eigen::RowVector3d rotated_far_pos;
				//Eigen::Vector3d pole(0.0, -1.0, 0.0);
				//Eigen::MatrixXd rotated_V;
				//Eigen::Vector3d slice_bb_min;
				//
				//// Get the rotation matrix
				//Eigen::Vector3d u = pole.cross(dir);
				//u.normalize();
				//double theta = acos(pole.dot(dir));
				//
				//Eigen::Matrix3d rot;
				//if (dir == pole)
				//	rot = Eigen::Matrix3d::Identity();
				//else if (dir == -pole)
				//{
				//	rot = Eigen::Matrix3d::Identity();
				//	rot(1, 1) = -1.0;
				//	rot(2, 2) = -1.0;
				//}
				//else
				//	get_rotation_m(u, theta, rot);
				//
				//rotated_near_pos = near_pos.transpose() * rot;
				//rotated_far_pos = far_pos.transpose() * rot;
				//
				//// Rotate the slice 
				//rotated_V = V * rot;
				//
				//// Move to origin
				//slice_bb_min = rotated_V.colwise().minCoeff();
				//rotated_near_pos = rotated_near_pos - Eigen::RowVector3d(0.0, slice_bb_min.y(), 0.0);
				//rotated_far_pos = rotated_far_pos - Eigen::RowVector3d(0.0, slice_bb_min.y(), 0.0);
				//
				//// Output start and end positions
				//outname = basedir + "/" + modelname + "_" + std::to_string(d_idx) + "_start_end_pos.obj";
				//FILE *hitting_pos_file;
				//hitting_pos_file = fopen(outname.c_str(), "w");
				//fprintf(hitting_pos_file, "v %f %f %f\n", rotated_near_pos.x(), rotated_near_pos.y(), rotated_near_pos.z());
				//fprintf(hitting_pos_file, "v %f %f %f\n", rotated_far_pos.x(), rotated_far_pos.y(), rotated_far_pos.z());
				//fclose(hitting_pos_file);
				//
				//// Output the path
				//rotated_near_pos = rotated_near_pos - Eigen::RowVector3d(rotated_near_pos.x(), 0.0, 0.0);
				//outname = basedir + "/" + modelname + "_" + std::to_string(d_idx) + "_path.obj";
				//FILE * path_file;
				//path_file = fopen(outname.c_str(), "w");
				//fprintf(path_file, "v %f %f %f\n", rotated_near_pos.x(), rotated_near_pos.y(), rotated_near_pos.z());
				//Eigen::Vector3d end_pos = rotated_near_pos.transpose() + path.dot(dir) * pole;
				//fprintf(path_file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
				//fprintf(path_file, "l %d %d\n", 1, 2);
				//fclose(path_file);
			//}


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

				// Round blocked intervals to slice-size (thickness)
				if (rounding)
				{
					// store the blocked intervals
					std::multiset<std::pair<double, double>, decltype(compFunct2)> rounded_blocked_interval_set(compFunct2);

					// Grow intervals to times of thickness
					for (int i = 0; i < blocked_interval.size(); i++)
					{
						double start_dis = blocked_interval.at(i).first;
						double end_dis = blocked_interval.at(i).second;

						int num_slices = std::ceil((end_dis - start_dis) / thickness);
						double mid_dis = (start_dis + end_dis) * 0.5;

						double slice_thick_half = (num_slices * thickness) * 0.5;
						double new_start_dis = mid_dis - slice_thick_half;
						double new_end_dis = mid_dis + slice_thick_half;

						if (new_start_dis < 0.0)
							new_start_dis = 0.0;
						if (new_end_dis > path.norm())
							new_end_dis = path.norm();

						std::pair<double, double> interval(new_start_dis, new_end_dis);
						rounded_blocked_interval_set.insert(interval);
					}

					// Combine growed intervals
					std::vector<std::pair<double, double>> rounded_blocked_interval;
					if (rounded_blocked_interval_set.size() == 1)
					{
						rounded_blocked_interval.push_back(*(rounded_blocked_interval_set.begin()));
					}
					else
					{
						std::pair<double, double> current_interval(0, 0);
						int idx = 0;

						for (std::pair<double, double> elem : rounded_blocked_interval_set)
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
								//if (dis > 0.05 * thickness)
								if (dis > 0.001)
								{
									rounded_blocked_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
									current_interval.first = elem.first;
									current_interval.second = elem.second;
								}
								else if (current_interval.second < elem.second)
								{
									current_interval.second = elem.second;
								}

								//printf("idx %d: [%f %f]\n", idx, current_interval.first, current_interval.second);

								if (idx == blocked_interval.size() - 1)
									rounded_blocked_interval.push_back(std::pair<double, double>(current_interval.first, current_interval.second));

								idx++;
							}
						}
					}

					blocked_interval = rounded_blocked_interval;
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


				/*OUTPUT INTERVALS*/
				//if (print_debug_info)
				//{
				//	outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(d_idx) + "_blocked_intervals.obj";
				//	FILE *file;
				//	file = fopen(outname.c_str(), "w");
				//	if (file)
				//	{
				//		// Write V
				//		int idx = 1;
				//		for (int i = 0; i < blocked_interval.size(); i++)
				//		{
				//			std::pair<double, double> elem = blocked_interval.at(i);
				//			//Eigen::Vector3d start_pos = rotated_near_pos.transpose() + pole * elem.first;
				//			//Eigen::Vector3d end_pos = rotated_near_pos.transpose() + pole * elem.second;					
				//			
				//			Eigen::Vector3d start_pos = near_pos + dir * elem.first;
				//			Eigen::Vector3d end_pos = near_pos + dir * elem.second;
				//			
				//
				//			fprintf(file, "v %f %f %f\n", start_pos.x(), start_pos.y(), start_pos.z());
				//			fprintf(file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
				//			fprintf(file, "l %d %d\n", idx, idx + 1);
				//			idx += 2;
				//		}
				//	
				//		fclose(file);
				//	}
				//	else
				//		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				//	
				//	outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(d_idx) + "_exposed_intervals.obj";
				//	file = fopen(outname.c_str(), "w");
				//	if (file)
				//	{
				//		// Write V
				//		int idx = 1;
				//		for (int i = 0; i < exposed_interval.size(); i++)
				//		{
				//			std::pair<double, double> elem = exposed_interval.at(i);
				//			//Eigen::Vector3d start_pos = rotated_near_pos.transpose() + pole * elem.first;
				//			//Eigen::Vector3d end_pos = rotated_near_pos.transpose() + pole * elem.second;
				//
				//			Eigen::Vector3d start_pos = near_pos + dir * elem.first;
				//			Eigen::Vector3d end_pos = near_pos + dir * elem.second;
				//
				//			fprintf(file, "v %f %f %f\n", start_pos.x(), start_pos.y(), start_pos.z());
				//			fprintf(file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
				//			fprintf(file, "l %d %d\n", idx, idx + 1);
				//			idx += 2;
				//		}
				//
				//		fclose(file);
				//	}
				//	else
				//		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				//}


				// Calculate the area of triangles that are inside the blocked intervals
				std::vector<int> f_in_blocked_interval(F.rows(), -1);
				std::vector<int> f_in_exposed_interval(F.rows(), -1);

				std::vector<double> weighted_area_in_blocked_interval(blocked_interval.size(), 0.0);
				std::vector<double> weighted_area_in_exposed_interval(exposed_interval.size(), 0.0);

				for (int f = 0; f < F.rows(); f++)
				{
					int interval_idx = -1;

					if (!is_cutting_face.at(f))
					{
						//for (int v = 0; v < 3; v++)
						//{
						//	Eigen::Vector3d v_i = V.row(F(f, v));
						//	Eigen::Vector3d dis_vec = v_i - near_pos;
						//	double dis = dis_vec.dot(dir);
						//
						//	for (int k = 0; k < blocked_interval.size(); k++)
						//	{
						//		if (dis > blocked_interval.at(k).first && dis < blocked_interval.at(k).second)
						//		{
						//			interval_idx = k;
						//			break;
						//		}
						//	}
						//
						//	if (interval_idx > -1)
						//		break;
						//}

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
							//bool find_interval = false;
							//for (int v = 0; v < 3; v++)
							//{
							//	Eigen::Vector3d v_i = V.row(F(f, v));
							//	Eigen::Vector3d dis_vec = v_i - near_pos;
							//	double dis = dis_vec.dot(dir);
							//
							//	for (int k = 0; k < exposed_interval.size(); k++)
							//	{
							//		if (dis >= exposed_interval.at(k).first && dis <= exposed_interval.at(k).second)
							//		{
							//			double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
							//			weighted_area_in_exposed_interval.at(k) += weighted_area;
							//			f_in_exposed_interval.at(f) = k;
							//
							//			find_interval = true;
							//			break;
							//		}
							//	}
							//
							//	if (find_interval)
							//		break;
							//}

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
					else
					{
						f_in_blocked_interval.at(f) = -2;
						f_in_exposed_interval.at(f) = -2;
					}
				}

				dirs_blocked_interval_faces.at(d_idx) = f_in_blocked_interval; // if value = -1, then the face is exposed; if value = -2, the face is cutting interface
				dirs_exposed_interval_faces.at(d_idx) = f_in_exposed_interval; // if value = -1, then the face is blocked; if value = -2, the face is cutting interface

				dirs_blocked_interval_weighted_area.at(d_idx) = weighted_area_in_blocked_interval;
				dirs_exposed_interval_weighted_area.at(d_idx) = weighted_area_in_exposed_interval;


				/* OUTPUT YELLOW/GREY STRIPS */
				if (print_debug_info)
				{
					//Eigen::MatrixXi EV;
					//Eigen::MatrixXi FE;
					//Eigen::MatrixXi EF;
					//igl::edge_topology(V, F, EV, FE, EF);
					//
					//outname = basedir + "/" + 
					//		  std::to_string(slice_level) + "_" + 
					//		  modelname + "_" + 
					//		  std::to_string(m_c_idx) + "_" + 
					//		  std::to_string(d_idx) + "_boundaries_original_orientation.obj";
					//FILE *boundary_line;
					//boundary_line = fopen(outname.c_str(), "w");
					//idx = 1;
					//for (int e = 0; e < EF.rows(); e++)
					//{
					//	int F1 = EF(e, 0);
					//	int F2 = EF(e, 1);
					//	if (((f_in_blocked_interval.at(F1) > -1) && !(f_in_blocked_interval.at(F2) > -1)) ||
					//		(!(f_in_blocked_interval.at(F1) > -1) && (f_in_blocked_interval.at(F2) > -1)))
					//	{
					//		fprintf(boundary_line, "v %f %f %f\n", V.row(EV(e, 0)).x(), V.row(EV(e, 0)).y(), V.row(EV(e, 0)).z());
					//		fprintf(boundary_line, "v %f %f %f\n", V.row(EV(e, 1)).x(), V.row(EV(e, 1)).y(), V.row(EV(e, 1)).z());
					//		fprintf(boundary_line, "l %d %d\n", idx, idx + 1);
					//		idx += 2;
					//	}
					//}
					//fclose(boundary_line);

					
					outname = basedir + "/" +
						std::to_string(slice_level) + "_" +
						modelname + "_" +
						std::to_string(m_c_idx) + "_" +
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
							if (!is_cutting_face.at(f))
							{
								//if (F_accessibility(f, d_idx) == 2)
								//{
								//	if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
								//		//fprintf(file, "%s", "usemtl pink\n");
								//		fprintf(file, "%s", "usemtl gray\n");
								//	else if (std::find(half_dropped_blocked_faces.begin(), half_dropped_blocked_faces.end(), f) != half_dropped_blocked_faces.end())
								//		//fprintf(file, "%s", "usemtl orange\n");
								//		fprintf(file, "%s", "usemtl gray\n");
								//	else
								//		fprintf(file, "%s", "usemtl red\n");
								//}
								//else if (f_in_blocked_interval.at(f) > -1)
								//	fprintf(file, "%s", "usemtl yellow\n");
								//else
								//	fprintf(file, "%s", "usemtl gray\n");								
								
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
			std::to_string(m_c_idx) + "_dir_cost.txt";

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
				fprintf(dir_file, "dir %d: cost = %f; (M/2R) = %f; area term = %f; weighted occluded area (in interval) = %f; actually inaccessible area = %f\n",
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





/// ===============================================================================
/// Grow the intervals to avoid skinny slices
void get_cost_dirs_grown(
	double thin_epsilon,
	double thickness,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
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
	bool is_grow_remainder,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname)
{
	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct = [](const std::pair<int, double> & elem1, const std::pair<int, double> & elem2)
	{
		return elem1.second < elem2.second;
	};

	std::multiset<std::pair<int, double>, decltype(compFunct)> dirs_cost_set(compFunct);

	printf("    Grow intervals to avoid skinny slice...\n");


	double grow_dis = thin_epsilon * 1.0;


	Eigen::MatrixXd N_faces, N_vertices;
	igl::per_face_normals_stable(V, F, N_faces);
	compute_vertex_normal2(V, F, F_areas, is_cutting_face, N_faces, N_vertices);

	std::vector<std::vector<int>> adjVV;
	igl::adjacency_list(F, adjVV);

	std::vector<std::vector<int>> adjVF;
	std::vector<std::vector<int>> adjVI;
	igl::vertex_triangle_adjacency(V.rows(), F, adjVF, adjVI);

	Eigen::MatrixXi adjTT;
	Eigen::MatrixXi adjTTi;
	igl::triangle_triangle_adjacency(F, adjTT, adjTTi);


	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		std::vector<std::pair<double, double>> new_blocked_intervals;
		std::vector<std::pair<double, double>> new_exposed_intervals;

		Eigen::Vector3d dir = dirs.at(d_idx);
		Eigen::Vector3d near_pos = dir_near_hit_pos.at(d_idx);
		Eigen::Vector3d far_pos = dir_far_hit_pos.at(d_idx);
		double path_dis = (far_pos - near_pos).dot(dir);

		std::vector<std::pair<double, double>> blocked_interval = dirs_blocked_interval.at(d_idx);
		std::vector<std::pair<double, double>> exposed_interval = dirs_exposed_interval.at(d_idx);

		//grow_skinny_slice(
		//	thin_epsilon, total_surface_area,
		//	V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
		//	d_idx, dir, near_pos, far_pos, 
		//	is_cutting_face,
		//	blocked_interval, 
		//	exposed_interval,
		//	new_blocked_intervals, 
		//	new_exposed_intervals,
		//	basedir, modelname, slice_level, m_c_idx);		
		
		// 1.0 x H_min
		grow_skinny_slice(
			grow_dis, total_surface_area,
			V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
			d_idx, dir, near_pos, far_pos, 
			is_cutting_face,
			blocked_interval, 
			exposed_interval,
			new_blocked_intervals, 
			new_exposed_intervals,
			basedir, modelname, slice_level, m_c_idx);


		if (is_grow_remainder)
		{
			bool blocked_start, exposed_start;
			if (new_blocked_intervals.size() > 0 && new_blocked_intervals.at(0).first == 0.0)
			{
				blocked_start = true;
				exposed_start = false;
			}
			else
			{
				exposed_start = true;
				blocked_start = false;
			}

			// If width of a grey region leava a slice within thin_epsilon, grow yellow to that slice
			for (int i = 0; i < new_exposed_intervals.size(); i++)
			{
				double start = new_exposed_intervals.at(i).first;
				double end = new_exposed_intervals.at(i).second;
				double interval_dis = end - start;
				double quotients = interval_dis / thickness;

				double remainder = interval_dis - (thickness * std::floor(quotients));

				if (remainder < thin_epsilon)
				{
					if (exposed_start)
					{
						if (i == 0)
						{
							new_exposed_intervals.at(i).second -= remainder;
							new_blocked_intervals.at(i).first -= remainder;
						}
						else if (new_exposed_intervals.at(i).second == path_dis)
						{
							new_exposed_intervals.at(i).first += remainder;
							new_blocked_intervals.at(i - 1).second += remainder;
						}
						else
						{
							new_exposed_intervals.at(i).first += (remainder * 0.5);
							new_exposed_intervals.at(i).second -= (remainder * 0.5);
							new_blocked_intervals.at(i - 1).second += (remainder * 0.5);
							new_blocked_intervals.at(i).first -= (remainder * 0.5);
						}
					}
					else
					{
						if (new_exposed_intervals.at(i).second == path_dis)
						{
							new_exposed_intervals.at(i).first += remainder;
							new_blocked_intervals.at(i).second += remainder;
						}
						else
						{
							new_exposed_intervals.at(i).first += (remainder * 0.5);
							new_exposed_intervals.at(i).second -= (remainder * 0.5);
							new_blocked_intervals.at(i).second += (remainder * 0.5);
							new_blocked_intervals.at(i + 1).first -= (remainder * 0.5);
						}
					}
				}
			}
		}
		
		
		dirs_blocked_interval.at(d_idx) = new_blocked_intervals;
		dirs_exposed_interval.at(d_idx) = new_exposed_intervals;

		// Calculate the area of triangles that are inside the blocked intervals
		std::vector<int> new_f_in_blocked_interval(F.rows(), -1);
		std::vector<int> new_f_in_exposed_interval(F.rows(), -1);

		std::vector<double> new_weighted_area_in_blocked_interval(new_blocked_intervals.size(), 0.0);
		std::vector<double> new_weighted_area_in_exposed_interval(new_exposed_intervals.size(), 0.0);


		for (int f = 0; f < F.rows(); f++)
		{
			int interval_idx = -1;

			if (!is_cutting_face.at(f))
			{
				//for (int v = 0; v < 3; v++)
				//{
				//	Eigen::Vector3d v_i = V.row(F(f, v));
				//	Eigen::Vector3d dis_vec = v_i - near_pos;
				//	double dis = dis_vec.dot(dir);
				//
				//	for (int k = 0; k < new_blocked_intervals.size(); k++)
				//	{
				//		if (dis > new_blocked_intervals.at(k).first && dis < new_blocked_intervals.at(k).second)
				//		{
				//			interval_idx = k;
				//			break;
				//		}
				//	}
				//
				//	if (interval_idx > -1)
				//		break;
				//}

				Eigen::Vector3d f_centroid;
				get_tri_centroid(f, V, F, f_centroid);
				Eigen::Vector3d dis_vec = f_centroid - near_pos;
				double dis = dis_vec.dot(dir);
				for (int k = 0; k < new_blocked_intervals.size(); k++)
				{
					if (dis > new_blocked_intervals.at(k).first && dis < new_blocked_intervals.at(k).second)
					{
						interval_idx = k;
						break;
					}
				}
				new_f_in_blocked_interval.at(f) = interval_idx;

				if (interval_idx > -1)
				{
					double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
					new_weighted_area_in_blocked_interval.at(interval_idx) += weighted_area;
				}
				else
				{
					//bool find_interval = false;
					//
					//for (int v = 0; v < 3; v++)
					//{
					//	Eigen::Vector3d v_i = V.row(F(f, v));
					//	Eigen::Vector3d dis_vec = v_i - near_pos;
					//	double dis = dis_vec.dot(dir);
					//
					//	for (int k = 0; k < new_exposed_intervals.size(); k++)
					//	{
					//		if (dis >= new_exposed_intervals.at(k).first && dis <= new_exposed_intervals.at(k).second)
					//		{
					//			double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
					//			new_weighted_area_in_exposed_interval.at(k) += weighted_area;
					//			new_f_in_exposed_interval.at(f) = k;
					//
					//			find_interval = true;
					//			break;
					//		}
					//	}
					//
					//	if (find_interval)
					//		break;
					//}

					for (int k = 0; k < new_exposed_intervals.size(); k++)
					{
						if (dis >= new_exposed_intervals.at(k).first && dis <= new_exposed_intervals.at(k).second)
						{
							double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
							new_weighted_area_in_exposed_interval.at(k) += weighted_area;
							new_f_in_exposed_interval.at(f) = k;
							break;
						}
					}

				}
			}
			else
			{
				new_f_in_blocked_interval.at(f) = -2;
				new_f_in_exposed_interval.at(f) = -2;
			}
		}


		dirs_blocked_interval_faces.at(d_idx) = new_f_in_blocked_interval; // if value = -1, then the face is exposed; if value = -2, the face is cutting interface
		dirs_exposed_interval_faces.at(d_idx) = new_f_in_exposed_interval; // if value = -1, then the face is blocked; if value = -2, the face is cutting interface

		dirs_blocked_interval_weighted_area.at(d_idx) = new_weighted_area_in_blocked_interval;
		dirs_exposed_interval_weighted_area.at(d_idx) = new_weighted_area_in_exposed_interval;


		/* OUTPUT YELLOW/GREY STRIPS */
		
		if (print_debug_info)
		{
			std::vector<int> dropped_blocked_faces = dirs_dropped_blocked_faces.at(d_idx);

			outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_surface_seg_grow.obj";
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
				//fprintf(mtu_file, "newmtl black\nKd 0.0 0.0 0.0\n");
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
						if (F_accessibility(f, d_idx) == 2)
						{
							//if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
							//	fprintf(file, "%s", "usemtl pink\n");							
							if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end() &&
								new_f_in_blocked_interval.at(f) > -1)
								fprintf(file, "%s", "usemtl yellow\n");
							else if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end() &&
								new_f_in_blocked_interval.at(f) == -1)
								fprintf(file, "%s", "usemtl gray\n");
							else
								fprintf(file, "%s", "usemtl red\n");
						}
						else if (new_f_in_blocked_interval.at(f) > -1)
							fprintf(file, "%s", "usemtl yellow\n");
						else
							fprintf(file, "%s", "usemtl gray\n");



						//if (new_f_in_blocked_interval.at(f) > -1)
						//{
						//	fprintf(file, "%s", "usemtl yellow\n");
						//
						//	if (F_accessibility(f, d_idx) == 2)
						//	{
						//		if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) == dropped_blocked_faces.end())
						//			fprintf(file, "%s", "usemtl red\n");
						//	}
						//}
						//else
						//{
						//	fprintf(file, "%s", "usemtl gray\n");
						//	//fprintf(file, "usemtl %d\n", face_num_non_accessible_dirs.at(f));
						//}

					}
					else
						//fprintf(file, "%s", "usemtl black\n");
						fprintf(file, "%s", "usemtl gray\n");

					fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
				}

				fclose(file);
			}
			else
			{
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			}

		}
	}


	double radius = get_mesh_radius(V);
	double weight_surface_area = 0.0;
	for (int f = 0; f < F.rows(); f++)
	{
		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		weight_surface_area += weighted_area;
	}


	// Compute and rank the cost
	std::string dir_filename = basedir + "/" +
		std::to_string(slice_level) + "_" +
		modelname + "_" +
		std::to_string(m_c_idx) + "_dir_cost_grow.txt";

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
			fprintf(dir_file,"dir %d: cost = %f; (M/2R) = %f; area term = %f; weighted occluded area (in interval) = %f\n",
					d_idx,
					cost,
					num_slice_term,
					area_term,
					area_weight_occluded);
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
		fprintf(dir_file, "dir %d: cost %f\n", elem.first, elem.second);
		idx++;
	}

	fclose(dir_file);
}




/// ==================================================================
/// Graph cut labeling based on intervals
void labeling2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc,
	std::vector<int> & faces_labeled_dir)
{
	// Initialize
	dirs_idx_gc.clear();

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
			if (!is_cutting_face.at(f))
			{
				for (int i = 0; i < 3; i++)
				{
					int neigh_f = TTA(f, i);
					if (neigh_f != -1 && !is_cutting_face.at(neigh_f))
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
		}

		//// Compute cost for close labels
		//std::cout << "\nComputing close cost..." << std::endl;
		//double cost_unit = 10.0 / n_labels;
		//double close_cost = cost_unit;
		
		std::vector<double> close_costs(n_labels, 0.0);   // disable close cost
		
		//std::vector<int> chosen_dirs;
		//for (int i = 0; i < n_labels; i++)
		//{
		//	Eigen::Vector3d cur_dir = dirs.at(ranked_dirs_cost.at(i).first);
		//
		//	bool close_to_chosen_dir = false;
		//	for (int j = 0; j < chosen_dirs.size(); j++)
		//	{
		//		Eigen::Vector3d chosen_dir = dirs.at(chosen_dirs.at(j));
		//		if (std::abs(cur_dir.dot(chosen_dir)) > cos(M_PI / 9.0))
		//		{
		//			close_to_chosen_dir = true;
		//			break;
		//		}
		//	}
		//	if (close_to_chosen_dir)
		//		close_costs.at(ranked_dirs_cost.at(i).first) = close_cost;
		//	else
		//	{
		//		close_costs.at(ranked_dirs_cost.at(i).first) = 0.0;
		//		chosen_dirs.push_back(ranked_dirs_cost.at(i).first);
		//	}
		//}

		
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
				if (!is_cutting_face.at(f))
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
		}
		//std::cout << "\nAssign binary cost...\n" << std::endl;

		// The default smooth cost: if label_i == label_j, cost = 0; otherwise, cost = 1
		// Smooth cost
		SmoothData data(dirs);	
		gc->setSmoothCost(&s_smooth_func, (void*) &data);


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
	std::unordered_map<int, int> n_faces_to_label;
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		if (n_faces_to_label.find(label) != n_faces_to_label.end())
			n_faces_to_label.at(label) += 1;
		else
			n_faces_to_label.insert(std::pair<int, int>(label, 1));
	}

	for (std::pair<int, int> element : n_faces_to_label)
	{
		//printf("label %d: %d faces\n", element.first, element.second);
		dirs_idx_gc.push_back(element.first);
	}

	simple_export_to_OBJ_GC(dirs_idx_gc, basedir, modelname, V, F, dirs, faces_labeled_dir);
}




int get_cost_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	double thickness,
	double area_tolerance,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname)
{
	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct1 = [](const COST_INFO & elem1, const COST_INFO & elem2)
	{
		return elem1.cost < elem2.cost;
	};

	// Defining a lambda comparison function to sort the intervals
	auto compFunct2 = [](const std::pair<double, double> & interval1, const std::pair<double, double> & interval2)
	{
		return interval1.first < interval2.first;
	};

	std::multiset<COST_INFO, decltype(compFunct1)> dirs_strips_cost_set(compFunct1);

	dirs_blocked_interval.resize(dirs.size());
	dirs_blocked_interval_weighted_area.resize(dirs.size());
	dirs_blocked_interval_faces.resize(dirs.size());
	
	dirs_exposed_interval.resize(dirs.size());
	dirs_exposed_interval_weighted_area.resize(dirs.size());
	dirs_exposed_interval_faces.resize(dirs.size());
	
	dirs_dropped_blocked_faces.resize(dirs.size());

	std::vector<std::vector<std::pair<double, double>>> dirs_intervals;
	dirs_intervals.resize(dirs.size());

	std::vector<std::vector<int>> dirs_intervals_type;
	dirs_intervals_type.resize(dirs.size());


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
				if (!is_cutting_face.at(f))
				{
					blocked_F.push_back(f);
					blocked_area += (0.5 * F_areas(f));
				}
			}
		}
		inaccessible_area.at(d_idx) = blocked_area;

		// If there are blocked faces
		if (blocked_F.size() > 0)
		{
			// Convert blocked faces to matrix
			Eigen::MatrixXi F_blocked;
			F_blocked.resize(blocked_F.size(), 3);
			for (int i = 0; i < blocked_F.size(); i++)
				F_blocked.row(i) = F.row(blocked_F.at(i));


			// Divide the blocked faces into connected component
			Eigen::VectorXi blocked_components;
			igl::facet_components(F_blocked, blocked_components);
			int n_components = blocked_components.maxCoeff() + 1;


			// Connected component to faces
			std::vector<std::vector<Eigen::Vector3i>> blocked_component_faces;
			std::vector<std::vector<int>> blocked_component_faces_idx;
			std::vector<double> blocked_component_area;
			blocked_component_faces.resize(n_components);
			blocked_component_faces_idx.resize(n_components);
			blocked_component_area.resize(n_components, 0.0);

			for (int i = 0; i < F_blocked.rows(); i++)
			{
				if (!is_cutting_face.at(blocked_F.at(i)))
				{
					int c_idx = blocked_components[i];
					blocked_component_faces.at(c_idx).push_back(F_blocked.row(i));
					blocked_component_faces_idx.at(c_idx).push_back(blocked_F.at(i));
					blocked_component_area.at(c_idx) += (0.5 * F_areas(blocked_F.at(i)));
				}
			}

			// Get the sorted distance
			for (int comp = 0; comp < n_components; comp++)
			{
				std::vector<Eigen::Vector3i> faces = blocked_component_faces.at(comp);
				std::vector<int> faces_idx = blocked_component_faces_idx.at(comp);

				double area = blocked_component_area.at(comp);
				if (area > area_tolerance)
				{
					double start_dis = 10000.0;
					double end_dis = -10000.0;

					for (int f = 0; f < faces.size(); f++)
					{
						if (!is_cutting_face.at(faces_idx.at(f)))
						{
							Eigen::Vector3d f_centroid;
							get_tri_centroid(faces_idx.at(f), V, F, f_centroid);

							Eigen::Vector3d dis_vec = f_centroid - near_pos;
							double distance = dis_vec.dot(dir);

							if (distance < start_dis)
								start_dis = distance;

							if (distance > end_dis)
								end_dis = distance;
						}
					}

					std::pair<double, double> interval(start_dis, end_dis);
					blocked_interval_set.insert(interval);
				}
				else
				{
					// Drop small blocked parts
					for (int f = 0; f < faces_idx.size(); f++)
						dropped_blocked_faces.push_back(faces_idx.at(f));
				}
			}

			dirs_dropped_blocked_faces.at(d_idx) = dropped_blocked_faces;


			// Combine the blocked intervals
			if (blocked_interval_set.size() > 0)
			{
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

					if (elem.first != 0)
					{
						std::pair<double, double> exposed_elem;
						exposed_elem.first = current_dis;
						exposed_elem.second = elem.first;
						exposed_interval.push_back(exposed_elem);
					}

					current_dis = elem.second;
				}
				if (current_dis != path.dot(dir))
				{
					std::pair<double, double> exposed_elem;
					exposed_elem.first = current_dis;
					exposed_elem.second = path.dot(dir);
					exposed_interval.push_back(exposed_elem);
				}
				
				dirs_exposed_interval.at(d_idx) = exposed_interval;

				// Gather all stips that we want to use as label later
				std::vector<std::pair<double, double>> intervals;
				std::vector<int> intervals_type;

				if (blocked_interval.at(0).first == 0)
				{
					for (int block_i = 0; block_i < blocked_interval.size(); block_i++)
					{
						intervals.push_back(blocked_interval.at(block_i));
						intervals_type.push_back(0);

						if (block_i < exposed_interval.size())
						{
							intervals.push_back(exposed_interval.at(block_i));
							intervals_type.push_back(1);
						}
					}
				}
				else
				{
					for (int expose_i = 0; expose_i < exposed_interval.size(); expose_i++)
					{
						intervals.push_back(exposed_interval.at(expose_i));
						intervals_type.push_back(1);
						
						if (expose_i < blocked_interval.size())
						{
							intervals.push_back(blocked_interval.at(expose_i));
							intervals_type.push_back(0);
						}
					}
				}

				dirs_intervals.at(d_idx) = intervals;
				dirs_intervals_type.at(d_idx) = intervals_type;


				// Calculate the area of triangles that are inside the blocked intervals
				std::vector<int> f_in_blocked_interval(F.rows(), -1);
				std::vector<int> f_in_exposed_interval(F.rows(), -1);

				std::vector<double> weighted_area_in_blocked_interval(blocked_interval.size(), 0.0);
				std::vector<double> weighted_area_in_exposed_interval(exposed_interval.size(), 0.0);

				for (int f = 0; f < F.rows(); f++)
				{
					int interval_idx = -1;

					if (!is_cutting_face.at(f))
					{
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
					else
					{
						f_in_blocked_interval.at(f) = -2;
						f_in_exposed_interval.at(f) = -2;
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
						std::to_string(m_c_idx) + "_" +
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
							if (!is_cutting_face.at(f))
							{
								if (F_accessibility(f, d_idx) == 2)
								{
									if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
										fprintf(file, "%s", "usemtl pink\n");
									else
										fprintf(file, "%s", "usemtl red\n");
								}
								else if (f_in_blocked_interval.at(f) > -1)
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
		if (!is_cutting_face.at(f))
		{
			double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
			weight_surface_area += weighted_area;
		}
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
		// Compute and rank the cost per strip
		std::string dir_filename = basedir + "/" +
			std::to_string(slice_level) + "_" +
			modelname + "_" +
			std::to_string(m_c_idx) + "_stripe_cost.txt";

		FILE *dir_file = fopen(dir_filename.c_str(), "w");

		for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
		{
			for (int int_idx = 0; int_idx < dirs_intervals.at(d_idx).size(); int_idx++)
			{
				std::pair<double, double> & a_inteval = dirs_intervals.at(d_idx).at(int_idx);

				double stripe_length = a_inteval.second - a_inteval.first;
				double num_slice_term = stripe_length / (2 * radius);

				double strip_weighted_area = 0.0;
				double area_term = 0.0;

				// Blocked stripe
				if (dirs_intervals_type.at(d_idx).at(int_idx) == 0)
				{
					int interval_idx = int_idx / 2;
					area_term = 1.0 - (dirs_blocked_interval_weighted_area.at(d_idx).at(interval_idx) / weight_surface_area);
					strip_weighted_area = dirs_blocked_interval_weighted_area.at(d_idx).at(interval_idx);
				}
				else
				{
					int interval_idx = int_idx / 2;
					area_term = 1.0 - (dirs_exposed_interval_weighted_area.at(d_idx).at(interval_idx) / weight_surface_area);
					strip_weighted_area = dirs_exposed_interval_weighted_area.at(d_idx).at(interval_idx);
				}

				double dis_term_weight = 0.1;
				double area_term_weight = 0.9;

				double cost = dis_term_weight * num_slice_term + area_term_weight * area_term;

				if (print_debug_info)
				{
					fprintf(dir_file, "dir %d - strip %d: cost = %f; (M/2R) = %f; area term = %f; weighted area = %f\n",
						d_idx,
						int_idx,
						cost,
						num_slice_term,
						area_term,
						strip_weighted_area);
				}

				COST_INFO curr_cost;
				curr_cost.dir_idx = d_idx;
				curr_cost.interval_idx = int_idx;
				curr_cost.interval_type = dirs_intervals_type.at(d_idx).at(int_idx);
				curr_cost.cost = cost;

				dirs_strips_cost_set.insert(curr_cost);
			}
		}

		ranked_dirs_stripes_cost.resize(dirs_strips_cost_set.size());
		int idx = 0;
		fprintf(dir_file, "\nRanked dirs: \n");
		for (COST_INFO elem : dirs_strips_cost_set)
		{
			ranked_dirs_stripes_cost.at(idx) = elem;
			fprintf(dir_file, "%d: dir %d - interval %d => cost %f\n", idx, elem.dir_idx, elem.interval_idx, elem.cost);
			idx++;
		}

		fclose(dir_file);

		return -1;
	}
}






/// ===============================================================================
/// Grow the intervals to avoid skinny slices
void get_cost_stripes_grown(
	double thin_epsilon,
	double thickness,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	double avg_dir_count,
	std::vector<int> & face_num_non_accessible_dirs,
	std::vector<Eigen::Vector3d> & dir_near_hit_pos,
	std::vector<Eigen::Vector3d> & dir_far_hit_pos,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<std::vector<std::pair<double, double>>> & dirs_blocked_interval,
	std::vector<std::vector<double>> & dirs_blocked_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<std::vector<std::pair<double, double>>> & dirs_exposed_interval,
	std::vector<std::vector<double>> & dirs_exposed_interval_weighted_area,
	std::vector<std::vector<int>> & dirs_exposed_interval_faces,
	std::vector<std::vector<int>> & dirs_dropped_blocked_faces,
	bool is_grow_remainder,
	int slice_level,
	int m_c_idx,
	std::string basedir,
	std::string modelname)
{
	std::string outname, mtuname, mtufile;

	// Defining a lambda comparison function to sort the cost descending
	auto compFunct = [](const COST_INFO & elem1, const COST_INFO & elem2)
	{
		return elem1.cost < elem2.cost;
	};

	std::multiset<COST_INFO, decltype(compFunct)> dirs_strips_cost_set(compFunct);

	printf("    Grow intervals to avoid skinny slice...\n");


	double grow_dis = thin_epsilon * 1.0;


	Eigen::MatrixXd N_faces, N_vertices;
	igl::per_face_normals_stable(V, F, N_faces);
	compute_vertex_normal2(V, F, F_areas, is_cutting_face, N_faces, N_vertices);

	std::vector<std::vector<int>> adjVV;
	igl::adjacency_list(F, adjVV);

	std::vector<std::vector<int>> adjVF;
	std::vector<std::vector<int>> adjVI;
	igl::vertex_triangle_adjacency(V.rows(), F, adjVF, adjVI);

	Eigen::MatrixXi adjTT;
	Eigen::MatrixXi adjTTi;
	igl::triangle_triangle_adjacency(F, adjTT, adjTTi);


	std::vector<std::vector<std::pair<double, double>>> dirs_intervals;
	dirs_intervals.resize(dirs.size());

	std::vector<std::vector<int>> dirs_intervals_type;
	dirs_intervals_type.resize(dirs.size());


	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		std::vector<std::pair<double, double>> new_blocked_intervals;
		std::vector<std::pair<double, double>> new_exposed_intervals;

		Eigen::Vector3d dir = dirs.at(d_idx);
		Eigen::Vector3d near_pos = dir_near_hit_pos.at(d_idx);
		Eigen::Vector3d far_pos = dir_far_hit_pos.at(d_idx);
		double path_dis = (far_pos - near_pos).dot(dir);

		std::vector<std::pair<double, double>> blocked_interval = dirs_blocked_interval.at(d_idx);
		std::vector<std::pair<double, double>> exposed_interval = dirs_exposed_interval.at(d_idx);

		//grow_skinny_slice(
		//	thin_epsilon, total_surface_area,
		//	V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
		//	d_idx, dir, near_pos, far_pos, 
		//	is_cutting_face,
		//	blocked_interval, 
		//	exposed_interval,
		//	new_blocked_intervals, 
		//	new_exposed_intervals,
		//	basedir, modelname, slice_level, m_c_idx);		

		// 1.0 x H_min
		grow_skinny_slice(
			grow_dis, total_surface_area,
			V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
			d_idx, dir, near_pos, far_pos,
			is_cutting_face,
			blocked_interval,
			exposed_interval,
			new_blocked_intervals,
			new_exposed_intervals,
			basedir, modelname, slice_level, m_c_idx);


		if (is_grow_remainder)
		{
			bool blocked_start, exposed_start;
			if (new_blocked_intervals.size() > 0 && new_blocked_intervals.at(0).first == 0.0)
			{
				blocked_start = true;
				exposed_start = false;
			}
			else
			{
				exposed_start = true;
				blocked_start = false;
			}

			// If width of a grey region leava a slice within thin_epsilon, grow yellow to that slice
			for (int i = 0; i < new_exposed_intervals.size(); i++)
			{
				double start = new_exposed_intervals.at(i).first;
				double end = new_exposed_intervals.at(i).second;
				double interval_dis = end - start;
				double quotients = interval_dis / thickness;

				double remainder = interval_dis - (thickness * std::floor(quotients));

				if (remainder < thin_epsilon)
				{
					if (exposed_start)
					{
						if (i == 0)
						{
							new_exposed_intervals.at(i).second -= remainder;
							new_blocked_intervals.at(i).first -= remainder;
						}
						else if (new_exposed_intervals.at(i).second == path_dis)
						{
							new_exposed_intervals.at(i).first += remainder;
							new_blocked_intervals.at(i - 1).second += remainder;
						}
						else
						{
							new_exposed_intervals.at(i).first += (remainder * 0.5);
							new_exposed_intervals.at(i).second -= (remainder * 0.5);
							new_blocked_intervals.at(i - 1).second += (remainder * 0.5);
							new_blocked_intervals.at(i).first -= (remainder * 0.5);
						}
					}
					else
					{
						if (new_exposed_intervals.at(i).second == path_dis)
						{
							new_exposed_intervals.at(i).first += remainder;
							new_blocked_intervals.at(i).second += remainder;
						}
						else
						{
							new_exposed_intervals.at(i).first += (remainder * 0.5);
							new_exposed_intervals.at(i).second -= (remainder * 0.5);
							new_blocked_intervals.at(i).second += (remainder * 0.5);
							new_blocked_intervals.at(i + 1).first -= (remainder * 0.5);
						}
					}
				}
			}
		}


		dirs_blocked_interval.at(d_idx) = new_blocked_intervals;
		dirs_exposed_interval.at(d_idx) = new_exposed_intervals;

		if (new_blocked_intervals.at(0).first == 0)
		{
			for (int int_idx = 0; int_idx < new_blocked_intervals.size(); int_idx++)
			{
				dirs_intervals.at(d_idx).push_back(new_blocked_intervals.at(int_idx));
				dirs_intervals_type.at(d_idx).push_back(0);

				if (int_idx < new_exposed_intervals.size())
				{
					dirs_intervals.at(d_idx).push_back(new_exposed_intervals.at(int_idx));
					dirs_intervals_type.at(d_idx).push_back(1);
				}
			}
		}
		else
		{
			for (int int_idx = 0; int_idx < new_exposed_intervals.size(); int_idx++)
			{
				dirs_intervals.at(d_idx).push_back(new_exposed_intervals.at(int_idx));
				dirs_intervals_type.at(d_idx).push_back(1);

				if (int_idx < new_blocked_intervals.size())
				{
					dirs_intervals.at(d_idx).push_back(new_blocked_intervals.at(int_idx));
					dirs_intervals_type.at(d_idx).push_back(0);
				}
			}
		}


		// Calculate the area of triangles that are inside the blocked intervals
		std::vector<int> new_f_in_blocked_interval(F.rows(), -1);
		std::vector<int> new_f_in_exposed_interval(F.rows(), -1);

		std::vector<double> new_weighted_area_in_blocked_interval(new_blocked_intervals.size(), 0.0);
		std::vector<double> new_weighted_area_in_exposed_interval(new_exposed_intervals.size(), 0.0);


		for (int f = 0; f < F.rows(); f++)
		{
			int interval_idx = -1;

			if (!is_cutting_face.at(f))
			{
				Eigen::Vector3d f_centroid;
				get_tri_centroid(f, V, F, f_centroid);
				Eigen::Vector3d dis_vec = f_centroid - near_pos;
				double dis = dis_vec.dot(dir);
				for (int k = 0; k < new_blocked_intervals.size(); k++)
				{
					if (dis > new_blocked_intervals.at(k).first && dis < new_blocked_intervals.at(k).second)
					{
						interval_idx = k;
						break;
					}
				}
				new_f_in_blocked_interval.at(f) = interval_idx;

				if (interval_idx > -1)
				{
					double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
					new_weighted_area_in_blocked_interval.at(interval_idx) += weighted_area;
				}
				else
				{
					for (int k = 0; k < new_exposed_intervals.size(); k++)
					{
						if (dis >= new_exposed_intervals.at(k).first && dis <= new_exposed_intervals.at(k).second)
						{
							double weighted_area = 0.5 * F_areas(f) * std::max(face_num_non_accessible_dirs.at(f) / avg_dir_count, 1.0);
							new_weighted_area_in_exposed_interval.at(k) += weighted_area;
							new_f_in_exposed_interval.at(f) = k;
							break;
						}
					}

				}
			}
			else
			{
				new_f_in_blocked_interval.at(f) = -2;
				new_f_in_exposed_interval.at(f) = -2;
			}
		}


		dirs_blocked_interval_faces.at(d_idx) = new_f_in_blocked_interval; // if value = -1, then the face is exposed; if value = -2, the face is cutting interface
		dirs_exposed_interval_faces.at(d_idx) = new_f_in_exposed_interval; // if value = -1, then the face is blocked; if value = -2, the face is cutting interface

		dirs_blocked_interval_weighted_area.at(d_idx) = new_weighted_area_in_blocked_interval;
		dirs_exposed_interval_weighted_area.at(d_idx) = new_weighted_area_in_exposed_interval;


		/* OUTPUT YELLOW/GREY STRIPS */
		if (print_debug_info)
		{
			std::vector<int> dropped_blocked_faces = dirs_dropped_blocked_faces.at(d_idx);

			outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_surface_seg_grow.obj";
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
				//fprintf(mtu_file, "newmtl black\nKd 0.0 0.0 0.0\n");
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
						if (F_accessibility(f, d_idx) == 2)
						{
							//if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end())
							//	fprintf(file, "%s", "usemtl pink\n");							
							if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end() &&
								new_f_in_blocked_interval.at(f) > -1)
								fprintf(file, "%s", "usemtl yellow\n");
							else if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) != dropped_blocked_faces.end() &&
								new_f_in_blocked_interval.at(f) == -1)
								fprintf(file, "%s", "usemtl gray\n");
							else
								fprintf(file, "%s", "usemtl red\n");
						}
						else if (new_f_in_blocked_interval.at(f) > -1)
							fprintf(file, "%s", "usemtl yellow\n");
						else
							fprintf(file, "%s", "usemtl gray\n");


						//if (new_f_in_blocked_interval.at(f) > -1)
						//{
						//	fprintf(file, "%s", "usemtl yellow\n");
						//
						//	if (F_accessibility(f, d_idx) == 2)
						//	{
						//		if (std::find(dropped_blocked_faces.begin(), dropped_blocked_faces.end(), f) == dropped_blocked_faces.end())
						//			fprintf(file, "%s", "usemtl red\n");
						//	}
						//}
						//else
						//{
						//	fprintf(file, "%s", "usemtl gray\n");
						//	//fprintf(file, "usemtl %d\n", face_num_non_accessible_dirs.at(f));
						//}
					}
					else
						//fprintf(file, "%s", "usemtl black\n");
						fprintf(file, "%s", "usemtl gray\n");

					fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
				}

				fclose(file);
			}
			else
			{
				std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			}

		}
	}


	double radius = get_mesh_radius(V);
	double weight_surface_area = 0.0;
	for (int f = 0; f < F.rows(); f++)
	{
		double weighted_area = F_areas(f) * 0.5 * std::max((face_num_non_accessible_dirs.at(f) / avg_dir_count), 1.0);
		weight_surface_area += weighted_area;
	}


	// Compute and rank the cost
	std::string dir_filename = basedir + "/" +
		std::to_string(slice_level) + "_" +
		modelname + "_" +
		std::to_string(m_c_idx) + "_stripe_cost_grow.txt";

	FILE *dir_file = fopen(dir_filename.c_str(), "w");


	for (int d_idx = 0; d_idx < dirs.size(); d_idx++)
	{
		for (int int_idx = 0; int_idx < dirs_intervals.at(d_idx).size(); int_idx++)
		{
			std::pair<double, double> & a_inteval = dirs_intervals.at(d_idx).at(int_idx);

			double dir_length = a_inteval.second - a_inteval.first;
			double num_slice_term = dir_length / (2 * radius);

			double strip_weighted_area = 0.0;
			double area_term = 0.0;
			if (dirs_intervals_type.at(d_idx).at(int_idx) == 0)
			{
				int interval_idx = int_idx / 2;
				area_term = 1.0 - (dirs_blocked_interval_weighted_area.at(d_idx).at(interval_idx) / weight_surface_area);
				strip_weighted_area = dirs_blocked_interval_weighted_area.at(d_idx).at(interval_idx);
			}
			else
			{
				int interval_idx = int_idx / 2;
				area_term = 1.0 - (dirs_exposed_interval_weighted_area.at(d_idx).at(interval_idx) / weight_surface_area);
				strip_weighted_area = dirs_exposed_interval_weighted_area.at(d_idx).at(interval_idx);
			}

			double dis_term_weight = 0.1;
			double area_term_weight = 0.9;

			double cost = dis_term_weight * num_slice_term + area_term_weight * area_term;

			if (print_debug_info)
			{
				fprintf(dir_file, "dir %d - strip %d: cost = %f; (M/2R) = %f; area term = %f; weighted area = %f\n",
					d_idx,
					int_idx,
					cost,
					num_slice_term,
					area_term,
					strip_weighted_area);
			}

			COST_INFO curr_cost;
			curr_cost.dir_idx = d_idx;
			curr_cost.interval_idx = int_idx;
			curr_cost.interval_type = dirs_intervals_type.at(d_idx).at(int_idx);
			curr_cost.cost = cost;

			dirs_strips_cost_set.insert(curr_cost);
		}
	}


	ranked_dirs_stripes_cost.resize(dirs_strips_cost_set.size());
	int idx = 0;
	fprintf(dir_file, "\nRanked dirs: \n");
	for (COST_INFO elem : dirs_strips_cost_set)
	{
		ranked_dirs_stripes_cost.at(idx) = elem;
		fprintf(dir_file, "%d: dir %d - interval %d => cost %f\n", idx, elem.dir_idx, elem.interval_idx, elem.cost);
		idx++;
	}

	fclose(dir_file);
}









/// ==================================================================
/// Graph cut labeling based on intervals
/// - per strip per direction
void labeling3_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<bool> & is_cutting_face,
	std::vector<COST_INFO> & ranked_dirs_stripes_cost,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval,
	std::string basedir,
	std::string modelname,
	std::vector<int> & dirs_idx_gc,
	std::vector<int> & faces_labeled_dir)
{
	// Initialize
	dirs_idx_gc.clear();

	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F, TTA, TTiA);

	// Store the labels for each face
	faces_labeled_dir.resize(F.rows(), -1);

	try
	{
		int n_nodes = F.rows();

		// All valid strips of every direction
		int n_labels = ranked_dirs_stripes_cost.size();
		
		GCoptimizationGeneralGraph *gc = new GCoptimizationGeneralGraph(n_nodes, n_labels);

		/// Construct graphs (face <-> face )
		for (int f = 0; f < TTA.rows(); f++)
		{
			if (!is_cutting_face.at(f))
			{
				for (int i = 0; i < 3; i++)
				{
					int neigh_f = TTA(f, i);
					if (neigh_f != -1 && !is_cutting_face.at(neigh_f))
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
		}

		//std::cout << "\nAssign unary cost..." << std::endl;
		// Set data terms
		for (int label = 0; label < n_labels; label++)
		{
			int dir_idx = ranked_dirs_stripes_cost.at(label).dir_idx;
			int interval_idx = ranked_dirs_stripes_cost.at(label).interval_idx;
			int interval_type = ranked_dirs_stripes_cost.at(label).interval_type;

			double label_cost = ranked_dirs_stripes_cost.at(label).cost;

			//printf("dir: %d - interval %d - interval type %d\n", dir_idx, interval_idx, interval_type);

			std::vector<int> is_in_blocked_interval = faces_in_blocked_interval.at(dir_idx);
			std::vector<int> is_in_exposed_interval = faces_in_exposed_interval.at(dir_idx);
			
			for (int f = 0; f < F.rows(); f++)
			{
				if (!is_cutting_face.at(f))
				{
					double cost = 0.0;

					if (interval_type == 1)
					{
						// Current label is exposed interval
						if (is_in_exposed_interval.at(f) > -1)
						{
							// Current face is in one of exposed intervals
							int int_idx = interval_idx / 2;
							
							if (int_idx == is_in_exposed_interval.at(f))
							{
								// Current facs is in the current label
								cost = label_cost;
							}
							else
							{
								//cost = 10000.0;
								cost = label_cost;
							}
						}
						else
						{
							// Current face is not in one of exposed intervals
							cost = 10000.0;
						}
					}
					else
					{
						// Current label is blocked interval
						if (is_in_blocked_interval.at(f) > -1)
						{
							// Completely inaccessible
							if (F_accessibility(f, dir_idx) == 2)
							{
								cost = 10000.0;
							}
							// In blocked strips
							else
							{
								int int_idx = interval_idx / 2;
								
								if (int_idx == is_in_blocked_interval.at(f))
								{
									// Current face is in current label
									cost = 10.0 * label_cost;
								}
								else
								{
									cost = 10000.0;
								}
							}
						}
						else
						{
							// Current face is not in one of blocked intervals
							cost = 10000.0;
						}
					}
					
					gc->setDataCost(f, label, cost);
				}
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
	std::unordered_map<int, int> n_faces_to_label;
	for (int i = 0; i < F.rows(); i++)
	{
		int label = faces_labeled_dir.at(i);
		if (n_faces_to_label.find(label) != n_faces_to_label.end())
			n_faces_to_label.at(label) += 1;
		else
			n_faces_to_label.insert(std::pair<int, int>(label, 1));
	}

	for (std::pair<int, int> element : n_faces_to_label)
	{
		//printf("label %d: %d faces\n", element.first, element.second);
		dirs_idx_gc.push_back(element.first);
	}

	simple_export_to_OBJ_GC(dirs_idx_gc, basedir, modelname, V, F, dirs, faces_labeled_dir);
}







double get_overlapping_inaccessible_faces(
	int decompose_level,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_area,
	std::vector<std::vector<int>> & dirs_blocked_interval_faces,
	std::vector<int> & faces_inaccessible_all_directions,
	std::vector<bool> & is_cutting_face,
	std::string basedir,
	std::string modelname)
{
	double all_blocked_area = 0.0;

	faces_inaccessible_all_directions.resize(F.rows(), 0);

	for (int d = 0; d < dirs_blocked_interval_faces.size(); d++)
	{
		std::vector<int> faces_in_blocked_interval = dirs_blocked_interval_faces.at(d);
		for (int f = 0; f < F.rows(); f++)
		{
			if (faces_in_blocked_interval.at(f) > -1)
				faces_inaccessible_all_directions.at(f) += 1;
		}
	}

	for (int f = 0; f < F.rows(); f++)
	{
		if (faces_inaccessible_all_directions.at(f) == dirs_blocked_interval_faces.size() &&
			!is_cutting_face.at(f))
			all_blocked_area += (0.5 * F_area(f));
	}

	std::vector<int> colored_tri;
	for (int f = 0; f < faces_inaccessible_all_directions.size(); f++)
	{
		if (faces_inaccessible_all_directions.at(f) == dirs_blocked_interval_faces.size() &&
			!is_cutting_face.at(f))
			colored_tri.push_back(f);
	}

	if (print_debug_info)
	{
		std::string outname = basedir + "/" + modelname + "_" + std::to_string(decompose_level) + "_overlapping.obj";
		std::string mtuname = modelname + "_overlapping.mtl";
		std::string mtufilename = basedir + "/" + mtuname;
		export_with_colored_tri(outname, mtuname, mtufilename, V, F, colored_tri);
	}

	//if (print_debug_info)
	//{
	//	// Visualize
	//	FILE *mtu_file, *file;
	//	std::string mtu_name, mtu_file_name, file_name;
	//
	//	mtu_name = modelname + "_overlapping_inaccessible.mtl";
	//	mtu_file_name = basedir + "/" + mtu_name;
	//	file_name = basedir + "/" + modelname + "_overlapping_inaccessible.obj";
	//
	//	mtu_file = fopen(mtu_file_name.c_str(), "w");
	//	file = fopen(file_name.c_str(), "w");
	//
	//	if (mtu_file && file)
	//	{
	//		int dir_scale = max_dir_count + 1;
	//		double unit_color = 1.0 / dir_scale;
	//		for (int i = 0; i <= dir_scale; i++)
	//			fprintf(mtu_file, "newmtl %d\nKd %f %f %f\n", i, (dir_scale - i) * unit_color, (dir_scale - i) * unit_color, (dir_scale - i) * unit_color);
	//		fclose(mtu_file);
	//
	//		// Create OBJ mesh file
	//		fprintf(file, "mtllib %s\n", mtu_name.c_str());
	//
	//		// Write V
	//		for (int i = 0; i < (int)V.rows(); i++)
	//			fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
	//
	//		// Write F
	//		for (int f = 0; f < (int)F.rows(); f++)
	//		{
	//			fprintf(file, "usemtl %s\n", std::to_string(faces_inaccessible_all_directions.at(f)).c_str());
	//			fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
	//		}
	//
	//		fclose(file);
	//	}
	//	else
	//		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
	//}

	return all_blocked_area;
}




void grow_skinny_slice(
	double thin_epsilon,
	double total_surface_area,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_areas,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	int dir_idx,
	Eigen::Vector3d & dir,
	Eigen::Vector3d & near_pos,
	Eigen::Vector3d & far_pos,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<double, double>> & blocked_interval,
	std::vector<std::pair<double, double>> & exposed_interval,
	std::vector<std::pair<double, double>> & new_blocked_interval,
	std::vector<std::pair<double, double>> & new_exposed_interval, 
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx)
{

	//std::vector<int> internal_points;

	//for (int i = 0; i < V.rows(); i++)
	//{
	//	std::vector<int> adj_F = adjVF.at(i);
	//	bool has_non_cutting_face = false;
	//	for (int j = 0; j < adj_F.size(); j++)
	//	{
	//		if (!is_cutting_face.at(adj_F.at(j)))
	//		{
	//			has_non_cutting_face = true;
	//		}
	//	}
	//	if (!has_non_cutting_face)
	//	{
	//		internal_points.push_back(i);
	//	}
	//}
	//printf("\n# Internal point: %d\n", internal_points.size());


	std::string outname = modelname + "_near";
	std::vector<int> local_maximum_points_near;
	std::vector<int> saddle_points_near;

	//find_special_points(
	//	V, F, N_vertices, internal_points,
	//	adjVV, adjVF, adjTT, is_cutting_face,
	//	dir, near_pos,
	//	local_maximum_points_near, saddle_points_near,
	//	dir_idx, slice_level, 0, basedir, outname);


	// From far side
	outname = modelname + "_far";
	std::vector<int> local_maximum_points_far;
	std::vector<int> saddle_points_far;
	Eigen::Vector3d slice_dir_reverse = -1.0 * dir;

	//find_special_points(
	//	V, F, N_vertices, internal_points,
	//	adjVV, adjVF, adjTT, is_cutting_face,
	//	slice_dir_reverse, far_pos,
	//	local_maximum_points_near, saddle_points_near,
	//	dir_idx, slice_level, 0, basedir, outname);


	//std::vector<int> local_maximum_points;
	//for (int i = 0; i < local_maximum_points_near.size(); i++)
	//{
	//	int v_idx = local_maximum_points_near.at(i);
	//	if (std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
	//		local_maximum_points.push_back(v_idx);
	//}
	//
	//for (int i = 0; i < local_maximum_points_far.size(); i++)
	//{
	//	int v_idx = local_maximum_points_far.at(i);
	//	if (std::find(local_maximum_points.begin(), local_maximum_points.end(), v_idx) == local_maximum_points.end() &&
	//		std::find(internal_points.begin(), internal_points.end(), v_idx) == internal_points.end())
	//		local_maximum_points.push_back(v_idx);
	//}
	//
	//
	//outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(dir_idx) + "_local_maximum_points.obj";
	//if (print_debug_info)
	//{
	//	printf("All local maximum points: %d\n", local_maximum_points.size());
	//	export_points2(outname, local_maximum_points, V);
	//}


	bool change_grey = true;
	bool change_yellow = true;

	double path_dis = (far_pos - near_pos).dot(dir);

	bool exposed_start = false;
	bool blocked_start = false;

	std::vector<std::pair<double, double>> temp_blocked_interval = blocked_interval;
	std::vector<std::pair<double, double>> temp_exposed_interval = exposed_interval;

	int iteration = 0;


	/// =======================================================================================
	/// Only grow yellow regions (by computation of global local maximum) - new (05/13/2020)
	/*
	change_grey = false;
	do
	{
		new_exposed_interval.clear();
		new_blocked_interval.clear();

		if (temp_blocked_interval.size() > 0 && temp_blocked_interval.at(0).first == 0.0)
		{
			blocked_start = true;
			exposed_start = false;
		}
		else
		{
			exposed_start = true;
			blocked_start = false;
		}


		// Detect if there is small grey strips, and merge neighbor yellow strips
		merge_yellow_interval(thin_epsilon, temp_blocked_interval, new_blocked_interval);
		merge_grey_interval(thin_epsilon, path_dis, new_blocked_interval, new_exposed_interval);

		// positive: distance between near plane; negative: distance between far plane
		std::vector<std::vector<std::pair<int, double>>> interval_v_dis(new_blocked_interval.size());

		for (int i = 0; i < new_blocked_interval.size(); i++)
		{
			double start_dis = new_blocked_interval.at(i).first;
			double end_dis = new_blocked_interval.at(i).second;

			std::vector<int> local_maximum_in_interval;
			for (int j = 0; j < local_maximum_points.size(); j++)
			{
				int v_idx = local_maximum_points.at(j);
				Eigen::Vector3d v_coord = V.row(v_idx);

				Eigen::Vector3d dis_vec = v_coord - near_pos;
				double dis = dis_vec.dot(dir);

				if (dis > start_dis && dis < end_dis)
					local_maximum_in_interval.push_back(v_idx);
			}

			for (int p_id : local_maximum_in_interval)
			{
				//printf("p_id: %d\n", p_id);

				Eigen::Vector3d v_n = N_vertices.row(p_id);
				if (v_n.dot(dir) > 0)
				{
					double shortest_dis_f = 1000.0;
					Eigen::Vector3d dis_vec = V.row(p_id) - near_pos.transpose();

					double dis = dis_vec.dot(dir);
					if (dis < shortest_dis_f)
						shortest_dis_f = dis;


					double height = shortest_dis_f - start_dis;

					std::pair<int, double> v_dis_pair(p_id, height);
					interval_v_dis.at(i).push_back(v_dis_pair);
				}
				else
				{
					double longest_dis_f = -1000.0;

					Eigen::Vector3d dis_vec = V.row(p_id) - near_pos.transpose();
					double dis = dis_vec.dot(dir);
					if (dis > longest_dis_f)
						longest_dis_f = dis;


					double height = (end_dis - longest_dis_f) * -1.0;

					std::pair<int, double> f_dis_pair(p_id, height);
					interval_v_dis.at(i).push_back(f_dis_pair);
				}
			}
		}

		std::vector<std::pair<double, double>> is_intervals_skinny(new_blocked_interval.size());

		std::vector<int> colored_tris;
		colored_tris.clear();
		for (int i = 0; i < new_blocked_interval.size(); i++)
		{
			double min_near_dis;
			double min_far_dis;

			// check yellow, need to find the minimum distance in thin_epsilon
			min_near_dis = 1000.0;
			min_far_dis = 1000.0;


			for (int v = 0; v < interval_v_dis.at(i).size(); v++)
			{
				int v_idx = interval_v_dis.at(i).at(v).first;
				double distance = interval_v_dis.at(i).at(v).second;

				if (distance > 0 && distance < thin_epsilon)
				{
					colored_tris.push_back(v);

					if (distance < min_near_dis)
						min_near_dis = distance;
				}
				else if (distance < 0 && std::abs(distance) < thin_epsilon)
				{
					colored_tris.push_back(v_idx);
					if (distance < min_far_dis)
						min_far_dis = std::abs(distance);
				}
			}

			if (min_near_dis != 1000.0)
				is_intervals_skinny.at(i).first = min_near_dis;
			else
				is_intervals_skinny.at(i).first = -1.0;

			if (min_far_dis != 1000.0)
				is_intervals_skinny.at(i).second = min_far_dis;
			else
				is_intervals_skinny.at(i).second = -1.0;
		}


		bool is_grow = false;
		for (int i = 0; i < new_blocked_interval.size(); i++)
		{
			double start_dis = new_blocked_interval.at(i).first;
			double end_dis = new_blocked_interval.at(i).second;

			double min_near_dis = is_intervals_skinny.at(i).first;
			double min_far_dis = is_intervals_skinny.at(i).second;

			//printf("min_near_dis: %f\n", min_near_dis);
			//printf("min_far_dis: %f\n", min_far_dis);

			if (min_near_dis == -1.0 && min_far_dis == -1.0)
			{
				// Both sides are thick enough
				//printf("Both side are thick!\n");
				continue;
			}
			else
			{
				if (exposed_start)
				{
					if (min_near_dis > -1.0)
					{
						double new_dis = start_dis - (thin_epsilon - min_near_dis + 0.01);
						if (new_dis < 0.0)
							new_dis = 0.0;

						new_blocked_interval.at(i).first = new_dis;
						is_grow = true;
					}

					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = end_dis + (thin_epsilon - min_far_dis + 0.01);
							if (new_dis > path_dis)
								new_dis = path_dis;

							new_blocked_interval.at(i).second = new_dis;
							is_grow = true;
						}
					}
				}
				else if (blocked_start)
				{
					if (min_near_dis > -1.0)
					{
						if (start_dis == 0.0)
						{
							// no way to grow
							//printf("\nFirst blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = start_dis - (thin_epsilon - min_near_dis + 0.01);
							if (new_dis < 0.0)
								new_dis = 0.0;

							new_blocked_interval.at(i).first = new_dis;
							is_grow = true;
						}
					}

					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = end_dis + (thin_epsilon - min_far_dis + 0.01);
							if (new_dis > path_dis)
								new_dis = path_dis;

							new_blocked_interval.at(i).second = new_dis;
							is_grow = true;
						}
					}
				}
			}
		}

		if (!is_grow)
		{
			change_yellow = false;
			temp_blocked_interval = new_blocked_interval;
			temp_exposed_interval = new_exposed_interval;
		}
		else
		{
			merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
			merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);
		}

		iteration++;

	}while (change_grey || change_yellow);
	*/


	/// ===================================================================
	/// Only grow yellow regions (by old computation for local maximum)
	change_grey = false;
	do
	{
		new_exposed_interval.clear();
		new_blocked_interval.clear();

		if (temp_blocked_interval.size() > 0 && temp_blocked_interval.at(0).first == 0.0)
		{
			blocked_start = true;
			exposed_start = false;
		}
		else
		{
			exposed_start = true;
			blocked_start = false;
		}

		// Detect if there is small grey stips
		merge_yellow_interval(thin_epsilon, temp_blocked_interval, new_blocked_interval);
		merge_grey_interval(thin_epsilon, path_dis, new_blocked_interval, new_exposed_interval);


		// First check if the yellows have skinny parts
		std::vector<std::pair<double, double>> is_intervals_skinny;
		is_thin_region(dir, thin_epsilon,
			near_pos, new_blocked_interval,
			V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
			is_cutting_face,
			is_intervals_skinny, total_surface_area,
			basedir, modelname, slice_level, m_c_idx, dir_idx, iteration, 1);


		bool is_grow = false;
		for (int i = 0; i < new_blocked_interval.size(); i++)
		{
			double start_dis = new_blocked_interval.at(i).first;
			double end_dis = new_blocked_interval.at(i).second;

			double min_near_dis = is_intervals_skinny.at(i).first;
			double min_far_dis = is_intervals_skinny.at(i).second;

			if (min_near_dis == -1.0 && min_far_dis == -1.0)
			{
				// Both sides are thick enough
				continue;
			}
			else
			{
				if (exposed_start)
				{
					if (min_near_dis > -1.0)
					{
						double new_dis = start_dis - (thin_epsilon - min_near_dis + 0.01);
						if (new_dis < 0.0)
							new_dis = 0.0;

						new_blocked_interval.at(i).first = new_dis;
						is_grow = true;
					}

					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = end_dis + (thin_epsilon - min_far_dis + 0.01);
							if (new_dis > path_dis)
								new_dis = path_dis;

							new_blocked_interval.at(i).second = new_dis;
							is_grow = true;
						}
					}
				}
				else if (blocked_start)
				{
					if (min_near_dis > -1.0)
					{
						if (start_dis == 0.0)
						{
							// no way to grow
							//printf("\nFirst blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = start_dis - (thin_epsilon - min_near_dis + 0.01);
							if (new_dis < 0.0)
								new_dis = 0.0;

							new_blocked_interval.at(i).first = new_dis;
							is_grow = true;
						}
					}

					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast blocked interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = end_dis + (thin_epsilon - min_far_dis + 0.01);
							if (new_dis > path_dis)
								new_dis = path_dis;

							new_blocked_interval.at(i).second = new_dis;
							is_grow = true;
						}
					}
				}
			}
		}

		if (!is_grow)
		{
			change_yellow = false;
			temp_blocked_interval = new_blocked_interval;
			temp_exposed_interval = new_exposed_interval;
		}
		else
		{
			merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
			merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);
		}

		
		temp_blocked_interval = new_blocked_interval;
		temp_exposed_interval = new_exposed_interval;



		/// Since there is no need to watch out for flat regions
		/// No need to check if grey (valid) strips are too skinny
		/*
		// Check if the grey is too skinny
		if (temp_blocked_interval.size() > 0 && temp_blocked_interval.at(0).first == 0.0)
		{
			blocked_start = true;
			exposed_start = false;
		}
		else
		{
			exposed_start = true;
			blocked_start = false;
		}
		
		
		is_thin_region(dir, thin_epsilon,
			near_pos, temp_exposed_interval,
			V, F, F_areas, N_faces, N_vertices, adjVV, adjVF, adjTT,
			is_cutting_face,
			is_intervals_skinny, total_surface_area,
			basedir, modelname, slice_level, m_c_idx, dir_idx, iteration, 2);
		
		
		is_grow = false;
		for (int i = 0; i < temp_exposed_interval.size(); i++)
		{
			double start_dis = temp_exposed_interval.at(i).first;
			double end_dis = temp_exposed_interval.at(i).second;
		
			double min_near_dis = is_intervals_skinny.at(i).first;
			double min_far_dis = is_intervals_skinny.at(i).second;
		
			if (min_near_dis == -1.0 && min_far_dis == -1.0)
			{
				// Both sides are thick enough
				continue;
			}
			else
			{
				// Grow neighboring yellow
				if (exposed_start)
				{
					if (min_near_dis > -1.0)
					{
						if (start_dis == 0.0)
						{
							// no way to grow
							//printf("\nFirst exposed interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = temp_blocked_interval.at(i - 1).second + (min_near_dis + 0.01);
							if (new_dis > path_dis)
								new_dis = path_dis;
		
							temp_blocked_interval.at(i - 1).second = new_dis;
							is_grow = true;
						}
					}
					
					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast exposed interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = temp_blocked_interval.at(i).first - (min_far_dis + 0.01);
							if (new_dis < 0.0)
								new_dis = 0.0;
		
							temp_blocked_interval.at(i).first = new_dis;
							is_grow = true;
						}
					}
				}
				else if (blocked_start)
				{
					if (min_near_dis > -1.0)
					{
						double new_dis = temp_blocked_interval.at(i).second + (min_near_dis + 0.01);
						if (new_dis > path_dis)
							new_dis = path_dis;
		
						temp_blocked_interval.at(i).second = new_dis;
						is_grow = true;
					}
					
					if (min_far_dis > -1.0)
					{
						if (end_dis == path_dis)
						{
							// no way to grow
							//printf("\nLast exposed interval includes skinny part, but cannot grow any further!\n");
						}
						else
						{
							double new_dis = temp_blocked_interval.at(i + 1).first - (min_far_dis + 0.01);
							if (new_dis < 0.0)
								new_dis = 0.0;
		
							temp_blocked_interval.at(i + 1).first = new_dis;
							is_grow = true;
						}
					}
				}
			}
		}
		
		if (!is_grow)
		{
			change_grey = false;
			new_blocked_interval = temp_blocked_interval;
			new_exposed_interval = temp_exposed_interval;
		}
		else
		{
			merge_yellow_interval(thin_epsilon, temp_blocked_interval, new_blocked_interval);
			merge_grey_interval(thin_epsilon, path_dis, new_blocked_interval, new_exposed_interval);
		}
		*/
			
		

		//temp_blocked_interval = new_blocked_interval;
		//temp_exposed_interval = new_exposed_interval;
		

		if (change_grey || change_yellow)
		{
			/// Output intervals
			//
			//if (print_debug_info)
			//{
			//	std::string outname = basedir + "/" + modelname + "_" + std::to_string(dir_idx) + "_blocked_intervals_new_"+ std::to_string(iteration) + ".obj";
			//	FILE *file;
			//	file = fopen(outname.c_str(), "w");
			//	if (file)
			//	{
			//		// Write V
			//		int idx = 1;
			//		for (int i = 0; i < blocked_interval.size(); i++)
			//		{
			//			std::pair<double, double> elem = blocked_interval.at(i);
			//			Eigen::Vector3d start_pos = near_pos + dir * elem.first;
			//			Eigen::Vector3d end_pos = near_pos+ dir * elem.second;
			//			fprintf(file, "v %f %f %f\n", start_pos.x(), start_pos.y(), start_pos.z());
			//			fprintf(file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
			//			fprintf(file, "l %d %d\n", idx, idx + 1);
			//			idx += 2;
			//		}
			//
			//		fclose(file);
			//	}
			//	else
			//		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			//
			//	outname = basedir + "/" + modelname + "_" + std::to_string(dir_idx) + "_exposed_intervals_new_"+ std::to_string(iteration) +".obj";
			//	file = fopen(outname.c_str(), "w");
			//	if (file)
			//	{
			//		// Write V
			//		int idx = 1;
			//		for (int i = 0; i < exposed_interval.size(); i++)
			//		{
			//			std::pair<double, double> elem = exposed_interval.at(i);
			//			Eigen::Vector3d start_pos = near_pos + dir * elem.first;
			//			Eigen::Vector3d end_pos = near_pos + dir * elem.second;
			//			fprintf(file, "v %f %f %f\n", start_pos.x(), start_pos.y(), start_pos.z());
			//			fprintf(file, "v %f %f %f\n", end_pos.x(), end_pos.y(), end_pos.z());
			//			fprintf(file, "l %d %d\n", idx, idx + 1);
			//			idx += 2;
			//		}
			//
			//		fclose(file);
			//	}
			//	else
			//		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
			//}
			

			// Calculate the area of triangles that are inside the blocked intervals
			std::vector<int> new_f_in_blocked_interval(F.rows(), -1);
			std::vector<int> new_f_in_exposed_interval(F.rows(), -1);

			for (int f = 0; f < F.rows(); f++)
			{
				int interval_idx = -1;

				if (!is_cutting_face.at(f))
				{
					Eigen::Vector3d f_centroid;
					get_tri_centroid(f, V, F, f_centroid);

					Eigen::Vector3d dis_vec = f_centroid - near_pos;
					double dis = dis_vec.dot(dir);

					for (int k = 0; k < new_blocked_interval.size(); k++)
					{
						if (dis > new_blocked_interval.at(k).first && dis < new_blocked_interval.at(k).second)
						{
							interval_idx = k;
							break;
						}
					}
					new_f_in_blocked_interval.at(f) = interval_idx;

					if (interval_idx == -1)
					{
						for (int k = 0; k < new_exposed_interval.size(); k++)
						{
							if (dis >= new_exposed_interval.at(k).first && dis <= new_exposed_interval.at(k).second)
							{
								new_f_in_exposed_interval.at(f) = k;
							}
						}
					}
				}
				else
				{
					new_f_in_blocked_interval.at(f) = -2;
					new_f_in_exposed_interval.at(f) = -2;
				}
			}


			/// OUTPUT YELLOW/GREY STRIPS
			if (print_debug_info)
			{
				
				//Eigen::MatrixXi EV;
				//Eigen::MatrixXi FE;
				//Eigen::MatrixXi EF;
				//igl::edge_topology(V, F, EV, FE, EF);
				//
				//std::string outname = basedir + "/" + modelname + "_" + std::to_string(dir_idx) + "_boundaries_original_orientation_new_" + std::to_string(iteration) + ".obj";
				//FILE *boundary_line;
				//boundary_line = fopen(outname.c_str(), "w");
				//int idx = 1;
				//for (int e = 0; e < EF.rows(); e++)
				//{
				//	int F1 = EF(e, 0);
				//	int F2 = EF(e, 1);
				//	if (((new_f_in_blocked_interval.at(F1) > -1) && !(new_f_in_blocked_interval.at(F2) > -1)) ||
				//		(!(new_f_in_blocked_interval.at(F1) > -1) && (new_f_in_blocked_interval.at(F2) > -1)))
				//	{
				//		fprintf(boundary_line, "v %f %f %f\n", V.row(EV(e, 0)).x(), V.row(EV(e, 0)).y(), V.row(EV(e, 0)).z());
				//		fprintf(boundary_line, "v %f %f %f\n", V.row(EV(e, 1)).x(), V.row(EV(e, 1)).y(), V.row(EV(e, 1)).z());
				//		fprintf(boundary_line, "l %d %d\n", idx, idx + 1);
				//		idx += 2;
				//	}
				//}
				//fclose(boundary_line);
			
				//outname = basedir + "/" + modelname + "_" + std::to_string(dir_idx) + "_surface_seg_new_" + std::to_string(iteration) + ".obj";
				//std::string mtuname = modelname + "_surface_seg.mtl";
				//std::string mtufilename = basedir + "/" + mtuname;
				//
				//FILE *file, *mtu_file;
				//
				//file = fopen(outname.c_str(), "w");
				//mtu_file = fopen(mtufilename.c_str(), "w");
				//
				//if (file)
				//{
				//	// Create MTU color map
				//	fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
				//	fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
				//	fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
				//	fprintf(mtu_file, "newmtl pink\nKd 0.8 0.2 0.5\n");
				//	fclose(mtu_file);
				//
				//	// Create OBJ mesh file
				//	fprintf(file, "mtllib %s\n", mtuname.c_str());
				//
				//	// Write V
				//	for (int i = 0; i < (int)V.rows(); i++)
				//		fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
				//
				//	// Write F
				//	for (int f = 0; f < (int)F.rows(); f++)
				//	{
				//		if (!is_cutting_face.at(f))
				//		{
				//			if (new_f_in_blocked_interval.at(f) > -1)
				//				fprintf(file, "%s", "usemtl yellow\n");
				//			else
				//				fprintf(file, "%s", "usemtl gray\n");
				//		}
				//		else
				//			fprintf(file, "%s", "usemtl gray\n");
				//
				//		fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
				//	}
				//
				//	fclose(file);
				//}
				//else
				//	std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
				
			}
		
		}
		
		iteration++;

	} while (change_grey || change_yellow);



	bool if_improve = false;
	//std::vector<int> previous_num_components;
	std::vector<int> cutting_component;
	
	//do
	//{
	//	new_blocked_interval.clear();
	//	new_exposed_interval.clear();
	//
	//	if_improve = false;
	//
	//	// Detect if there is small grey stips
	//	merge_yellow_interval(thin_epsilon, temp_blocked_interval, new_blocked_interval);
	//	merge_grey_interval(thin_epsilon, path_dis, new_blocked_interval, new_exposed_interval);
	//
	//	//printf("previous components: %d\n", previous_num_components.size());


		//// Grow to avoid multiple parts
		//// Get all the faces on the exposed cutting plane
		std::vector<double> cutting_plane;
		std::map<int, std::pair<int, int>> cutting_plane_interval_map;
		for (int i = 0; i < new_blocked_interval.size(); i++)
		{
			if (new_blocked_interval.at(i).first != 0.0)
			{
				cutting_plane.push_back(new_blocked_interval.at(i).first);
				cutting_plane_interval_map.insert(std::pair<int, std::pair<int, int>>(cutting_plane.size() - 1, std::make_pair(i, 0)));
			}
		
			if (new_blocked_interval.at(i).second != path_dis)
			{
				cutting_plane.push_back(new_blocked_interval.at(i).second);
				cutting_plane_interval_map.insert(std::pair<int, std::pair<int, int>>(cutting_plane.size() - 1, std::make_pair(i, 1)));
			}
		}
		
		
		std::vector<std::vector<int>> faces_on_cutting_plane;
		faces_on_cutting_plane.resize(cutting_plane.size());
		
		for (int f_iter = 0; f_iter < F.rows(); f_iter++)
		{
			for (int i = 0; i < cutting_plane.size(); i++)
			{
				// start cutting plane
				double a_cutting_plane = cutting_plane.at(i);
		
				int num_vertices_above = 0;
				int num_vertices_below = 0;
		
				bool on_plane = false;
		
				// as long as one vertex is in the interval
				// count this triangle as in the interval
				for (int v_iter = 0; v_iter < 3; v_iter++)
				{
					int v_id = F(f_iter, v_iter);
					Eigen::Vector3d v_i = V.row(v_id);
		
					Eigen::Vector3d dis_vec = v_i - near_pos;
					double dis = dis_vec.dot(dir);
		
					if (dis > a_cutting_plane)
						num_vertices_above++;
		
					if (dis < a_cutting_plane)
						num_vertices_below++;
		
					if (std::abs(dis - a_cutting_plane) < 10e-2)
						on_plane = true;
				}
		
				if (num_vertices_above != 0 && num_vertices_below != 0)
					faces_on_cutting_plane.at(i).push_back(f_iter);
				else
				{
					if (on_plane)
						faces_on_cutting_plane.at(i).push_back(f_iter);
				}
			}
		}


		/// Visualize for debugging
		//std::vector<int> colored_tri;
		//for (int i = 0; i < faces_on_cutting_plane.size(); i++)
		//{
		//	colored_tri.clear();
		//	for (int f : faces_on_cutting_plane.at(i))
		//	{
		//		colored_tri.push_back(f);
		//
		//		std::string outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(dir_idx) + "_" + std::to_string(iteration) + "_" + std::to_string(i) + "_cutting_plane.obj";
		//		std::string mtuname = modelname + "_cutting_plane.mtl";
		//		std::string mtufile = basedir + "/" + mtuname;
		//		export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);
		//	}
		//}


		cutting_component.clear();
		cutting_component.resize(faces_on_cutting_plane.size());
		
		for (int i = 0; i < faces_on_cutting_plane.size(); i++)
		{
			std::vector<int> faces_on_one_plane = faces_on_cutting_plane.at(i);
		
			if (faces_on_one_plane.size() == 0)
			{
				cutting_component.at(i) = 0;
			}
			else
			{
				// Convert blocked faces to matrix
				Eigen::MatrixXi faces_M;
				faces_M.resize(faces_on_one_plane.size(), 3);
				for (int i = 0; i < faces_on_one_plane.size(); i++)
					faces_M.row(i) = F.row(faces_on_one_plane.at(i));
		
				// construct to meshes
				Eigen::VectorXi faces_components;
				igl::facet_components(faces_M, faces_components);
				int n_components = faces_components.maxCoeff() + 1;
				cutting_component.at(i) = n_components;
			}
		}
		
		for (int i = 0; i < cutting_component.size(); i++)
		{
			if (cutting_component.at(i) > 1)
			{
				int interval_idx = cutting_plane_interval_map.at(i).first;
				int side = cutting_plane_interval_map.at(i).second;
		
				if (side == 0)
					new_blocked_interval.at(interval_idx).first -= thin_epsilon * 0.5;
				else
					new_blocked_interval.at(interval_idx).second += thin_epsilon * 0.5;
		
				//if_improve = true;
			}
		}
	
		merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
		merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);


		//NEW
		new_blocked_interval = temp_blocked_interval;
		new_exposed_interval = temp_exposed_interval;


	//	if (if_improve)
	//	{
	//		if (previous_num_components.size() == 0)
	//		{
	//			previous_num_components = cutting_component;
	//			merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
	//			merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);
	//		}
	//		else
	//		{
	//			if (previous_num_components.size() == cutting_component.size())
	//			{
	//				bool if_change = false;
	//				for (int c = 0; c < cutting_component.size(); c++)
	//				{
	//					if (previous_num_components.at(c) > cutting_component.at(c))
	//						if_change = true;
	//				}
	//	
	//				if (if_change)
	//				{
	//					if_improve = true;
	//					merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
	//					merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);
	//					previous_num_components = cutting_component;
	//				}
	//				else
	//				{
	//					if_improve = false;
	//					new_blocked_interval = temp_blocked_interval;
	//					new_exposed_interval = temp_exposed_interval;
	//				}
	//			}
	//			else
	//			{
	//				merge_yellow_interval(thin_epsilon, new_blocked_interval, temp_blocked_interval);
	//				merge_grey_interval(thin_epsilon, path_dis, temp_blocked_interval, temp_exposed_interval);
	//				previous_num_components = cutting_component;
	//			}
	//		}
	//	}
	//
	//} while (if_improve);
}




/// ==================================================================
/// Determine if a region is too thin
void is_thin_region(
	Eigen::Vector3d & slice_dir,
	double thin_epsilon,
	Eigen::Vector3d & near_pos,
	std::vector<std::pair<double, double>> & intervals,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & F_area,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	std::vector<bool> & is_cutting_face,
	std::vector<std::pair<double, double>> & is_intervals_skinny,
	double total_surface_area,
	std::string basedir,
	std::string modelname,
	int slice_level,
	int m_c_idx,
	int d_idx,
	int iteration,
	int check_grey_or_yellow)
{
	// record the nearly orthogonal faces in each interval
	std::vector<std::unordered_set<int>> interval_nearly_orthogonal_face(intervals.size());
	
	// positive: distance between near plane; negative: distance between far plane
	std::vector<std::vector<std::pair<int, double>>> interval_face_dis(intervals.size());

	is_intervals_skinny.resize(intervals.size());

	/// ===========================================================
	/// Find nearly orthogonal faces
	/// - either face normal
	/// - or one of vertice normal

	//std::vector<std::unordered_set<int>> interval_local_maximum(intervals.size());
	//
	//for (int f_iter = 0; f_iter < F.rows(); f_iter++)
	//{
	//	if (!is_cutting_face.at(f_iter) && F_area(f_iter) != 0.0)
	//	{
	//		Eigen::Vector3d f_n = N_faces.row(f_iter);
	//
	//		for (int int_i = 0; int_i < intervals.size(); int_i++)
	//		{
	//			//double start_dis = intervals.at(i).first;
	//			//double end_dis = intervals.at(i).second;
	//							
	//			// Move away from the boundary
	//			double start_dis = intervals.at(int_i).first + 0.1 * thin_epsilon;
	//			double end_dis = intervals.at(int_i).second - 0.1 * thin_epsilon;
	//
	//			bool is_in_interval = false;
	//			
	//			// as long as one vertex is in the interval
	//			// count this triangle as in the interval
	//			for (int v_iter = 0; v_iter < 3; v_iter++)
	//			{
	//				int v_id = F(f_iter, v_iter);
	//				Eigen::Vector3d v_i = V.row(v_id);
	//
	//				Eigen::Vector3d dis_vec = v_i - near_pos;
	//				double dis = dis_vec.dot(slice_dir);
	//
	//				if (dis > start_dis && dis < end_dis)
	//					is_in_interval = true;
	//			}
	//
	//			if (is_in_interval)
	//			{
	//				/// Add nearly orthogonal faces/vertices & local_maximum
	//				double f_n_cos_angle = f_n.dot(slice_dir);
	//
	//				//if (f_n_cos_angle > cos(angle_threshold))
	//				if (f_n_cos_angle > cos(M_PI / 12.0))
	//				{
	//					interval_nearly_orthogonal_face.at(int_i).insert(f_iter);
	//
	//					/// Add the ring around the face
	//					for (int v_iter = 0; v_iter < 3; v_iter++)
	//					{
	//						int n_v_idx = F(f_iter, v_iter);
	//						for (int j = 0; j < adjVF.at(n_v_idx).size(); j++)
	//						{
	//							int n_v_f_idx = adjVF.at(n_v_idx).at(j);
	//							if (!is_cutting_face.at(n_v_f_idx) && F_area(n_v_f_idx) != 0.0)
	//							{
	//								interval_nearly_orthogonal_face.at(int_i).insert(n_v_f_idx);
	//								//printf("f_n_cos_angle > cos(angle) neighbor: %d\n", n_v_f_idx);
	//							}
	//						}
	//					}
	//
	//					break;
	//				}
	//				//else if (f_n_cos_angle < cos(M_PI - angle_threshold))
	//				else if (f_n_cos_angle < cos(M_PI - M_PI / 12.0))
	//				{
	//					interval_nearly_orthogonal_face.at(int_i).insert(f_iter);
	//
	//					/// Add the ring around the face
	//					for (int v_iter = 0; v_iter < 3; v_iter++)
	//					{
	//						int n_v_idx = F(f_iter, v_iter);
	//						for (int j = 0; j < adjVF.at(n_v_idx).size(); j++)
	//						{
	//							int n_v_f_idx = adjVF.at(n_v_idx).at(j);
	//							if (!is_cutting_face.at(n_v_f_idx) && F_area(n_v_f_idx) != 0.0)
	//							{
	//								interval_nearly_orthogonal_face.at(int_i).insert(n_v_f_idx);
	//								//printf("f_n_cos_angle > cos(M_PI - angle) neighbor: %d\n", n_v_f_idx);
	//							}
	//						}
	//					}
	//
	//					break;
	//				}
	//				else
	//				{
	//					// Check if the vertices are nearly  orthogonal
	//					for (int k = 0; k < 3; k++)
	//					{
	//						int v_id = F(f_iter, k);
	//						Eigen::Vector3d v_n = N_vertices.row(v_id);
	//						
	//						double v_n_cos_angle = v_n.dot(slice_dir);
	//
	//						if (v_n_cos_angle > cos(angle_threshold))
	//						{
	//							interval_nearly_orthogonal_face.at(int_i).insert(f_iter);
	//
	//							//// Add rings
	//							//std::set<int> neighbor_vs;
	//							//
	//							//for (int k = 0; k < adjVF.at(v_id).size(); k++)
	//							//{
	//							//	int n_f_id = adjVF.at(v_id).at(k);
	//							//	if (!is_cutting_face.at(n_f_id) && F_area(n_f_id) != 0.0)
	//							//	{
	//							//		interval_nearly_orthogonal_face.at(int_i).insert(n_f_id);
	//							//		//printf("v_n_cos_angle > cos(angle) 1st ring: %d\n", n_f_id);
	//							//
	//							//		for (int i = 0; i < 3; i++)
	//							//		{
	//							//			Eigen::Vector3i a_face = F.row(n_f_id);
	//							//			if (a_face(i) != v_id)
	//							//				neighbor_vs.insert(a_face(i));
	//							//		}
	//							//	}
	//							//}
	//							//
	//							//// add 2nd ring
	//							//for (int n_v_id : neighbor_vs)
	//							//{
	//							//	for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
	//							//	{
	//							//		int n_f_id = adjVF.at(n_v_id).at(h);
	//							//		if (!is_cutting_face.at(n_f_id) && F_area(n_f_id) != 0.0)
	//							//		{
	//							//			interval_nearly_orthogonal_face.at(int_i).insert(n_f_id);
	//							//			//printf("v_n_cos_angle > cos(angle) 2nd ring: %d\n", n_f_id);
	//							//		}
	//							//	}
	//							//}
	//
	//							break;
	//						}
	//						else if (v_n_cos_angle < cos(M_PI - angle_threshold))
	//						{
	//							interval_nearly_orthogonal_face.at(int_i).insert(f_iter);
	//
	//							//// Add rings
	//							//std::set<int> neighbor_vs;
	//							//
	//							//for (int k = 0; k < adjVF.at(v_id).size(); k++)
	//							//{
	//							//	int n_f_id = adjVF.at(v_id).at(k);
	//							//	if (!is_cutting_face.at(n_f_id) && F_area(n_f_id) != 0.0)
	//							//	{
	//							//		interval_nearly_orthogonal_face.at(int_i).insert(n_f_id);
	//							//		//printf("v_n_cos_angle > cos(M_PI - angle) 1st ring: %d\n", n_f_id);
	//							//
	//							//		for (int i = 0; i < 3; i++)
	//							//		{
	//							//			Eigen::Vector3i a_face = F.row(n_f_id);
	//							//			if (a_face(i) != v_id)
	//							//				neighbor_vs.insert(a_face(i));
	//							//		}
	//							//	}
	//							//}
	//							//
	//							//// add 2nd ring
	//							//for (int n_v_id : neighbor_vs)
	//							//{
	//							//	for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
	//							//	{
	//							//		int n_f_id = adjVF.at(n_v_id).at(h);
	//							//		if (!is_cutting_face.at(n_f_id) && F_area(n_f_id) != 0.0)
	//							//		{
	//							//			interval_nearly_orthogonal_face.at(int_i).insert(n_f_id);
	//							//			//printf("v_n_cos_angle > cos(M_PI - angle) 2nd ring: %d\n", n_f_id);
	//							//		}
	//							//	}
	//							//}
	//
	//							break;
	//						}
	//
	//						// check local maxima
	//						std::vector<int> adj_V = adjVV.at(v_id);
	//						bool is_local_maxima = true;
	//
	//						Eigen::Vector3d v_coords = V.row(v_id);
	//
	//						/// This didn't consider the cutting faces 
	//						/// (cutting faces connect points that are very far from each other)
	//						//double v_dis = (v_coords - near_pos).dot(slice_dir);
	//						//
	//						//for (int i = 0; i < adj_V.size(); i++)
	//						//{
	//						//	int v_n_idx = adj_V.at(i);
	//						//
	//						//	Eigen::Vector3d v_n_n = V.row(v_n_idx);
	//						//	double v_n_dis = (v_n_n - near_pos).dot(slice_dir);
	//						//
	//						//	if (v_n_dis - v_dis > 0.05 * avg_edge_len)
	//						//	{
	//						//		is_local_maxima = false;
	//						//		break;
	//						//	}
	//						//}
	//
	//						for (int i = 0; i < adj_V.size(); i++)
	//						{
	//							int v_n_idx = adj_V.at(i);
	//
	//							Eigen::Vector3d v_n_n = V.row(v_n_idx);
	//
	//							Eigen::Vector3d edge = v_n_n - v_coords;
	//							edge.normalize();
	//
	//							double angle = edge.dot(slice_dir);
	//							if (angle > 0.1)
	//							{
	//								is_local_maxima = false;
	//								break;
	//							}
	//						}
	//
	//						if (is_local_maxima)
	//						{
	//							interval_local_maximum.at(int_i).insert(v_id);
	//
	//							// add 2 rings
	//							std::set<int> neighbor_vs;
	//
	//							for (int k = 0; k < adjVF.at(v_id).size(); k++)
	//							{
	//								int f_n_id = adjVF.at(v_id).at(k);
	//								if (!is_cutting_face.at(f_n_id) && F_area(f_n_id) != 0.0)
	//								{
	//									interval_nearly_orthogonal_face.at(int_i).insert(f_n_id);
	//
	//									for (int i = 0; i < 3; i++)
	//									{
	//										Eigen::Vector3i a_face = F.row(f_n_id);
	//										if (a_face(i) != v_id)
	//											neighbor_vs.insert(a_face(i));
	//									}
	//								}
	//							}
	//
	//							/// This didn't consider the cutting faces 
	//							/// (cutting faces connect points that are very far from each other)
	//							//for (int k = 0; k < adjVV.at(v_id).size(); k++)
	//							//{
	//							//	int v_n_n_id = adjVV.at(v_id).at(k);
	//							//
	//							//	for (int h = 0; h < adjVF.at(v_n_n_id).size(); h++)
	//							//	{
	//							//		int f_n_n_id = adjVF.at(v_n_n_id).at(h);
	//							//
	//							//		if (!is_cutting_face.at(f_n_n_id) && F_area(f_n_n_id) != 0.0)
	//							//			interval_nearly_orthogonal_face.at(int_i).insert(f_n_n_id);
	//							//	}
	//							//}
	//
	//
	//							for (int n_v_id : neighbor_vs)
	//							{
	//								for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
	//								{
	//									int f_n_id = adjVF.at(n_v_id).at(h);
	//									if (!is_cutting_face.at(f_n_id) && F_area(f_n_id) != 0.0)
	//									{
	//										interval_nearly_orthogonal_face.at(int_i).insert(f_n_id);
	//									}
	//								}
	//							}
	//						}
	//					}
	//				}
	//			}
	//		}
	//	}
	//}
	


	/// ===========================================================
	/// Only local maximum from previous approach
	std::vector<std::unordered_set<int>> interval_local_maximum(intervals.size());
	
	for (int f_iter = 0; f_iter < F.rows(); f_iter++)
	{
		if (!is_cutting_face.at(f_iter) && F_area(f_iter) != 0.0)
		{
			for (int int_i = 0; int_i < intervals.size(); int_i++)
			{
				//double start_dis = intervals.at(i).first;
				//double end_dis = intervals.at(i).second;
	
				// Move away from the boundary
				double start_dis = intervals.at(int_i).first + 0.1 * thin_epsilon;
				double end_dis = intervals.at(int_i).second - 0.1 * thin_epsilon;
	
				bool is_in_interval = false;
	
				// as long as one vertex is in the interval
				// count this triangle as in the interval
				for (int v_iter = 0; v_iter < 3; v_iter++)
				{
					int v_id = F(f_iter, v_iter);
					Eigen::Vector3d v_i = V.row(v_id);
	
					Eigen::Vector3d dis_vec = v_i - near_pos;
					double dis = dis_vec.dot(slice_dir);
	
					if (dis > start_dis && dis < end_dis)
						is_in_interval = true;
				}
	
				if (is_in_interval)
				{
					/// Only add local maximum
					for (int k = 0; k < 3; k++)
					{
						int v_id = F(f_iter, k);
						//printf("v_id: %d\n", v_id);

						bool is_local_maxima = true;
	
						Eigen::Vector3d v_coords = V.row(v_id);
						Eigen::Vector3d v_n = N_vertices.row(v_id);

						double v_n_cos_angle = v_n.dot(slice_dir);
	
						//for (int i = 0; i < adj_V.size(); i++)
						//{
						//	int v_n_idx = adj_V.at(i);
						//
						//	Eigen::Vector3d v_n_n = V.row(v_n_idx);
						//
						//	Eigen::Vector3d edge = v_n_n - v_coords;
						//	edge.normalize();
						//
						//	double angle = edge.dot(slice_dir);
						//	if (angle > 0.1)
						//	{
						//		is_local_maxima = false;
						//		break;
						//	}
						//}

						if (v_n_cos_angle > cos(local_maxima_angle_threshold) || v_n_cos_angle < cos(M_PI - local_maxima_angle_threshold))
						{
							// check local maxima
							//std::vector<int> adj_V = adjVV.at(v_id);

							std::vector<int> neighbor_V;
							//find_neighbors(v_id, adjVF, F, is_cutting_face, neighbor_V);
							find_2nd_neighbors(v_id, adjVF, F, is_cutting_face, neighbor_V);

							for (int i = 0; i < neighbor_V.size(); i++)
							{
								int v_n_idx = neighbor_V.at(i);

								Eigen::Vector3d v_n_n = V.row(v_n_idx);

								Eigen::Vector3d edge = v_n_n - v_coords;
								edge.normalize();

								// along with positive slicing dir
								if (v_n_cos_angle > 0)
								{
									double angle = edge.dot(slice_dir);
									//printf("angle: %f\n", angle);

									if (angle > -0.001)
									{
										is_local_maxima = false;
										break;
									}
								}
								else
								{
									Eigen::Vector3d slice_dir_reverse = slice_dir * -1.0;
									double angle = edge.dot(slice_dir_reverse);
									//printf("angle: %f\n", angle);

									if (angle > -0.001)
									{
										is_local_maxima = false;
										break;
									}
								}
							}


							if (is_local_maxima)
							{
								interval_local_maximum.at(int_i).insert(v_id);

								// add 2 rings
								std::set<int> neighbor_vs;

								for (int k = 0; k < adjVF.at(v_id).size(); k++)
								{
									int f_n_id = adjVF.at(v_id).at(k);
									if (!is_cutting_face.at(f_n_id) && F_area(f_n_id) != 0.0)
									{
										interval_nearly_orthogonal_face.at(int_i).insert(f_n_id);

										for (int i = 0; i < 3; i++)
										{
											Eigen::Vector3i a_face = F.row(f_n_id);
											if (a_face(i) != v_id)
												neighbor_vs.insert(a_face(i));
										}
									}
								}

								for (int n_v_id : neighbor_vs)
								{
									for (int h = 0; h < adjVF.at(n_v_id).size(); h++)
									{
										int f_n_id = adjVF.at(n_v_id).at(h);
										if (!is_cutting_face.at(f_n_id) && F_area(f_n_id) != 0.0)
										{
											interval_nearly_orthogonal_face.at(int_i).insert(f_n_id);
										}
									}
								}
							}
						}
					}
				}
			}
		}
	}


	std::vector<int> colored_tri;
	for (int i = 0; i < interval_nearly_orthogonal_face.size(); i++)
		for (int f: interval_nearly_orthogonal_face.at(i))
			colored_tri.push_back(f);

	std::string outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_" + std::to_string(check_grey_or_yellow) + "_" + std::to_string(iteration) + "_potential_regions.obj";
	std::string mtuname = modelname + "_potential_region.mtl";
	std::string mtufile = basedir + "/" + mtuname;
	//export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);


	std::vector<int> interval_local_maxima_points;
	for (int int_i = 0; int_i < interval_local_maximum.size(); int_i++)
	{
		for (int p_i : interval_local_maximum.at(int_i))
			interval_local_maxima_points.push_back(p_i);
	}
	outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_" + std::to_string(check_grey_or_yellow) + "_" + std::to_string(iteration) + "_local_maximum.obj";
	//export_points2(outname, interval_local_maxima_points, V);


	///// Clean up the potential regions
	std::vector<std::vector<int>> interval_nearly_orthogonal_face_vec;
	interval_nearly_orthogonal_face_vec.resize(intervals.size());
	
	for (int i = 0; i < intervals.size(); i++)
	{
		std::unordered_set<int> nearly_orthogonal_face = interval_nearly_orthogonal_face.at(i);
		std::vector<int> temp_nearly_orthogonal_face_vec;
		std::vector<int> nearly_orthogonal_face_vec;
	
		// Clean up the noise
		for (int f : nearly_orthogonal_face)
		{
			int count_neighbor_orthogonal_faces = 0;
			for (int j = 0; j < 3; j++)
			{
				if (nearly_orthogonal_face.find(adjTT(f, j)) != nearly_orthogonal_face.end())
				{
					count_neighbor_orthogonal_faces++;
				}
			}
			
			if (count_neighbor_orthogonal_faces >= 2)
				temp_nearly_orthogonal_face_vec.push_back(f);
		}
	
	
		Eigen::MatrixXi nearly_orthogonal_faces_M(temp_nearly_orthogonal_face_vec.size(), 3);
		for (int k = 0; k < temp_nearly_orthogonal_face_vec.size(); k++)
		{
			nearly_orthogonal_faces_M.row(k) = F.row(temp_nearly_orthogonal_face_vec.at(k));
		}
	
		Eigen::VectorXi connected_components;
		igl::facet_components(nearly_orthogonal_faces_M, connected_components);
		int n_components = connected_components.rows() > 0 ? connected_components.maxCoeff() + 1 : 0;
	
		std::vector<std::vector<int>> components_faces(n_components);
		std::vector<double> potential_region_area(n_components);
		for (int k = 0; k < nearly_orthogonal_faces_M.rows(); k++)
		{
			int c_idx = connected_components(k);
			components_faces.at(c_idx).push_back(temp_nearly_orthogonal_face_vec.at(k));
			potential_region_area.at(c_idx) += 0.5 * F_area(temp_nearly_orthogonal_face_vec.at(k));
		}
	
	
		// Defining a lambda comparison function to sort the intervals
		auto compFunct = [](const std::pair<double, double> & interval1, const std::pair<double, double> & interval2)
		{ return interval1.first < interval2.first; };
	
		std::multiset<std::pair<double, double>, decltype(compFunct)> dangerous_interval_set(compFunct);
	
		for (int c_idx = 0; c_idx < n_components; c_idx++)
		{
			std::vector<int> component_faces = components_faces.at(c_idx);
			double component_area = potential_region_area.at(c_idx);
	
			// if (component_area > 20.0 * avg_f_area)
			if (component_area > 1.0 * avg_f_area)
			{
				double start = 1000.0;
				double end = -1000.0;
	
				for (int k = 0; k < component_faces.size(); k++)
				{
					nearly_orthogonal_face_vec.push_back(component_faces.at(k));
				}
			}
		}
	
		interval_nearly_orthogonal_face_vec.at(i) = nearly_orthogonal_face_vec;
	}
	//
	//colored_tri.clear();
	//for (int i = 0; i < interval_nearly_orthogonal_face_vec.size(); i++)
	//	for (int j = 0; j < interval_nearly_orthogonal_face_vec.at(i).size(); j++)
	//		colored_tri.push_back(interval_nearly_orthogonal_face_vec.at(i).at(j));
	//
	//outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_" + std::to_string(check_grey_or_yellow) + "_" + std::to_string(iteration) + "_potential_regions_cleanup.obj";
	//mtuname = modelname + "_potential_region.mtl";
	//mtufile = basedir + "/" + mtuname;
	//export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tri);


	// Get the distance between dangerous regions to the boundary
	for (int i = 0; i < intervals.size(); i++)
	{
		double start_dis = intervals.at(i).first;
		double end_dis = intervals.at(i).second;

		std::vector<int> nearly_orthogonal_face_vec = interval_nearly_orthogonal_face_vec.at(i);

		for (int f : nearly_orthogonal_face_vec)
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


	std::vector<int> colored_tris;
	colored_tris.clear();
	for (int i = 0; i < intervals.size(); i++)
	{
		double min_near_dis;
		double min_far_dis;

		if (check_grey_or_yellow == 1)
		{
			// check yellow, need to find the minimum distance in thin_epsilon
			min_near_dis = 1000.0;
			min_far_dis = 1000.0;
		}
		else
		{
			// check grey, need to find the maximum distance in thin_epsilon
			min_near_dis = -1000.0;
			min_far_dis = -1000.0;
		}

		// Get the faces could be skinny
		for (int f = 0; f < interval_face_dis.at(i).size(); f++)
		{
			int f_idx = interval_face_dis.at(i).at(f).first;
			double distance = interval_face_dis.at(i).at(f).second;

			if (distance > 0 && distance < thin_epsilon)
			{
				colored_tris.push_back(f_idx);

				if (check_grey_or_yellow == 1)
				{
					// check yellow, find the closest point to the boundary
					if (distance < min_near_dis)
						min_near_dis = distance;
				}
				else
				{
					// check grey
					if (distance > min_near_dis)
						min_near_dis = distance;
				}
			}
			else if (distance < 0 && std::abs(distance) < thin_epsilon)
			{
				colored_tris.push_back(f_idx);
				if (check_grey_or_yellow == 1)
				{
					if (distance < min_far_dis)
						min_far_dis = std::abs(distance);
				}
				else
				{
					if (distance > min_far_dis)
						min_far_dis = std::abs(distance);
				}
			}
		}

		if (check_grey_or_yellow == 1)
		{
			if (min_near_dis != 1000.0)
				is_intervals_skinny.at(i).first = min_near_dis;
			else
				is_intervals_skinny.at(i).first = -1.0;

			if (min_far_dis != 1000.0)
				is_intervals_skinny.at(i).second = min_far_dis;
			else
				is_intervals_skinny.at(i).second = -1.0;
		}
		else
		{
			if (min_near_dis != -1000.0)
				is_intervals_skinny.at(i).first = min_near_dis;
			else
				is_intervals_skinny.at(i).first = -1.0;

			if (min_far_dis != -1000.0)
				is_intervals_skinny.at(i).second = min_far_dis;
			else
				is_intervals_skinny.at(i).second = -1.0;

		}
	}

	//std::string outname, mtuname, mtufile;
	if (check_grey_or_yellow == 1)
		outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_skinny_part_"+ std::to_string(iteration) + "_yellow.obj";
	else
		outname = basedir + "/" + std::to_string(slice_level) + "_" + modelname + "_" + std::to_string(m_c_idx) + "_" + std::to_string(d_idx) + "_skinny_part_" + std::to_string(iteration) + "_grey.obj";
	
	mtuname = modelname + "_skinny_part.mtl";
	mtufile = basedir + "/" + mtuname;
	//export_with_colored_tri(outname, mtuname, mtufile, V, F, colored_tris);
}




double get_num_dir_face(
	Eigen::MatrixXi & F_accessibility, 
	std::vector<Eigen::Vector3d> & dirs,
	std::vector<int> & face_num_non_accessible_dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::string basedir,
	std::string modelname)
{
	double avg_dir_count = 0;
	int min_dir_count = 1000;
	int max_dir_count = -1000;

	std::set<int> face_dir_count;

	face_num_non_accessible_dirs.resize(F_accessibility.rows(), 0);
	for (int f = 0; f < F_accessibility.rows(); f++)
	{
		for (int d = 0; d < dirs.size(); d++)
		{
			if (F_accessibility(f, d) == 2)
			{
				face_num_non_accessible_dirs.at(f) += 1;
			}
		}
		avg_dir_count += face_num_non_accessible_dirs.at(f);

		if (face_num_non_accessible_dirs.at(f) > max_dir_count)
			max_dir_count = face_num_non_accessible_dirs.at(f);

		if (face_num_non_accessible_dirs.at(f) < min_dir_count)
			min_dir_count = face_num_non_accessible_dirs.at(f);
	}

	avg_dir_count /= F_accessibility.rows();

	std::cout << "avg inaccessible directions per triangle: " << avg_dir_count << std::endl;
	std::cout << "max inaccessible directions per triangle: " << max_dir_count << std::endl;
	std::cout << "min inaccessible directions per triangle: " << min_dir_count << std::endl;
	std::cout << std::endl;

	//printf("\nmax dir count: %d\n", max_dir_count);
	//for (int f = 0; f < F_accessibility.rows(); f++)
	//{
	//	face_dir_count.insert(face_num_non_accessible_dirs.at(f));
	//}
	//for (int i : face_dir_count)
	//{
	//	printf("%d ", i);
	//}
	//printf("\n\n");


	/* OUTPUT #INACCESSIBLE DIRECTIONS PER TRIANGLE*/
	if (print_debug_info)
	{
		std::string mtuname = modelname + "_dir_count.mtl";
		std::string mtufile = basedir + "/" + mtuname;
		std::string outname = basedir + "/" + modelname + "_dir_count.obj";
		//export_dir_accessibility(outname, mtuname, mtufile, V, F, max_dir_count, face_num_non_accessible_dirs);
	}


	return avg_dir_count;
}



void compute_cost_dirs(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> & faces_labeled_dir,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<COST_INFO> & ranked_dirs_stripe_cost,
	std::vector<bool> & is_cutting_face,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval)
{
	double cost_dir = 0.0;
	double cost_stripe = 0.0;

	std::unordered_map<int, double> dir_cost_map;
	for (int l = 0; l < ranked_dirs_cost.size(); l++)
	{
		dir_cost_map.insert(std::pair<int, double>(ranked_dirs_cost.at(l).first, ranked_dirs_cost.at(l).second));
	}

	std::vector<std::vector<COST_INFO>> stripe_cost_map;
	stripe_cost_map.resize(ranked_dirs_cost.size());
	for (int l = 0; l < ranked_dirs_stripe_cost.size(); l++)
	{
		int dir_idx = ranked_dirs_stripe_cost.at(l).dir_idx;
		stripe_cost_map.at(dir_idx).push_back(ranked_dirs_stripe_cost.at(l));
	}

	for (int f_idx = 0; f_idx < F.rows(); f_idx++)
	{
		if (!is_cutting_face.at(f_idx))
		{
			int label_idx = faces_labeled_dir.at(f_idx);
			
			if (F_accessibility(f_idx, label_idx) == 2)
			{
				cost_dir += 10000.0;
			}
			else if (faces_in_blocked_interval.at(label_idx).at(f_idx) > -1)
			{
				cost_dir += (10.0 * dir_cost_map.at(label_idx));
			}
			else
			{
				cost_dir += dir_cost_map.at(label_idx);
			}

			std::vector<COST_INFO> & curr_cost_stripes = stripe_cost_map.at(label_idx);
			if (faces_in_blocked_interval.at(label_idx).at(f_idx) > -1)
			{
				// Current face is in blocked interval
				if (F_accessibility(f_idx, label_idx) == 2)
				{
					cost_stripe += 10000.0;
				}
				else
				{
					int int_idx = faces_in_blocked_interval.at(label_idx).at(f_idx);
					for (int i_idx = 0; i_idx < curr_cost_stripes.size(); i_idx++)
					{
						if (curr_cost_stripes.at(i_idx).interval_type == 0)
						{
							int interval_idx = curr_cost_stripes.at(i_idx).interval_idx;
							if (int_idx == (interval_idx / 2))
							{
								cost_stripe += (10.0 * curr_cost_stripes.at(i_idx).cost);
							}
						}
					}
				}
			
			}
			else if (faces_in_exposed_interval.at(label_idx).at(f_idx) > -1)
			{
				int int_idx = faces_in_exposed_interval.at(label_idx).at(f_idx);
				for (int i_idx = 0; i_idx < curr_cost_stripes.size(); i_idx++)
				{
					if (curr_cost_stripes.at(i_idx).interval_type == 1)
					{
						int interval_idx = curr_cost_stripes.at(i_idx).interval_idx;
						if (int_idx == (interval_idx / 2))
						{
							cost_stripe += curr_cost_stripes.at(i_idx).cost;
						}
					}
				}
			}
		}
	}

	printf("\nCompute cost after GC per dir:\n");
	printf("cost per dir cost: %f\n", cost_dir);
	printf("cost per dir stripe: %f\n", cost_stripe);

}




void compute_cost_stripes(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXi & F_accessibility,
	std::vector<int> & faces_labeled_dir,
	std::vector<std::pair<int, double>> & ranked_dirs_cost,
	std::vector<COST_INFO> & ranked_dirs_stripe_cost,
	std::vector<bool> & is_cutting_face,
	std::vector<std::vector<int>> & faces_in_blocked_interval,
	std::vector<std::vector<int>> & faces_in_exposed_interval)
{
	double cost_dir = 0.0;
	double cost_stripe = 0.0;

	std::unordered_map<int, double> dir_cost_map;
	for (int l = 0; l < ranked_dirs_cost.size(); l++)
	{
		dir_cost_map.insert(std::pair<int, double>(ranked_dirs_cost.at(l).first, ranked_dirs_cost.at(l).second));
	}


	for (int f_idx = 0; f_idx < F.rows(); f_idx++)
	{
		if (!is_cutting_face.at(f_idx))
		{
			int label_idx = faces_labeled_dir.at(f_idx);

			int dir_idx = ranked_dirs_stripe_cost.at(label_idx).dir_idx;
			int interval_idx = ranked_dirs_stripe_cost.at(label_idx).interval_idx;
			double cost = ranked_dirs_stripe_cost.at(label_idx).cost;
			int interval_type = ranked_dirs_stripe_cost.at(label_idx).interval_type;

			if (F_accessibility(f_idx, dir_idx) == 2)
			{
				cost_dir += 10000.0;
			}
			else if (interval_type == 0)
			{
				// Curren face is in a blocked stripe
				cost_dir += (10.0 * dir_cost_map.at(dir_idx));
			}
			else
			{
				cost_dir += dir_cost_map.at(dir_idx);
			}

			if (interval_type == 0)
			{
				// Current face is in blocked interval
				if (F_accessibility(f_idx, dir_idx) == 2)
				{
					cost_stripe += 10000.0;
				}
				else
				{
					cost_stripe += (10.0 * cost);
				}

			}
			else if (interval_type == 1)
			{
				cost_stripe += cost;
			}
			else
			{
				printf("Interval type is wrong!");
			}
		}
	}

	printf("\nCompute cost after GC per dir:\n");
	printf("cost per dir cost: %f\n", cost_dir);
	printf("cost per dir stripe: %f\n", cost_stripe);

}
