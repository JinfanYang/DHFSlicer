#include "helper.h"

extern bool print_debug_info;

/// ==================================================================
/// Separate the base dir and modelname
void make_basefilename(
	std::string & filename,
	std::string & basedir,
	std::string & modelname,
	std::string & exetension)
{
	std::size_t idx = filename.find_last_of("/\\");
	std::size_t idx2 = filename.find_last_of(".");

	basedir = filename.substr(0, idx);
	modelname = filename.substr(idx + 1, filename.length() - basedir.length() - 5);
	exetension = filename.substr(idx2 + 1, filename.length());
}



/// ==================================================================
/// Translate the bounding box to (0, 0, 0)
/// and scale the model to be inside cube (0, 0, 0) - (100, 100, 100)
double normalize_model(
	double box_size,
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max,
	bool ifScale)
{
	// Translate model bb_min corner to (0, 0, 0)
	Eigen::MatrixXd new_V = V_model.rowwise() - bb_min.transpose();

	// Scale model to be inside (0, 0, 0) - (100, 100, 100)
	double len = -10000.0;
	for (int i = 0; i < 3; i++)
	{
		if ((bb_max[i] - bb_min[i]) > len)
			len = bb_max[i] - bb_min[i];
	}

	if (ifScale)
	{
		double ratio = box_size / len;
		V_model = ratio * new_V;

		return ratio;
	}

	return 1.0;
}



/// ==================================================================
/// Transform the model to original location and size
void reverse_normalize_model(
	Eigen::MatrixXd & V_model,
	Eigen::Vector3d & bb_min,
	Eigen::Vector3d & bb_max,
	bool ifScale)
{
	// Rescale model to be original size
	double len = -10000.0;
	for (int i = 0; i < 3; i++)
	{
		if ((bb_max[i] - bb_min[i]) > len)
			len = bb_max[i] - bb_min[i];
	}

	if (ifScale)
	{
		double ratio = len / 100.0;
		V_model = ratio * V_model;
	}

	// Translate model to original location
	V_model = V_model.rowwise() + bb_min.transpose();
}



/// ==================================================================
/// Compute the centroid of a triangle
void get_tri_centroid(
	int tri_id,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::Vector3d & centroid)
{
	Eigen::Vector3d v0 = V.row(F(tri_id, 0));
	Eigen::Vector3d v1 = V.row(F(tri_id, 1));
	Eigen::Vector3d v2 = V.row(F(tri_id, 2));
	centroid = (v0 + v1 + v2) / 3.0;
}



/// ==================================================================
/// Compute the normal of a triangle
void get_tri_normal(
	int tri_id,
	const Eigen::MatrixXd & V,
	const Eigen::MatrixXi & F,
	Eigen::Vector3d & normal)
{
	Eigen::Vector3d v0 = V.row(F(tri_id, 0));
	Eigen::Vector3d v1 = V.row(F(tri_id, 1));
	Eigen::Vector3d v2 = V.row(F(tri_id, 2));
	
	Eigen::Vector3d e1 = v1 - v0;
	Eigen::Vector3d e2 = v2 - v0;

	normal = e1.cross(e2);
	normal.normalize();
}



/// ==================================================================
/// Compute the normal of v1 on 2d line segments
void get_v_normal_2d(
	Eigen::VectorXd & v0, 
	Eigen::VectorXd & v1, 
	Eigen::VectorXd & v2, 
	Eigen::VectorXd & normal)
{
	Eigen::Vector3d pole(0.0, 0.0, 1.0);
	
	// 2d line segments: v0->v1, v1->v2
	Eigen::Vector3d e0(v1.x() - v0.x(), v1.y() - v0.y(), 0.0);
	Eigen::Vector3d e1(v2.x() - v1.x(), v2.y() - v1.y(), 0.0);
	
	double len1 = e0.norm();
	double len2 = e1.norm();
	double w1 = len1 / (len1 + len2);
	double w2 = len2 / (len1 + len2);
	
	Eigen::Vector3d n1 = e0.cross(pole);
	Eigen::Vector3d n2 = e1.cross(pole);
	n1.normalize();
	n2.normalize();
	
	Eigen::Vector3d n = w1 * n1 + w2 * n2;
	normal = n.normalized();
	normal.z() = 0.0;
}



void get_mesh_barycenter(
	Eigen::MatrixXd & V, 
	Eigen::Vector3d & barycenter)
{
	barycenter = Eigen::Vector3d::Zero();
	for (int v = 0; v < V.rows(); v++)
	{
		barycenter += V.row(v);
	}
	barycenter /= V.rows();
}




double get_mesh_radius(Eigen::MatrixXd & V)
{
	Eigen::Vector3d mesh_barycenter;
	get_mesh_barycenter(V, mesh_barycenter);

	double max_dis = -1000.0;
	for (int v_i = 0; v_i < V.rows(); v_i++)
	{
		Eigen::Vector3d vec = V.row(v_i).transpose() - mesh_barycenter;
		if (max_dis < vec.norm())
			max_dis = vec.norm();
	}

	return max_dis;
}



/// ==================================================================
/// Get the rotation matrix by providing a rotate
/// axis and rot angle
void get_rotation_m(
	Eigen::Vector3d & rot_axis,
	double rot_angle,
	Eigen::Matrix3d & rot)
{
	// Convert rotation axis and angle to 3x3 rotation matrix[2]
	double u_x = rot_axis.x(); double u_y = rot_axis.y(); double u_z = rot_axis.z();
	double u_x_2 = u_x * u_x; double u_y_2 = u_y * u_y; double u_z_2 = u_z * u_z;
	double u_x_y = u_x * u_y; double u_x_z = u_x * u_z; double u_y_z = u_y * u_z;
	double cos_t = cos(rot_angle);
	double sin_t = sin(rot_angle);

	rot(0, 0) = cos_t + u_x_2 * (1 - cos_t);
	rot(0, 1) = u_x_y * (1 - cos_t) - u_z * sin_t;
	rot(0, 2) = u_x_z * (1 - cos_t) + u_y * sin_t;
	rot(1, 0) = u_x_y * (1 - cos_t) + u_z * sin_t;
	rot(1, 1) = cos_t + u_y_2 * (1 - cos_t);
	rot(1, 2) = u_y_z * (1 - cos_t) - u_x * sin_t;
	rot(2, 0) = u_x_z * (1 - cos_t) - u_y * sin_t;
	rot(2, 1) = u_y_z * (1 - cos_t) + u_x * sin_t;
	rot(2, 2) = cos_t + u_z_2 * (1 - cos_t);
}



/// ==================================================================
/// Get the rotation matrix by providing a rotate
/// axis and rot angle
void get_rotation_m2(
	Eigen::Vector3d & rot_axis,
	double rot_angle_cos,
	Eigen::Matrix3d & rot)
{
	// Convert rotation axis and angle to 3x3 rotation matrix[2]
	double u_x = rot_axis.x(); double u_y = rot_axis.y(); double u_z = rot_axis.z();
	double u_x_2 = u_x * u_x; double u_y_2 = u_y * u_y; double u_z_2 = u_z * u_z;
	double u_x_y = u_x * u_y; double u_x_z = u_x * u_z; double u_y_z = u_y * u_z;
	double cos_t = rot_angle_cos;
	double sin_t = sqrt(1.0 - cos_t * cos_t);

	rot(0, 0) = cos_t + u_x_2 * (1 - cos_t);
	rot(0, 1) = u_x_y * (1 - cos_t) - u_z * sin_t;
	rot(0, 2) = u_x_z * (1 - cos_t) + u_y * sin_t;
	rot(1, 0) = u_x_y * (1 - cos_t) + u_z * sin_t;
	rot(1, 1) = cos_t + u_y_2 * (1 - cos_t);
	rot(1, 2) = u_y_z * (1 - cos_t) - u_x * sin_t;
	rot(2, 0) = u_x_z * (1 - cos_t) - u_y * sin_t;
	rot(2, 1) = u_y_z * (1 - cos_t) + u_x * sin_t;
	rot(2, 2) = cos_t + u_z_2 * (1 - cos_t);
}



/// ==================================================================
/// Get the rotation matrix to rotate from z axis (0, 0, 1)
/// to any direction
void rotate_plane_m(
	Eigen::Vector3d & dir,
	Eigen::Matrix3d & rot)
{
	Eigen::Vector3d pole(0.0, 0.0, 1.0);
	Eigen::Vector3d u = pole.cross(dir);
	u.normalize();

	double theta = acos(dir.dot(pole));

	get_rotation_m(u, theta, rot);
}



/// ==================================================================
/// Project a point along the direction
void project_point_along_dir(
	Eigen::Vector3d & dir,
	Eigen::Vector3d & p,
	Eigen::Vector3d & projected_p)
{
	dir.normalize();
	double dist = p.dot(dir);
	projected_p = p - dist * dir;
}



/// ==================================================================
/// Uniformly sample n_dirs direction vectors on a sphere
/// spherical Fibonacci sampling
void sample_directions(
	int n_dirs,
	std::vector<Eigen::Vector3d> & dirs)
{
	for (int i = 1; i < n_dirs + 1; i++)
	{
		double phi = 2.0 * M_PI * ((double)i / (PSI - 1.0));
		double cos_theta = 1.0 - (2.0 * (double)i + 1.0) / (double)n_dirs;
		double sin_theta_sqr = 1.0 - cos_theta * cos_theta;
		double sin_theta = sqrt(std::max(0.0, std::min(sin_theta_sqr, 1.0)));

		double x = cos(phi) * sin_theta;
		double y = sin(phi) * sin_theta;
		double z = cos_theta;

		Eigen::Vector3d dir(x, y, z);
		dir.normalize();
		dirs.push_back(dir);
	}
}



/// ==================================================================
/// Keep the samples from last round and add more samples
void sample_directions2(
	int n_dirs,
	std::vector<Eigen::Vector3d> & dirs)
{
	if (n_dirs == 1)
	{
		sample_directions(n_dirs, dirs);
	}
	else
	{
		int n_dirs_last_level = n_dirs - 3;
		while (n_dirs_last_level > 1)
		{
			sample_directions(n_dirs_last_level, dirs);
			n_dirs_last_level -= 3;
		}

		sample_directions(n_dirs, dirs);
	}
}




/// ==================================================================
/// Get a random vector inside a cone defined by 
/// the center and the angle of the cone
/// max_angle is in radius
void random_vector_inside_cone(
	Eigen::Vector3d & center_dir,
	double cone_angle,
	Eigen::Vector3d & random_dir)
{
	center_dir.normalize();

	// Generate points on the spherical cap around the north pole (0, 0, 1)
	double min_z = cos(cone_angle);
	double z = (1 - min_z) * rand_num(gen) + min_z;
	double phi = rand_num(gen) * 2.0 * M_PI;

	double x = sqrt(1 - z * z) * cos(phi);
	double y = sqrt(1 - z * z) * sin(phi);

	random_dir[0] = x;
	random_dir[1] = y;
	random_dir[2] = z;
	random_dir.normalize();

	if (center_dir[0] == 0 && center_dir[1] == 0 && center_dir[2] == 0)
		return;

	// Find the rotation axis u and rotation angle
	// rotate the cone to be centered at center_dir
	Eigen::Vector3d pole(0.0, 0.0, 1.0);
	Eigen::Vector3d u = pole.cross(center_dir);
	u.normalize();

	double theta = acos(center_dir.dot(pole));

	// Convert rotation axis and angle to 3x3 rotation matrix

	Eigen::Matrix3d rot;
	get_rotation_m(u, theta, rot);

	random_dir = rot * random_dir;
}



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
	std::vector<std::vector<bool>> & component_cutting_faces)
{
	// Check the number of components
	Eigen::VectorXi component_ids;
	igl::facet_components(F_parent, component_ids);

	int n_components = component_ids.maxCoeff() + 1;
	//if (print_debug_info)
	//	std::cout << "  # Connected Components: " << n_components << std::endl;

	component_Vs.clear();
	component_Vs.resize(n_components);

	component_Fs.clear();
	component_Fs.resize(n_components);

	component_cutting_faces.clear();
	component_cutting_faces.resize(n_components);

	if (n_components > 1)
	{
		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < component_ids.size(); f++)
		{
			int c_idx = component_ids(f);
			component_faces.at(c_idx).push_back(F_parent.row(f));

			if (new_faces(f) >= num_prev_faces)
				component_cutting_faces.at(c_idx).push_back(true);
			else if (prev_cutting_face.at(new_faces(f)))
				component_cutting_faces.at(c_idx).push_back(true);
			else
				component_cutting_faces.at(c_idx).push_back(false);
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces.at(c);

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector3d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector3d v0 = V_parent.row(old_v0_idx);
				Eigen::Vector3d v1 = V_parent.row(old_v1_idx);
				Eigen::Vector3d v2 = V_parent.row(old_v2_idx);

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

			V_compo.resize(vertices.size(), 3);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}
	}
	else
	{
		component_Vs.at(0) = V_parent;
		component_Fs.at(0) = F_parent;
		
		std::vector<bool> is_cutting_face(new_faces.rows(), false);
		for (int f = 0; f < new_faces.rows(); f++)
		{
			// Newly added facea are cutting faces
			if (new_faces(f) >= num_prev_faces)
				is_cutting_face.at(f) = true;
			// Cutting faces from previous level also should be cutting faces
			else if (prev_cutting_face.at(new_faces(f)))
				is_cutting_face.at(f) = true;
		}
		component_cutting_faces.at(0) = is_cutting_face;
	}

	return n_components;
}




int divide_connected_components2(
	Eigen::MatrixXd & V_parent,
	Eigen::MatrixXi & F_parent,
	std::vector<bool> & current_cutting_faces,
	std::vector<Eigen::MatrixXd> & component_Vs,
	std::vector<Eigen::MatrixXi> & component_Fs,
	std::vector<std::vector<bool>> & component_cutting_faces)
{
	// Check the number of components
	Eigen::VectorXi component_ids;
	igl::facet_components(F_parent, component_ids);

	int n_components = component_ids.maxCoeff() + 1;
	//if (print_debug_info)
	//	std::cout << "  # Connected Components: " << n_components << std::endl;

	component_Vs.clear();
	component_Vs.resize(n_components);

	component_Fs.clear();
	component_Fs.resize(n_components);

	component_cutting_faces.clear();
	component_cutting_faces.resize(n_components);

	if (n_components > 1)
	{
		// Connected component to faces
		std::vector<std::vector<Eigen::Vector3i>> component_faces;
		component_faces.resize(n_components);

		for (int f = 0; f < component_ids.size(); f++)
		{
			int c_idx = component_ids(f);
			component_faces.at(c_idx).push_back(F_parent.row(f));
			component_cutting_faces.at(c_idx).push_back(current_cutting_faces.at(f));
		}

		for (int c = 0; c < component_faces.size(); c++)
		{
			std::vector<Eigen::Vector3i> faces = component_faces[c];

			Eigen::MatrixXd V_compo;
			Eigen::MatrixXi F_compo;
			F_compo.resize(faces.size(), 3);

			// Fix the vertices idx
			std::vector<Eigen::Vector3d> vertices;
			std::map<int, int> v_idx_map;
			for (int f = 0; f < faces.size(); f++)
			{
				int old_v0_idx = faces[f][0];
				int old_v1_idx = faces[f][1];
				int old_v2_idx = faces[f][2];

				Eigen::Vector3d v0 = V_parent.row(old_v0_idx);
				Eigen::Vector3d v1 = V_parent.row(old_v1_idx);
				Eigen::Vector3d v2 = V_parent.row(old_v2_idx);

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

			V_compo.resize(vertices.size(), 3);
			for (int k = 0; k < vertices.size(); k++)
				V_compo.row(k) = vertices[k];

			component_Vs.at(c) = V_compo;
			component_Fs.at(c) = F_compo;
		}
	}
	else
	{
		component_Vs.at(0) = V_parent;
		component_Fs.at(0) = F_parent;
		component_cutting_faces.at(0) = current_cutting_faces;
	}

	return n_components;
}




/// ==================================================================
/// Determine if 2 line segments (x1, y1) and (x2, y2) are overlapping
bool line_overlap(
	double x1,
	double y1,
	double x2,
	double y2)
{
	return (x1 >= y1 && x1 <= y2) ||
		   (x2 >= y1 && x2 <= y2) ||
		   (y1 >= x1 && y1 <= x2) ||
		   (y2 >= x1 && y2 <= x2);
}



/// ==================================================================
/// Convert std::vector to Eigen matrixes
void convert_to_Eigen(
	std::vector<Eigen::VectorXd> & vectors,
	Eigen::MatrixXd & matrix)
{
	int dim = vectors.at(0).rows();
	
	matrix.resize(vectors.size(), dim);
	for (int i = 0; i < vectors.size(); i++)
	{
		for (int j = 0; j < dim; j++)
		{
			matrix(i, j) = vectors.at(i)(j);
		}
	}
}


/// ==================================================================
/// Convert std::vector to Eigen matrixes
void convert_to_Eigen(
	std::vector<Eigen::VectorXi> & vectors,
	Eigen::MatrixXi & matrix)
{
	int dim = vectors.at(0).rows();

	matrix.resize(vectors.size(), dim);
	for (int i = 0; i < vectors.size(); i++)
	{
		for (int j = 0; j < dim; j++)
		{
			matrix(i, j) = vectors.at(i)(j);
		}
	}
}



/// ==================================================================
/// Print out the informations of final slices
void print_final_info(
	int n_level,
	int final_voxel_count,
	std::vector<std::tuple<int, int, int, int, int, int>> & final_slices,
	std::string basedir,
	std::string modelname)
{
	// Store the final slice information for packing
	std::cout << std::endl;
	std::cout << "Level: " << n_level << std::endl;
	std::cout << "Final #Voxel: " << final_voxel_count << std::endl;
	std::cout << std::endl;

	FILE *final_info_file;
	std::string final_info_file_name = basedir + "/" + modelname + "_final_info.txt";
	final_info_file = fopen(final_info_file_name.c_str(), "w");

	std::cout << "Final Slices: " << std::endl;
	for (int i = 0; i < final_slices.size(); i++)
	{
		printf("level: %d; model_idx: %d; dir_idx: %d;  t_idx: %d;  slice_idx: %d;  compo_idx: %d\n",
			std::get<0>(final_slices.at(i)),
			std::get<1>(final_slices.at(i)),
			std::get<2>(final_slices.at(i)),
			std::get<3>(final_slices.at(i)),
			std::get<4>(final_slices.at(i)),
			std::get<5>(final_slices.at(i)));

		std::string slice_file_name =
			std::to_string(std::get<0>(final_slices.at(i))) + "_" +
			std::to_string(std::get<2>(final_slices.at(i))) + "_" +
			std::to_string(std::get<3>(final_slices.at(i))) + "_" +
			modelname + "_" + 
			std::to_string(std::get<1>(final_slices.at(i))) + "_slice_" +
			std::to_string(std::get<4>(final_slices.at(i))) + "_compo_" +
			std::to_string(std::get<5>(final_slices.at(i))) + ".obj";
		fprintf(final_info_file, "%s\n", slice_file_name.c_str());
	}

	fclose(final_info_file);
}



void compute_vertex_normal(
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F,
	Eigen::VectorXd & areas, 
	Eigen::MatrixXd & N_faces, 
	Eigen::MatrixXd & N_vertices)
{
	N_vertices.resize(V.rows(), 3);
	
	std::vector<std::vector<int>> VF;
	std::vector<std::vector<int>> VFi;
	igl::vertex_triangle_adjacency(V.rows(), F, VF, VFi);

	for (int i = 0; i < V.rows(); i++)
	{
		double total_area = 0.0;
		for (int j = 0; j < VF.at(i).size(); j++)
		{
			int f_id = VF.at(i).at(j);
			total_area += areas(f_id);
		}
		//if (total_area == 0.0)
		//{
		//	std::cout << "Something is wrong!" << std::endl;
		//	std::cout << "v_idx: " << i << std::endl;
		//	for (int j = 0; j < VF.at(i).size(); j++)
		//		std::cout << VF.at(i).at(j) << std::endl;
		//}
		
		Eigen::Vector3d v_n(0.0, 0.0, 0.0);
		for (int j = 0; j < VF.at(i).size(); j++)
		{
			int f_id = VF.at(i).at(j);
			if (areas(f_id) != 0)
			//if (areas(f_id) > 0.01)
			{
				v_n = v_n + (areas(f_id) / total_area) * N_faces.row(f_id).transpose();
			}
		}

		//v_n.normalize();
		N_vertices.row(i) = v_n;
	}
}



void compute_vertex_normal2(
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXd & areas,
	std::vector<bool> & is_cutting_face,
	Eigen::MatrixXd & N_faces,
	Eigen::MatrixXd & N_vertices)
{
	N_vertices.resize(V.rows(), 3);

	std::vector<std::vector<int>> VF;
	std::vector<std::vector<int>> VFi;
	igl::vertex_triangle_adjacency(V.rows(), F, VF, VFi);

	for (int i = 0; i < V.rows(); i++)
	{
		double total_area = 0.0;
		for (int j = 0; j < VF.at(i).size(); j++)
		{
			int f_id = VF.at(i).at(j);
			if (!is_cutting_face.at(f_id))
				total_area += areas(f_id);
		}
		//if (total_area == 0.0)
		//{
		//	std::cout << "Something is wrong!" << std::endl;
		//	std::cout << "v_idx: " << i << std::endl;
		//	for (int j = 0; j < VF.at(i).size(); j++)
		//		std::cout << VF.at(i).at(j) << std::endl;
		//}

		Eigen::Vector3d v_n(0.0, 0.0, 0.0);
		for (int j = 0; j < VF.at(i).size(); j++)
		{
			int f_id = VF.at(i).at(j);
			if (areas(f_id) != 0.0 && !is_cutting_face.at(f_id))
			{
				v_n = v_n + (areas(f_id) / total_area) * N_faces.row(f_id).transpose();
			}
		}

		//v_n.normalize();
		N_vertices.row(i) = v_n;
	}
}











void merge_yellow_interval(
	double thin_epsilon,
	std::vector<std::pair<double, double>> & old_intervals, 
	std::vector<std::pair<double, double>> & new_intervals)
{
	new_intervals.clear();

	// merge yellow intervals
	if (old_intervals.size() == 1)
	{
		new_intervals.push_back(old_intervals.at(0));
	}
	else
	{
		std::pair<double, double> current_interval(0, 0);
		int idx = 0;

		for (std::pair<double, double> elem : old_intervals)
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
				if (dis > thin_epsilon)
				{
					new_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));
					current_interval.first = elem.first;
					current_interval.second = elem.second;
				}
				else if(current_interval.second < elem.second)
				{
					current_interval.second = elem.second;
				}

				//printf("idx %d: [%f %f]\n", idx, current_interval.first, current_interval.second);

				if (idx == old_intervals.size() - 1)
					new_intervals.push_back(std::pair<double, double>(current_interval.first, current_interval.second));

				idx++;
			}
		}
	}
}





void merge_grey_interval(
	double thin_epsilon,
	double path_dis,
	std::vector<std::pair<double, double>> & new_blocked_intervals,
	std::vector<std::pair<double, double>> & new_exposed_intervals)
{
	new_exposed_intervals.clear();

	// Get exposed intervals
	double current_dis = 0.0;
	for (int i = 0; i < new_blocked_intervals.size(); i++)
	{
		std::pair<double, double> elem = new_blocked_intervals.at(i);
		if (elem.first != 0.0)
		{
			if (i == 0 && elem.first < thin_epsilon)
			{
				new_blocked_intervals.at(i).first = 0.0;
			}
			else
			{
				std::pair<double, double> exposed_elem;
				exposed_elem.first = current_dis;
				exposed_elem.second = elem.first;
				new_exposed_intervals.push_back(exposed_elem);
			}
		}

		current_dis = elem.second;
	}
	if (current_dis != path_dis)
	{
		if ((path_dis - current_dis) > thin_epsilon)
			new_exposed_intervals.push_back(std::pair<double, double>(current_dis, path_dis));
		else
			new_blocked_intervals.at(new_blocked_intervals.size() - 1).second = path_dis;
	}
}



bool read_obj_file_with_mtu(
	std::string filename,
	std::string basedir,
	int & dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material)
{

	if (sscanf(filename.c_str(), "%*d_%*[^_]_%d", &dir_idx) != 1 || dir_idx < 0)
		throw std::runtime_error(std::string("Could not parse the milling direction ID from model name: ") + filename);


	std::string file = basedir + "/" + filename;

	// Read file
	FILE * obj_file = fopen(file.c_str(), "r");
	if(!obj_file)
	{
		printf("Could not find file: %s\n", file.c_str());
		return false;
	}

	std::vector<Eigen::Vector3d> V_vec;
	std::vector<Eigen::Vector3i> F_vec;
	std::vector<bool> F_mtls;

	// variables and constants to assist parsing the .obj file
	// Constant strings to compare against
	std::string v("v");
	std::string f("f");
	std::string tic_tac_toe("#");

	char line[2048];
	int line_no = 1;
	while (fgets(line, 2048, obj_file) != NULL)
	{
		char type[2048];
		// Read first word containing type
		if (sscanf(line, "%s", type) == 1)
		{
			// Get pointer to rest of line right after type
			char * l = &line[strlen(type)];
			if (type == v)
			{
				double coords[3];
				int count = sscanf(l, "%lf %lf %lf\n", &coords[0], &coords[1], &coords[2]);
				if (count != 3)
				{
					fprintf(stderr,
						"Error: readOBJ() vertex on line %d should have at least 3 coordinates",
						line_no);
					fclose(obj_file);
					return false;
				}
				Eigen::Vector3d v_coord;
				for (int i = 0; i < count; i++)
				{
					v_coord(i) = coords[i];
				}
				V_vec.push_back(v_coord);
			}
			else if (type == f)
			{
				const auto & shift = [&V](const int i)->int
				{
					return i < 0 ? i + V.size() : i - 1;
				};
				std::vector<int> f;
				// Read each "word" after type
				char word[2048];
				int offset;
				while (sscanf(l, "%s%n", word, &offset) == 1)
				{
					// adjust offset
					l += offset;
					// Process word
					long int i, it, in;
					if (sscanf(word, "%ld/%ld/%ld", &i, &it, &in) == 3)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld/%ld", &i, &it) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld//%ld", &i, &in) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld", &i) == 1)
					{
						f.push_back(shift(i));
					}
					else
					{
						fprintf(stderr,
							"Error: readOBJ() face on line %d has invalid element format\n",
							line_no);
						fclose(obj_file);
						return false;
					}
				}
				if (f.size() == 3)
				{
					Eigen::Vector3i face;
					for (int i = 0; i < 3; i++)
					{
						face(i) = f.at(i);
					}
					F_vec.push_back(face);
				}
				else
				{
					fprintf(stderr,
						"Error: readOBJ() face on line %d has invalid format\n", line_no);
					fclose(obj_file);
					return false;
				}
			}
			else if (strcmp("usemtl", type) == 0)
			{
				char mtl[2048];
				sscanf(l, "%s%n", mtl);
				if (strcmp(material.c_str(), mtl) == 0)
					F_mtls.push_back(true);
				else
					F_mtls.push_back(false);
			}
			else if (strlen(type) >= 1 && (type[0] == '#' ||
					 type[0] == 'g' ||
					 type[0] == 's' ||
					 strcmp("mtllib", type) == 0))
			{
				//ignore comments or other shit
			}
			else
			{
				//ignore any other lines
				fprintf(stderr,
					"Warning: readOBJ() ignored non-comment line %d:\n  %s",
					line_no,
					line);
			}
		}
		else
		{
			// ignore empty line
		}
		line_no++;
	}
	fclose(obj_file);

	assert(F_vec.size() == F_mtls.size());
	
	V.resize(V_vec.size(), 3);
	F.resize(F_vec.size(), 3);
	is_cutting_face.resize(F_vec.size(), false);

	for (int v_idx = 0; v_idx < V_vec.size(); v_idx++)
		V.row(v_idx) = V_vec.at(v_idx);

	for (int f_idx = 0; f_idx < F_vec.size(); f_idx++)
	{
		F.row(f_idx) = F_vec.at(f_idx);
		is_cutting_face.at(f_idx) = F_mtls.at(f_idx);
	}

	return true;
}






bool read_obj_file_with_mtu2(
	std::string filename,
	std::string basedir,
	int & dir_idx,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material)
{
	std::size_t idx_s;
	std::size_t idx_e;

	std::size_t idx = filename.find("_");
	int cnt = 1;
	while (cnt < 4)
	{
		idx = filename.find("_", idx + 1);
		if (idx == std::string::npos)
			idx_s = std::string::npos;
		cnt++;
		if (cnt == 3)
			idx_s = idx;
		if (cnt == 4)
			idx_e = idx;
	}

	dir_idx = -1;
	if (idx_s == std::string::npos)
		std::cout << "Cannot find idx of directions from filename: " << filename << std::endl;
	else
	{
		dir_idx = stoi(filename.substr(idx_s + 1, idx_e - idx_s - 1));
		//std::cout << dir_idx << std::endl;
	}

	std::string file = basedir + "/" + filename;

	// Read file
	FILE * obj_file = fopen(file.c_str(), "r");

	std::vector<Eigen::Vector3d> V_vec;
	std::vector<Eigen::Vector3i> F_vec;
	std::vector<bool> F_mtls;

	// variables and constants to assist parsing the .obj file
	// Constant strings to compare against
	std::string v("v");
	std::string f("f");
	std::string tic_tac_toe("#");

	char line[2048];
	int line_no = 1;
	while (fgets(line, 2048, obj_file) != NULL)
	{
		char type[2048];
		// Read first word containing type
		if (sscanf(line, "%s", type) == 1)
		{
			// Get pointer to rest of line right after type
			char * l = &line[strlen(type)];
			if (type == v)
			{
				double coords[3];
				int count = sscanf(l, "%lf %lf %lf\n", &coords[0], &coords[1], &coords[2]);
				if (count != 3)
				{
					fprintf(stderr,
						"Error: readOBJ() vertex on line %d should have at least 3 coordinates",
						line_no);
					fclose(obj_file);
					return false;
				}
				Eigen::Vector3d v_coord;
				for (int i = 0; i < count; i++)
				{
					v_coord(i) = coords[i];
				}
				V_vec.push_back(v_coord);
			}
			else if (type == f)
			{
				const auto & shift = [&V](const int i)->int
				{
					return i < 0 ? i + V.size() : i - 1;
				};
				std::vector<int> f;
				// Read each "word" after type
				char word[2048];
				int offset;
				while (sscanf(l, "%s%n", word, &offset) == 1)
				{
					// adjust offset
					l += offset;
					// Process word
					long int i, it, in;
					if (sscanf(word, "%ld/%ld/%ld", &i, &it, &in) == 3)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld/%ld", &i, &it) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld//%ld", &i, &in) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld", &i) == 1)
					{
						f.push_back(shift(i));
					}
					else
					{
						fprintf(stderr,
							"Error: readOBJ() face on line %d has invalid element format\n",
							line_no);
						fclose(obj_file);
						return false;
					}
				}
				if (f.size() == 3)
				{
					Eigen::Vector3i face;
					for (int i = 0; i < 3; i++)
					{
						face(i) = f.at(i);
					}
					F_vec.push_back(face);
				}
				else
				{
					fprintf(stderr,
						"Error: readOBJ() face on line %d has invalid format\n", line_no);
					fclose(obj_file);
					return false;
				}
			}
			else if (strcmp("usemtl", type) == 0)
			{
				char mtl[2048];
				sscanf(l, "%s%n", mtl);
				if (strcmp(material.c_str(), mtl) == 0)
					F_mtls.push_back(true);
				else
					F_mtls.push_back(false);
			}
			else if (strlen(type) >= 1 && (type[0] == '#' ||
				type[0] == 'g' ||
				type[0] == 's' ||
				strcmp("mtllib", type) == 0))
			{
				//ignore comments or other shit
			}
			else
			{
				//ignore any other lines
				fprintf(stderr,
					"Warning: readOBJ() ignored non-comment line %d:\n  %s",
					line_no,
					line);
			}
		}
		else
		{
			// ignore empty line
		}
		line_no++;
	}
	fclose(obj_file);

	assert(F_vec.size() == F_mtls.size());

	V.resize(V_vec.size(), 3);
	F.resize(F_vec.size(), 3);
	is_cutting_face.resize(F_vec.size(), false);

	for (int v_idx = 0; v_idx < V_vec.size(); v_idx++)
		V.row(v_idx) = V_vec.at(v_idx);

	for (int f_idx = 0; f_idx < F_vec.size(); f_idx++)
	{
		F.row(f_idx) = F_vec.at(f_idx);
		is_cutting_face.at(f_idx) = F_mtls.at(f_idx);
	}

	return true;
}



bool read_obj_file_with_mtu3(
	std::string file,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::string & material)
{
	// Read file
	FILE * obj_file = fopen(file.c_str(), "r");

	std::vector<Eigen::Vector3d> V_vec;
	std::vector<Eigen::Vector3i> F_vec;
	std::vector<bool> F_mtls;

	// variables and constants to assist parsing the .obj file
	// Constant strings to compare against
	std::string v("v");
	std::string f("f");
	std::string tic_tac_toe("#");

	char line[2048];
	int line_no = 1;
	while (fgets(line, 2048, obj_file) != NULL)
	{
		char type[2048];
		// Read first word containing type
		if (sscanf(line, "%s", type) == 1)
		{
			// Get pointer to rest of line right after type
			char * l = &line[strlen(type)];
			if (type == v)
			{
				double coords[3];
				int count = sscanf(l, "%lf %lf %lf\n", &coords[0], &coords[1], &coords[2]);
				if (count != 3)
				{
					fprintf(stderr,
						"Error: readOBJ() vertex on line %d should have at least 3 coordinates",
						line_no);
					fclose(obj_file);
					return false;
				}
				Eigen::Vector3d v_coord;
				for (int i = 0; i < count; i++)
				{
					v_coord(i) = coords[i];
				}
				V_vec.push_back(v_coord);
			}
			else if (type == f)
			{
				const auto & shift = [&V](const int i)->int
				{
					return i < 0 ? i + V.size() : i - 1;
				};
				std::vector<int> f;
				// Read each "word" after type
				char word[2048];
				int offset;
				while (sscanf(l, "%s%n", word, &offset) == 1)
				{
					// adjust offset
					l += offset;
					// Process word
					long int i, it, in;
					if (sscanf(word, "%ld/%ld/%ld", &i, &it, &in) == 3)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld/%ld", &i, &it) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld//%ld", &i, &in) == 2)
					{
						f.push_back(shift(i));
					}
					else if (sscanf(word, "%ld", &i) == 1)
					{
						f.push_back(shift(i));
					}
					else
					{
						fprintf(stderr,
							"Error: readOBJ() face on line %d has invalid element format\n",
							line_no);
						fclose(obj_file);
						return false;
					}
				}
				if (f.size() == 3)
				{
					Eigen::Vector3i face;
					for (int i = 0; i < 3; i++)
					{
						face(i) = f.at(i);
					}
					F_vec.push_back(face);
				}
				else
				{
					fprintf(stderr,
						"Error: readOBJ() face on line %d has invalid format\n", line_no);
					fclose(obj_file);
					return false;
				}
			}
			else if (strcmp("usemtl", type) == 0)
			{
				char mtl[2048];
				sscanf(l, "%s%n", mtl);
				if (strcmp(material.c_str(), mtl) == 0)
					F_mtls.push_back(true);
				else
					F_mtls.push_back(false);
			}
			else if (strlen(type) >= 1 && (type[0] == '#' ||
				type[0] == 'g' ||
				type[0] == 's' ||
				strcmp("mtllib", type) == 0))
			{
				//ignore comments or other shit
			}
			else
			{
				//ignore any other lines
				fprintf(stderr,
					"Warning: readOBJ() ignored non-comment line %d:\n  %s",
					line_no,
					line);
			}
		}
		else
		{
			// ignore empty line
		}
		line_no++;
	}
	fclose(obj_file);

	assert(F_vec.size() == F_mtls.size());

	V.resize(V_vec.size(), 3);
	F.resize(F_vec.size(), 3);
	is_cutting_face.resize(F_vec.size(), false);

	for (int v_idx = 0; v_idx < V_vec.size(); v_idx++)
		V.row(v_idx) = V_vec.at(v_idx);

	for (int f_idx = 0; f_idx < F_vec.size(); f_idx++)
	{
		F.row(f_idx) = F_vec.at(f_idx);
		is_cutting_face.at(f_idx) = F_mtls.at(f_idx);
	}

	return true;
}






void read_slices2(
	std::string basedir,
	std::vector<std::string>& filenames, 
	std::vector<std::vector<Eigen::MatrixXd>>& slices_V, 
	std::vector<std::vector<Eigen::MatrixXi>>& slices_F, 
	std::vector<std::vector<std::vector<bool>>>& slices_cutting_face, 
	std::vector<int>& slice_dirs,
	std::string & material)
{
	std::map<int, std::vector<std::string>> block_filenames;
	std::map<int, int> block_idxs;

	for (int file = 0; file < filenames.size(); file++)
	{
		std::string afile = filenames.at(file);

		std::size_t idx = afile.find("_");
		//std::cout << idx << std::endl;
		int block_idx = stoi(afile.substr(0, idx));
		//std::cout << block_idx << std::endl;

		if (block_filenames.find(block_idx) != block_filenames.end())
		{
			block_filenames.at(block_idx).push_back(afile);
		}
		else
		{
			std::vector<std::string> a_block_files;
			a_block_files.push_back(afile);
			block_filenames.insert(std::pair<int, std::vector<std::string>>(block_idx, a_block_files));
		}
	}


	slices_V.resize(block_filenames.size());
	slices_F.resize(block_filenames.size());
	slices_cutting_face.resize(block_filenames.size());
	slice_dirs.resize(block_filenames.size());

	for (const auto &pair : block_filenames)
	{
		int block_idx = pair.first;
		std::vector<std::string> block_files = pair.second;
		std::vector<Eigen::MatrixXd> vs;
		std::vector<Eigen::MatrixXi> fs;
		std::vector<std::vector<bool>> cutting_faces;
		vs.resize(block_files.size());
		fs.resize(block_files.size());
		cutting_faces.resize(block_files.size());
		for (int i = 0; i < block_files.size(); i++)
		{
			Eigen::MatrixXd V;
			Eigen::MatrixXi F;
			std::vector<bool> is_cutting_face;
			int dir_idx;
			read_obj_file_with_mtu(block_files.at(i), basedir, dir_idx, V, F, is_cutting_face, material);
			slice_dirs.at(block_idx) = dir_idx;
			vs.at(i) = V;
			fs.at(i) = F;
			cutting_faces.at(i) = is_cutting_face;
		}
		slices_V.at(block_idx) = vs;
		slices_F.at(block_idx) = fs;
		slices_cutting_face.at(block_idx) = cutting_faces;
	}
}


// Find the neighbors exclude the points on cutting face
// return the number of adjacent cutting face
int find_neighbors(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & neighbor_vs)
{
	int num_cutting_face = 0;
	std::vector<int> adj_F = adjVF.at(v_idx);

	// Exclude neighbors that are on cutting face
	std::unordered_set<int> neigh_vs;
	for (int i = 0; i < adj_F.size(); i++)
	{
		int f_idx = adj_F.at(i);
		Eigen::Vector3i f = F.row(f_idx);

		if (!is_cutting_face.at(f_idx))
		{
			for (int j = 0; j < 3; j++)
			{
				if (f(j) != v_idx)
					neigh_vs.insert(f(j));
			}
		}
		else
		{
			num_cutting_face++;
		}
	}

	for (int n_v_idx : neigh_vs)
	{
		neighbor_vs.push_back(n_v_idx);
	}

	return num_cutting_face;
}



int find_2nd_neighbors(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & neighbor_vs)
{
	int num_cutting_face = 0;
	std::vector<int> adj_F = adjVF.at(v_idx);

	// Exclude neighbors that are on cutting face
	std::unordered_set<int> neigh_vs;
	for (int i = 0; i < adj_F.size(); i++)
	{
		int f_idx = adj_F.at(i);
		Eigen::Vector3i f = F.row(f_idx);

		if (!is_cutting_face.at(f_idx))
		{
			for (int j = 0; j < 3; j++)
			{
				if (f(j) != v_idx)
					neigh_vs.insert(f(j));
			}
		}
		else
		{
			num_cutting_face++;
		}
	}

	for (int n_v_idx : neigh_vs)
	{
		std::vector<int> second_ring;
		find_neighbors(n_v_idx, adjVF, F, is_cutting_face, second_ring);
		
		for (int j = 0; j < second_ring.size(); j++)
		{
			int n_n_v_idx = second_ring.at(j);
			if (n_n_v_idx != v_idx && neigh_vs.find(n_n_v_idx) == neigh_vs.end())
			{
				neighbor_vs.push_back(n_n_v_idx);
			}
		}
	}

	return num_cutting_face;
}



double smoothed_distance(
	int v_idx,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	Eigen::Vector3d & start_point,
	Eigen::Vector3d & slice_dir)
{
	std::vector<int> neighbor_vs;
	find_neighbors(v_idx, adjVF, F, is_cutting_face, neighbor_vs);

	double distance = 0.0;
	for (int i = 0; i < neighbor_vs.size(); i++)
	{
		int n_v_idx = neighbor_vs.at(i);
		Eigen::Vector3d n_v_coord = V.row(n_v_idx);

		Eigen::Vector3d n_v_d = n_v_coord - start_point;
		double n_v_dis = n_v_d.dot(slice_dir);

		distance += n_v_dis;
	}

	double smoothed_dis = distance / neighbor_vs.size();
	return smoothed_dis;
}



int get_oriented_neighbor(
	int v_idx,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & oriented_f,
	std::vector<int> & oriented_v)
{
	std::vector<int> adj_F = adjVF.at(v_idx);
	std::vector<int> adj_V = adjVV.at(v_idx);

	oriented_f.push_back(adj_F.at(0));

	int num_cutting_face = 0;
	if (is_cutting_face.at(adj_F.at(0)))
		num_cutting_face++;

	int prev_f = adj_F.at(0);
	while (oriented_f.size() < adj_F.size())
	{
		for (int f = 0; f < 3; f++)
		{
			int f_idx = adjTT(prev_f, f);
			if (std::find(adj_F.begin(), adj_F.end(), f_idx) != adj_F.end() &&
				std::find(oriented_f.begin(), oriented_f.end(), f_idx) == oriented_f.end())
			{
				oriented_f.push_back(f_idx);
				prev_f = f_idx;

				if (is_cutting_face.at(f_idx))
					num_cutting_face++;

				break;
			}
		}
	}


	// handle cutting face
	if (num_cutting_face != 0)
	{
		std::vector<int> new_oriented_f;
		int start_f_idx = -1;
		for (int i = 0; i < oriented_f.size() - 1; i++)
		{
			int f_idx = oriented_f.at(i);
			int next_f_idx = oriented_f.at(i + 1);

			if (is_cutting_face.at(f_idx) && !is_cutting_face.at(next_f_idx))
			{
				start_f_idx = i + 1;
				break;
			}
		}

		if (start_f_idx == -1)
			start_f_idx = 0;

		for (int i = 0; i < oriented_f.size() - num_cutting_face; i++)
		{
			int idx = start_f_idx + i;
			if (idx >= oriented_f.size())
				idx = idx - oriented_f.size();
			new_oriented_f.push_back(oriented_f.at(idx));
		}

		oriented_f = new_oriented_f;
	}

	//printf("Oriented first ring of faces: %d \n", v_idx);
	//for (int i = 0; i < oriented_f.size(); i++)
	//	printf("%d ", oriented_f.at(i));
	//printf("\n");


	// Get oriented vertices

	// Find the first vertex
	int first_f = oriented_f.at(0);
	int second_f = oriented_f.at(1);
	int share_v = -1;
	for (int i = 0; i < 3; i++)
	{
		int v_in_first_f = F(first_f, i);
		if (v_in_first_f != v_idx)
		{
			for (int j = 0; j < 3; j++)
			{
				int v_in_second_f = F(second_f, j);
				if (v_in_first_f == v_in_second_f)
				{
					share_v = v_in_first_f;
					break;
				}
			}
		}
	}

	if (num_cutting_face > 0)
	{
		for (int i = 0; i < 3; i++)
		{
			if (F(first_f, i) != v_idx && F(first_f, i) != share_v)
			{
				oriented_v.push_back(F(first_f, i));
				break;
			}
		}
		oriented_v.push_back(share_v);
	}
	else
	{
		oriented_v.push_back(share_v);
	}

	for (int i = 1; i < oriented_f.size(); i++)
	{
		int f_idx = oriented_f.at(i);

		for (int j = 0; j < 3; j++)
		{
			int n_v_idx = F(f_idx, j);
			if (n_v_idx != v_idx &&
				std::find(oriented_v.begin(), oriented_v.end(), n_v_idx) == oriented_v.end())
			{
				oriented_v.push_back(n_v_idx);
				break;
			}
		}
	}

	//printf("Oriented first ring of vertices: %d \n", v_idx);
	//for (int i = 0; i < oriented_v.size(); i++)
	//	printf("%d ", oriented_v.at(i));
	//printf("\n");

	return num_cutting_face;
}





void get_oriented_2nd_neighbor(
	int v_idx,
	std::vector<std::vector<int>> & adjVV,
	std::vector<std::vector<int>> & adjVF,
	Eigen::MatrixXi & adjTT,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face,
	std::vector<int> & second_oriented_f,
	std::vector<int> & second_oriented_v)
{
	std::vector<int> adj_F = adjVF.at(v_idx);
	std::vector<int> adj_V = adjVV.at(v_idx);

	std::vector<int> oriented_f;
	std::vector<int> oriented_v;

	int first_ring_cutting_face = get_oriented_neighbor(v_idx, adjVV, adjVF, adjTT, F, is_cutting_face, oriented_f, oriented_v);

	bool is_second_ring_cutting_face = false;

	if (first_ring_cutting_face == 0)
	{
		for (int i = 0; i < oriented_v.size(); i++)
		{
			std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
			for (int j = 0; j < adj_F.size(); j++)
			{
				if (is_cutting_face.at(adj_F.at(j)))
				{
					is_second_ring_cutting_face = true;
				}
			}
		}

		// If the second ring doesn't have cutting faces
		if (!is_second_ring_cutting_face)
		{
			// Second ring
			std::unordered_set<int> second_ring_f;
			for (int i = 0; i < oriented_v.size(); i++)
			{
				std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
				for (int j = 0; j < adj_F.size(); j++)
				{
					int second_n_f = adj_F.at(j);
					if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f) == oriented_f.end())
					{
						int num_vertices_in_adj_v = 0;
						for (int k = 0; k < 3; k++)
						{
							int v_in_second_n_f = F(second_n_f, k);
							if (std::find(oriented_v.begin(), oriented_v.end(), v_in_second_n_f) != oriented_v.end())
								num_vertices_in_adj_v++;
						}

						if (num_vertices_in_adj_v < 3)
							second_ring_f.insert(second_n_f);
					}
				}
			}

			int f_idx = oriented_f.at(0);
			for (int i = 0; i < 3; i++)
			{
				int second_n_f_idx = adjTT(f_idx, i);
				if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f_idx) == oriented_f.end() &&
					std::find(second_ring_f.begin(), second_ring_f.end(), second_n_f_idx) != second_ring_f.end())
				{
					second_oriented_f.push_back(second_n_f_idx);
					break;
				}
			}

			int prev_f = second_oriented_f.at(0);
			bool finished = false;
			while (second_oriented_f.size() < second_ring_f.size() && !finished)
			{
				int neighbors_not_valid = 0;
				for (int f = 0; f < 3; f++)
				{
					int f_idx = adjTT(prev_f, f);
					if (std::find(second_ring_f.begin(), second_ring_f.end(), f_idx) != second_ring_f.end() &&
						std::find(second_oriented_f.begin(), second_oriented_f.end(), f_idx) == second_oriented_f.end())
					{
						second_oriented_f.push_back(f_idx);
						prev_f = f_idx;

						break;
					}
					else
					{
						neighbors_not_valid++;
					}
				}

				if (neighbors_not_valid == 3)
					finished = true;
			}
		}
		else
		{
			/// Second ring has cutting faces
			// Second ring
			std::unordered_set<int> second_ring_f;
			for (int i = 0; i < oriented_v.size(); i++)
			{
				std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
				for (int j = 0; j < adj_F.size(); j++)
				{
					int second_n_f = adj_F.at(j);
					if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f) == oriented_f.end() &&
						!is_cutting_face.at(second_n_f))
					{
						int num_vertices_in_adj_v = 0;
						for (int k = 0; k < 3; k++)
						{
							int v_in_second_n_f = F(second_n_f, k);
							if (std::find(oriented_v.begin(), oriented_v.end(), v_in_second_n_f) != oriented_v.end())
								num_vertices_in_adj_v++;
						}

						if (num_vertices_in_adj_v < 3)
							second_ring_f.insert(second_n_f);
					}
				}
			}

			// Find the start face
			for (int i = 0; i < oriented_v.size(); i++)
			{
				std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
				for (int j = 0; j < adj_F.size(); j++)
				{
					int second_n_f = adj_F.at(j);
					if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f) == oriented_f.end() &&
						std::find(second_ring_f.begin(), second_ring_f.end(), second_n_f) != second_ring_f.end() &&
						!is_cutting_face.at(second_n_f))
					{
						// The face is not in the first ring && in the second ring && is not cutting face
						// check if it the cutting face boundary
						int num_valid_neighbor = 0;
						for (int k = 0; k < 3; k++)
						{
							int second_n_n_f = adjTT(second_n_f, k);
							if (std::find(oriented_f.begin(), oriented_f.end(), second_n_n_f) == oriented_f.end() &&
								std::find(second_ring_f.begin(), second_ring_f.end(), second_n_n_f) != second_ring_f.end())
							{
								num_valid_neighbor++;
							}
						}

						if (num_valid_neighbor == 1)
						{
							second_oriented_f.push_back(second_n_f);
							break;
						}
					}
				}

				if (second_oriented_f.size() > 0)
					break;
			}

			int prev_f = second_oriented_f.at(0);
			while (second_oriented_f.size() < second_ring_f.size())
			{
				for (int f = 0; f < 3; f++)
				{
					int f_idx = adjTT(prev_f, f);
					if (std::find(second_ring_f.begin(), second_ring_f.end(), f_idx) != second_ring_f.end() &&
						std::find(second_oriented_f.begin(), second_oriented_f.end(), f_idx) == second_oriented_f.end())
					{
						second_oriented_f.push_back(f_idx);
						prev_f = f_idx;

						break;
					}
				}
			}
		}
	}
	else
	{
		// Second ring
		std::unordered_set<int> second_ring_f_set;
		for (int i = 0; i < oriented_v.size(); i++)
		{
			std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
			for (int j = 0; j < adj_F.size(); j++)
			{
				int second_n_f = adj_F.at(j);
				if (is_cutting_face.at(second_n_f))
				{
					is_second_ring_cutting_face = true;
				}
				else
				{
					if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f) == oriented_f.end())
					{
						int num_vertices_in_adj_v = 0;
						for (int k = 0; k < 3; k++)
						{
							int v_in_second_n_f = F(second_n_f, k);
							if (std::find(oriented_v.begin(), oriented_v.end(), v_in_second_n_f) != oriented_v.end())
								num_vertices_in_adj_v++;
						}

						if (num_vertices_in_adj_v < 3)
							second_ring_f_set.insert(second_n_f);
					}
				}
			}
		}


		// Find the start face
		for (int i = 0; i < oriented_v.size(); i++)
		{
			std::vector<int> adj_F = adjVF.at(oriented_v.at(i));
			for (int j = 0; j < adj_F.size(); j++)
			{
				int second_n_f = adj_F.at(j);
				if (std::find(oriented_f.begin(), oriented_f.end(), second_n_f) == oriented_f.end() &&
					std::find(second_ring_f_set.begin(), second_ring_f_set.end(), second_n_f) != second_ring_f_set.end() &&
					!is_cutting_face.at(second_n_f))
				{
					// The face is not in the first ring && in the second ring && is not cutting face
					// check if it the cutting face boundary
					int num_valid_neighbor = 0;
					for (int k = 0; k < 3; k++)
					{
						int second_n_n_f = adjTT(second_n_f, k);
						if (std::find(oriented_f.begin(), oriented_f.end(), second_n_n_f) == oriented_f.end() &&
							std::find(second_ring_f_set.begin(), second_ring_f_set.end(), second_n_n_f) != second_ring_f_set.end())
						{
							num_valid_neighbor++;
						}
					}

					if (num_valid_neighbor == 1)
					{
						second_oriented_f.push_back(second_n_f);
						break;
					}
				}
			}

			if (second_oriented_f.size() > 0)
				break;
		}

		int prev_f = second_oriented_f.at(0);
		while (second_oriented_f.size() < second_ring_f_set.size())
		{
			for (int f = 0; f < 3; f++)
			{
				int f_idx = adjTT(prev_f, f);
				if (std::find(second_ring_f_set.begin(), second_ring_f_set.end(), f_idx) != second_ring_f_set.end() &&
					std::find(second_oriented_f.begin(), second_oriented_f.end(), f_idx) == second_oriented_f.end())
				{
					second_oriented_f.push_back(f_idx);
					prev_f = f_idx;

					break;
				}
			}
		}
	}

	//printf("Oriented second ring of faces: %d \n", v_idx);
	//for (int i = 0; i < second_oriented_f.size(); i++)
	//	printf("%d ", second_oriented_f.at(i));
	//printf("\n");


	/// Get second ring oriented vertices

	// Find the first vertex
	int first_f = second_oriented_f.at(0);
	int second_f = second_oriented_f.at(1);
	int share_v = -1;
	for (int i = 0; i < 3; i++)
	{
		int v_in_first_f = F(first_f, i);
		if (std::find(oriented_v.begin(), oriented_v.end(), v_in_first_f) == oriented_v.end())
		{
			for (int j = 0; j < 3; j++)
			{
				int v_in_second_f = F(second_f, j);
				if (v_in_first_f == v_in_second_f)
				{
					share_v = v_in_first_f;
					break;
				}
			}
		}
	}


	if (is_second_ring_cutting_face)
	{
		for (int i = 0; i < 3; i++)
		{
			if (std::find(oriented_v.begin(), oriented_v.end(), F(first_f, i)) == oriented_v.end() &&
				F(first_f, i) != share_v)
			{
				second_oriented_v.push_back(F(first_f, i));
				break;
			}
		}
		second_oriented_v.push_back(share_v);
	}
	else
	{
		second_oriented_v.push_back(share_v);
	}


	for (int i = 1; i < second_oriented_f.size(); i++)
	{
		int f_idx = second_oriented_f.at(i);

		for (int j = 0; j < 3; j++)
		{
			int n_v_idx = F(f_idx, j);
			if (std::find(oriented_v.begin(), oriented_v.end(), n_v_idx) == oriented_v.end() &&
				std::find(second_oriented_v.begin(), second_oriented_v.end(), n_v_idx) == second_oriented_v.end())
			{
				second_oriented_v.push_back(n_v_idx);
				break;
			}
		}
	}

	//printf("Oriented second ring of vertices: %d \n", v_idx);
	//for (int i = 0; i < second_oriented_v.size(); i++)
	//	printf("%d ", second_oriented_v.at(i));
	//printf("\n");
}


//// Determine if a ray intersects a triangle
//bool ray_intersect_tri(
//	Eigen::Vector3d & ray_origin,
//	Eigen::Vector3d & ray_vector,
//	Eigen::Vector3d & v0,
//	Eigen::Vector3d & v1,
//	Eigen::Vector3d & v2,
//	double & dis)
//{
//	//const float EPSILON = 0.0000001;
//	const float EPSILON = 0.000001;
//
//	Eigen::Vector3d edge1, edge2, h, s, q;
//	float a, f, u, v;
//
//	edge1 = v1 - v0;
//	edge2 = v2 - v0;
//	h = ray_vector.cross(edge2);
//	a = edge1.dot(h);
//	if (a > -EPSILON && a < EPSILON)
//		return false;    // This ray is parallel to this triangle.
//
//	f = 1.0 / a;
//	s = ray_origin - v0;
//	u = f * s.dot(h);
//	if (u < 0.0 || u > 1.0)
//		return false;
//
//	q = s.cross(edge1);
//	v = f * ray_vector.dot(q);
//	if (v < 0.0 || u + v > 1.0)
//		return false;
//
//	// At this stage we can compute t to find out where the intersection point is on the line.
//	float t = f * edge2.dot(q);
//	if (t > EPSILON) // ray intersection
//	{
//		dis = t;
//		return true;
//	}
//	else // This means that there is a line intersection but not a ray intersection.
//		return false;
//}


//// Determine if a ray intersects a mesh by performing 
//// ray_intersect_tri for all triangles of a mesh
//bool ray_intersect_mesh(
//	Eigen::Vector3d & ray_origin,
//	Eigen::Vector3d & ray_vector,
//	Eigen::MatrixXd & V,
//	Eigen::MatrixXi & F,
//	std::vector<Eigen::Vector3d> & intersect_ps)
//{
//	intersect_ps.clear();
//
//	for (int i = 0; i < F.rows(); i++)
//	{
//		Eigen::Vector3d v0 = V.row(F(i, 0));
//		Eigen::Vector3d v1 = V.row(F(i, 1));
//		Eigen::Vector3d v2 = V.row(F(i, 2));
//
//		double t;
//		if (ray_intersect_tri(ray_origin, ray_vector, v0, v1, v2, t))
//		{
//			Eigen::Vector3d intersect_p = ray_origin + ray_vector * t;
//			intersect_ps.push_back(intersect_p);
//		}
//	}
//
//	return (intersect_ps.size() > 0);
//}


//// Read the file containing information about the
//// occluded part for each slice
//bool read_slice_compo_info(
//	std::string & filename,
//	std::vector<int> & slice_compo_info,
//	Eigen::Vector3d & slice_dir)
//{
//	int n_slice;
//
//	FILE *f = fopen(filename.c_str(), "r");
//	if (f != NULL)
//	{
//		char line[1024];
//		int line_no = 1;
//		while (fgets(line, 1024, f) != NULL)
//		{
//			char type[1024];
//			if ((sscanf(line, "%s", type)) == 1)
//			{
//				char * l = &line[strlen(type)];
//				if (strcmp(type, "total") == 0)
//				{
//					sscanf(l, "%d\n", &n_slice);
//					slice_compo_info.resize(n_slice);
//				}
//				if (strcmp(type, "s") == 0)
//				{
//					int i[2];
//					int count = sscanf(l, "%d %d\n", &i[0], &i[1]);
//					if (count != 2)
//					{
//						fprintf(stderr, "Error: read idx on line %d should have 2 numbers", line_no);
//						fclose(f);
//						return false;
//					}
//
//					slice_compo_info[i[0]] = i[1];
//				}
//				if (strcmp(type, "dir") == 0)
//				{
//					double x[3];
//					int count = sscanf(l, "%lf %lf %lf\n", &x[0], &x[1], &x[2]);
//					if (count != 3)
//					{
//						fprintf(stderr, "Error: read direction on line %d should have 3 coordinates", line_no);
//						fclose(f);
//						return false;
//					}
//					for (int i = 0; i < count; i++)
//					{
//						slice_dir[i] = x[i];
//					}
//				}
//			}
//		}
//
//		return true;
//	}
//	else
//	{
//		std::cout << "No slice compo info file exists! Slice the model first." << std::endl;
//		return false;
//	}
//}


//// Write the information about the occluded part for each
//// slice to a file
//bool write_slice_compo_info(
//	std::string & filename,
//	std::vector<int> & slice_compo_info)
//{
//	FILE *f = fopen(filename.c_str(), "w");
//	fprintf(f, "total %d\n", slice_compo_info.size());
//	for (int i = 0; i < slice_compo_info.size(); i++)
//	{
//		fprintf(f, "s %d %d\n", i, slice_compo_info[i]);
//	}
//	fclose(f);
//	return true;
//}