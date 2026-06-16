#include "occlusion_test.h"


/// =============================================================
/// Occlusion test for vertices by ray casting
void occlusion_test_V(
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_v,
	double offset,
	double thickness,
	std::vector<ACCESSIBLE> & V_accessibility)
{
	V_accessibility.clear();
	V_accessibility.resize(V.rows(), EMPTY);

	/// Using embree
	Eigen::MatrixXd N_faces;
	igl::per_face_normals_stable(V, F, N_faces);
	std::vector<int> R;
	ray_intersect_mesh_embree(V, N_v, slice_dir, V, F, N_faces, offset, thickness, R);
	for (int i = 0; i < R.size(); i++)
	{
		if (R.at(i) == 2)  // this point is not accessible from both directions
			V_accessibility[i] = NEITHER;
		else if (R.at(i) == 0)  // this point is accessible from negative direction
			V_accessibility[i] = NEGATIVE;
		else if (R.at(i) == 1)  // this point is accessible from positive direction
			V_accessibility[i] = POSITIVE;
		else // both direction can be reachable
			V_accessibility[i] = BOTH;

		//std::cout << i << " : " << accessible_str[V_accessibility[i]] << std::endl;
	}


	/// Using igl::ray_mesh_intersect
	//for (int i = 0; i < V.rows(); i++)
	//{
	//	Eigen::Vector3f v_pos = V.row(i).cast<float>();
	//	Eigen::Vector3f v_normal = N_v.row(i).cast<float>();
	//
	//	// Shoot a ray to positive direction
	//
	//	// lift the ray origin off the surface along its normal by offset
	//	Eigen::Vector3f ray_origin = v_pos + v_normal * offset;
	//	// ray direction is the slice direction
	//	Eigen::Vector3f ray_direction = slice_dir.cast<float>();
	//
	//	bool hit_positive = false;
	//	bool hit_negative = false;
	//
	//	igl::Hit hit_pos;
	//	igl::Hit hit_neg;
	//	if (igl::ray_mesh_intersect(ray_origin, ray_direction, V, F, hit_pos))
	//	{
	//		if (hit_pos.t < thickness)
	//			hit_positive = true;
	//	}
	//
	//	// Shoot a ray to negative direction
	//	ray_direction *= -1.0;
	//	if (igl::ray_mesh_intersect(ray_origin, ray_direction, V, F, hit_neg))
	//	{
	//		if (hit_neg.t < thickness)
	//			hit_negative = true;
	//	}
	//
	//	if (hit_positive && hit_negative)  // this point is not accessible from both directions
	//		V_accessibility[i] = NEITHER;
	//	else if (hit_positive)  // this point is accessible from negative direction
	//		V_accessibility[i] = NEGATIVE;
	//	else if (hit_negative)  // this point is accessible from positive direction
	//		V_accessibility[i] = POSITIVE;
	//	else // both direction can be reachable
	//		V_accessibility[i] = BOTH;
	//
	//	//std::cout << i << " : " << accessible_str[V_accessibility[i]] << std::endl;
	//}
}



/// =============================================================
/// Occlusion Test based on vertex accessibility
///		- If all 3 vertices of a face are occluded
///       then this face is blocked
int occlusion_F_by_V(
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & V_accessibility,
	std::vector<ACCESSIBLE> & F_accessibility)
{
	int count = 0;

	for (int i = 0; i < F.rows(); i++)
	{
		if (V_accessibility[F(i, 0)] == NEITHER && V_accessibility[F(i, 1)] == NEITHER && V_accessibility[F(i, 2)] == NEITHER)
		{
			F_accessibility[i] = NEITHER;
			count++;
			//std::cout << "Including points that can not be seen from both direction!" << std::endl;
			//std::cout << "F: " << F(i, 0) << ", " << F(i, 1) << ", " << F(i, 2) << std::endl;
			//std::cout << "F: " << accessible_str[V_accessible[F(i, 0)]] << ", " << accessible_str[V_accessible[F(i, 1)]] << ", " << accessible_str[V_accessible[F(i, 2)]] << std::endl;
			//std::cout << std::endl;
		}
	}

	return count;
}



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
	std::vector<ACCESSIBLE> & F_accessibility)
{
	Eigen::VectorXd areas;
	igl::doublearea(V, F, areas);

	//srand(clock());
	double n_samples_decimal = 0.0;

	// Sample points on the face
	Eigen::MatrixXd ray_origins;
	Eigen::MatrixXd ray_normals;
	std::vector<Eigen::Vector3d> sample_points;

	std::vector<int> f_n_samples;
	f_n_samples.resize(F.rows(), 0);

	for (int i = 0; i < F.rows(); i++)
	{
		if (F_accessibility[i] == EMPTY)
		{
			// For faces that nearly orthogonal to miling direction
			// can be access from both directions (positive & negative)
			//double cos_angle = N_f.row(i).dot(slice_dir);
			//if (cos_angle <= cos(M_PI / 2.0 - degree_epsilon) && cos_angle >= cos(M_PI / 2.0 + degree_epsilon))
			//{
			//	F_accessibility[i] = BOTH;
			//}
			//else
			//{
				if (areas[i] == 0)
				{
					f_n_samples.at(i) = 0;
				}
				else
				{
					n_samples_decimal += 0.5 * areas[i] * n_sample_per_area_unit;
					int n_sample_f = (int)n_samples_decimal;
					f_n_samples.at(i) = n_sample_f + 1;

					Eigen::Vector3d v0 = V.row(F(i, 0));
					Eigen::Vector3d v1 = V.row(F(i, 1));
					Eigen::Vector3d v2 = V.row(F(i, 2));

					Eigen::Vector3d e1 = v1 - v0;
					Eigen::Vector3d e2 = v2 - v0;

					// Ensure at least one point is sampled for that face
					Eigen::Vector3d centroid;
					get_tri_centroid(i, V, F, centroid);
					sample_points.push_back(centroid);

					for (int j = 1; j < n_sample_f + 1; j++)
					{
						double rnd1 = (double)rand() / (double)RAND_MAX;
						double rnd2 = (double)rand() / (double)RAND_MAX;

						if (rnd1 + rnd2 > 1.0)
						{
							rnd1 = 1.0 - rnd1;
							rnd2 = 1.0 - rnd2;
						}

						Eigen::Vector3d new_v = (v0 + (rnd1 * e1 + rnd2 * e2));

						sample_points.push_back(new_v);
					}
					//std::cout << "face id: " << i << std::endl;
					//std::cout << "# face samples: " << n_sample_f << std::endl;

					n_samples_decimal -= (double)n_sample_f;
				}
			//}
		}
	}

	int idx_offset = 0;
	ray_origins.resize(sample_points.size(), 3);
	ray_normals.resize(sample_points.size(), 3);
	for (int i = 0; i < f_n_samples.size(); i++)
	{
		int n_sample = f_n_samples.at(i);
		for (int j = 0; j < n_sample; j++)
		{
			ray_origins.row(idx_offset + j) = sample_points.at(idx_offset + j);
			ray_normals.row(idx_offset + j) = N_f.row(i);
		}
		idx_offset += n_sample;
	}

	// Intersection test for those points
	std::vector<int> R;
	ray_intersect_mesh_embree(ray_origins, ray_normals, slice_dir, V, F, N_f, offset, thickness, R);

	idx_offset = 0;
	for (int i = 0; i < F.rows(); i++)
	{
		int n_sample = f_n_samples.at(i);
		if (n_sample > 0)
		{
			bool hit_pos = false, hit_neg = false;
			for (int j = 0; j < n_sample; j++)
			{
				if (R.at(idx_offset + j) == 2)  // this point is not accessible from both directions
				{
					hit_pos = true;
					hit_neg = true;
				}
				else if (R.at(idx_offset + j) == 0)  // this point is accessible from negative direction
					hit_pos = true;
				else if (R.at(idx_offset + j) == 1)  // this point is accessible from positive direction
					hit_neg = true;
			}

			if (hit_pos && hit_neg)
				F_accessibility[i] = NEITHER;
			else if (hit_pos)
				F_accessibility[i] = NEGATIVE;
			else if (hit_neg)
				F_accessibility[i] = POSITIVE;
			else // both direction can be reachable
				F_accessibility[i] = BOTH;

			//std::cout << i << " : " << accessible_str[F_accessibility[i]] << std::endl;

			idx_offset += n_sample;
		}
	}
}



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
	std::vector<ACCESSIBLE> & F_accessibility)
{
	F_accessibility.clear();
	F_accessibility.resize(F.rows(), EMPTY);

	Eigen::MatrixXd N_faces;
	igl::per_face_normals_stable(V, F, N_faces);

	Eigen::VectorXd areas;
	igl::doublearea(V, F, areas);

	Eigen::MatrixXd N_vertices;
	//igl::per_vertex_normals(V, F, igl::PerVertexNormalsWeightingType::PER_VERTEX_NORMALS_WEIGHTING_TYPE_AREA, N_vertices);
	compute_vertex_normal(V, F, areas, N_faces, N_vertices);


	/// ================================================
	/// Occlusion test by projecting faces to 2D 
	/// and do polygon intersection test

	//std::cout << "\tOcclusion test for vertices....." << std::endl;
	std::vector<ACCESSIBLE> V_accessibility;
	occlusion_test_V(slice_dir, V, F, N_vertices, offset, thickness, V_accessibility);
	//std::cout << std::endl;

	// Step 1: occlusion test by V accessibility
	//std::cout << "\tOcclusion test for faces by vertex accessibility......" << std::endl;
	int count = occlusion_F_by_V(F, V_accessibility, F_accessibility);
	//std::cout << "\tDetermine face accessibility: " << count << std::endl;
	//std::cout << std::endl;

	// Step 2: for those that aren't sure, test by projecting and intersection test.
	//std::cout << "Occlusion test by projection intersection......" << std::endl;
	//occlusion_test_F_projection_by_dir(slice_dir, V, F, N_faces, degree_epsilon, area_epsilon, F_accessibility);

	//std::cout << "\tOcclusion test for faces by face accessibility......" << std::endl;
	occlusion_test_F(slice_dir, V, F, N_faces, n_samples_per_area_unit, degree_epsilon, offset, thickness, F_accessibility);
	//std::cout << std::endl;
}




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
	Eigen::MatrixXd & hit_pos_distances,
	Eigen::MatrixXd & hit_neg_distances)
{
	Eigen::MatrixXd N_faces;
	igl::per_face_normals(V_model, F_model, N_faces);

	Eigen::MatrixXd N_vertices;
	compute_vertex_normal(V_model, F_model, F_areas, N_faces, N_vertices);

	F_accessibility.resize(F_model.rows(), slice_dirs.size());
	hit_pos_distances.resize(F_model.rows(), slice_dirs.size());
	hit_neg_distances.resize(F_model.rows(), slice_dirs.size());
	for (int i = 0; i < F_model.rows(); i++)
	{
		for (int j = 0; j < slice_dirs.size(); j++)
		{
			F_accessibility(i, j) = -1;
			hit_pos_distances(i, j) = 0.0;
			hit_neg_distances(i, j) = 0.0;
		}
	}

	//// Vertex accessibility
	//Eigen::MatrixXi V_accessibility;
	//V_accessibility.resize(V_model.rows(), slice_dirs.size());
	//
	//std::vector<std::vector<int>> R_v;
	//std::vector<std::vector<double>> hit_dis_v_pos;
	//std::vector<std::vector<double>> hit_dis_v_neg;
	//ray_intersect_mesh_multi_dir_embree(V_model, N_vertices, slice_dirs, V_model, F_model, N_faces, offset, thickness, R_v, hit_dis_v_pos, hit_dis_v_neg);
	//
	//for (int f = 0; f < F_model.rows(); f++)
	//{
	//	for (int d = 0; d < slice_dirs.size(); d++)
	//	{
	//		if (R_v.at(F_model(f, 0)).at(d) == 2 && R_v.at(F_model(f, 1)).at(d) == 2 && R_v.at(F_model(f, 2)).at(d) == 2)
	//		{
	//			// Blocked
	//			F_accessibility(f, d) = 2;
	//		}
	//		//else
	//		//{
	//		//	double cos_angle = N_faces.row(f).dot(slice_dirs.at(d));
	//		//	if (cos_angle <= cos(M_PI / 2.0 - degree_epsilon) && cos_angle >= cos(M_PI / 2.0 + degree_epsilon))
	//		//	{
	//		//		// Both side
	//		//		F_accessibility(f, d) = 3;
	//		//		//F_accessibility(f, d) = 0;
	//		//	}
	//		//}
	//	}
	//}


	double n_samples_decimal = 0.0;

	// Sample points on the face
	Eigen::MatrixXd ray_origins;
	Eigen::MatrixXd ray_normals;
	std::vector<Eigen::Vector3d> sample_points;

	std::vector<int> f_n_samples;
	f_n_samples.resize(F_model.rows(), 0);

	for (int i = 0; i < F_model.rows(); i++)
	{
		if (F_areas[i] == 0.0)
		{
			f_n_samples.at(i) = 0;
		}
		else
		{
			n_samples_decimal += 0.5 * F_areas[i] * n_samples_per_area_unit;
			int n_sample_f = (int)n_samples_decimal;
			f_n_samples.at(i) = n_sample_f + 1;

			Eigen::Vector3d v0 = V_model.row(F_model(i, 0));
			Eigen::Vector3d v1 = V_model.row(F_model(i, 1));
			Eigen::Vector3d v2 = V_model.row(F_model(i, 2));

			//sample_points.push_back(v0);
			//sample_points.push_back(v1);
			//sample_points.push_back(v2);

			Eigen::Vector3d e1 = v1 - v0;
			Eigen::Vector3d e2 = v2 - v0;

			// Ensure at least one point is sampled for that face
			Eigen::Vector3d centroid;
			get_tri_centroid(i, V_model, F_model, centroid);
			sample_points.push_back(centroid);

			for (int j = 1; j < n_sample_f + 1; j++)
			{
				double rnd1 = (double)rand() / (double)RAND_MAX;
				double rnd2 = (double)rand() / (double)RAND_MAX;
			
				if (rnd1 + rnd2 > 1.0)
				{
					rnd1 = 1.0 - rnd1;
					rnd2 = 1.0 - rnd2;
				}
			
				Eigen::Vector3d new_v = (v0 + (rnd1 * e1 + rnd2 * e2));
			
				sample_points.push_back(new_v);
			}

			n_samples_decimal -= (double)n_sample_f;
		}
	}

	int idx_offset = 0;
	ray_origins.resize(sample_points.size(), 3);
	ray_normals.resize(sample_points.size(), 3);
	for (int i = 0; i < f_n_samples.size(); i++)
	{
		int n_sample = f_n_samples.at(i);
		for (int j = 0; j < n_sample; j++)
		{
			ray_origins.row(idx_offset + j) = sample_points.at(idx_offset + j);
			ray_normals.row(idx_offset + j) = N_faces.row(i);
		}
		idx_offset += n_sample;
	}

	// Intersection test for those points
	std::vector<std::vector<int>> R;
	std::vector<std::vector<double>> hit_dis_pos;
	std::vector<std::vector<double>> hit_dis_neg;
	ray_intersect_mesh_multi_dir_embree(ray_origins, ray_normals, slice_dirs, V_model, F_model, N_faces, offset, thickness, R, hit_dis_pos, hit_dis_neg);
	//printf("Test %d rays for %d directions\n", ray_origins.rows(), slice_dirs.size());

	idx_offset = 0;
	for (int i = 0; i < F_model.rows(); i++)
	{
		int n_sample = f_n_samples.at(i);
		if (n_sample > 0)
		{
			for (int d = 0; d < slice_dirs.size(); d++)
			{
				bool hit_pos = false, hit_neg = false;
				double hit_pos_dis = 0.0, hit_neg_dis = 0.0;
				for (int j = 0; j < n_sample; j++)
				{
					if (R.at(idx_offset + j).at(d) == 2)  // this point is not accessible from both directions
					{
						hit_pos = true;
						hit_neg = true;
					}
					else if (R.at(idx_offset + j).at(d) == 0)  // this point is accessible from negative direction
						hit_pos = true;
					else if (R.at(idx_offset + j).at(d) == 1)  // this point is accessible from positive direction
						hit_neg = true;

					hit_pos_dis += hit_dis_pos.at(idx_offset + j).at(d);
					hit_neg_dis += hit_dis_neg.at(idx_offset + j).at(d);
				}

				hit_pos_dis /= n_sample;
				hit_neg_dis /= n_sample;

				hit_pos_distances(i, d) = hit_pos_dis;
				hit_neg_distances(i, d) = hit_neg_dis;
				

				if (F_accessibility(i, d) == -1)
				{
					if (hit_pos && hit_neg)
						F_accessibility(i, d) = 2;
					else if (hit_pos)
						F_accessibility(i, d) = 1;
					else if (hit_neg)
						F_accessibility(i, d) = 0;
					else // both direction can be reachable
						F_accessibility(i, d) = 3;
				}
			}

			idx_offset += n_sample;
		}
	}


	// Solve the island
	// triangle-trianlge adjacency list
	//    - i-th row contains 3 trianlges that adjacent to that triangle
	Eigen::MatrixXi TTA;
	Eigen::MatrixXi TTiA;
	igl::triangle_triangle_adjacency(F_model, TTA, TTiA);

	for (int d = 0; d < slice_dirs.size(); d++)
	{
		Eigen::VectorXi accessibility = F_accessibility.col(d);
		for (int f = 0; f < TTA.rows(); f++)
		{
			int num_non_accessible_neighbors = 0;
			if (accessibility(f) != 2)
			{
				for (int i = 0; i < 3; i++)
				{
					int neigh_f = TTA(f, i);
					if (accessibility(neigh_f) == 2)
					{
						num_non_accessible_neighbors++;
					}
				}
				if (num_non_accessible_neighbors >= 2)
					F_accessibility(f, d) = 2;
			}
		}
	}
}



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
//	std::vector<ACCESSIBLE> & F_accessible)
//{
//	// Project face
//	for (int i = 0; i < F.rows(); i++)
//	{
//		// If the face is not blocked
//		if (F_accessible[i] == EMPTY)
//		{
//			double cos_angle = N_f.row(i).dot(slice_dir);
//
//			// don't project nearly orthogonal faces
//			if (cos_angle > cos(M_PI / 2.0 - degree_epsilon) || cos_angle < -cos(M_PI / 2.0 + degree_epsilon))
//			{
//				// Create polygon
//				Eigen::Vector3d v1 = V.row(F(i, 0));
//				Eigen::Vector3d v2 = V.row(F(i, 1));
//				Eigen::Vector3d v3 = V.row(F(i, 2));
//
//				// First project to the plane with slice_dir as normal
//				Eigen::Vector3d projected_v1, projected_v2, projected_v3;
//				project_point_along_dir(slice_dir, v1, projected_v1);
//				project_point_along_dir(slice_dir, v2, projected_v2);
//				project_point_along_dir(slice_dir, v3, projected_v3);
//
//				// Rotate the plane to along with z-axis
//				Eigen::Matrix3d rotation;
//				rotate_plane_m(slice_dir, rotation);
//				projected_v1 = rotation * projected_v1;
//				projected_v2 = rotation * projected_v2;
//				projected_v3 = rotation * projected_v3;
//
//				BPoint p1(projected_v1.x(), projected_v1.y());
//				BPoint p2(projected_v2.x(), projected_v2.y());
//				BPoint p3(projected_v3.x(), projected_v3.y());
//
//				BPolygon poly;
//				boost::geometry::append(poly, p1);
//				boost::geometry::append(poly, p2);
//				boost::geometry::append(poly, p3);
//
//				boost::geometry::correct(poly);
//
//				//std::string reason;
//				//bool ok = boost::geometry::is_valid(poly, reason);
//				//std::cout << "Polygon " << (ok ? "valid" : "invalid") << " (" << reason << ")\n";
//				//double area = boost::geometry::area(poly);
//				//std::cout << area << std::endl;
//
//				if (cos_angle > 0.0)
//				{
//					// align with positive direction
//					polygons_pos.push_back(poly);
//					polygons_idx_pos.push_back(i);
//				}
//				else if (cos_angle < 0.0)
//				{
//					// align with negative direction
//					polygons_neg.push_back(poly);
//					polygons_idx_neg.push_back(i);
//				}
//			}
//		}
//	}
//}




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
//	std::vector<ACCESSIBLE> &F_accessibility)
//{
//	for (int i = 0; i < polygons.size(); i++)
//	{
//		int idx1 = polygons_idx[i];
//
//		// The polygon itself is not blocked by others
//		if (F_accessibility[idx1] == EMPTY)
//		{
//			for (int j = 0; j < polygons.size(); j++)
//			{
//				if (i != j)
//				{
//					int idx2 = polygons_idx[j];
//					if (F_accessibility[idx2] == EMPTY)
//					{
//						if (boost::geometry::intersects(polygons[i], polygons[j]))
//						{
//							std::deque<BPolygon> output;
//							boost::geometry::intersection(polygons[i], polygons[j], output);
//
//							if (output.size() > 0)
//							{
//								bool if_above_epsilon;
//
//								int k = 0;
//								BOOST_FOREACH(BPolygon const& p, output)
//								{
//									if (boost::geometry::area(p) > area_epsilon)
//									{
//										if_above_epsilon = true;
//										std::cout << idx1 << ", " << idx2 << " has intersection!" << std::endl;
//										//std::cout << "area(" << i << "): " << boost::geometry::area(polygons[i]) << std::endl;
//										//std::cout << "area(" << j << "): " << boost::geometry::area(polygons[j]) << std::endl;
//										//std::cout << k++ << ": " << boost::geometry::area(p) << std::endl;
//									}
//								}
//
//								if (if_above_epsilon)
//								{
//									// determine which triangle (in 3d) is closer to the bounding box face
//									int closer_idx = triangle_order(dir, slice_dir, idx1, idx2, V, F);
//									if (closer_idx == idx1)
//									{
//										F_accessibility[idx2] = NEITHER;
//									}
//									else if (closer_idx == idx2)
//									{
//										F_accessibility[idx1] = NEITHER;
//										break;
//									}
//									else
//									{
//										F_accessibility[idx1] = NEITHER;
//										F_accessibility[idx2] = NEITHER;
//										break;
//									}
//								}
//							}
//						}
//					}
//				}
//			}
//
//			if (F_accessibility[idx1] == EMPTY)
//				F_accessibility[idx1] = dir;
//		}
//	}
//}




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
//	std::vector<ACCESSIBLE> & F_accessibility)
//{
//	// faces that nearly orthogonal to miling direction
//	for (int i = 0; i < F.rows(); i++)
//	{
//		double cos_angle = N_f.row(i).dot(slice_dir);
//		if (F_accessibility[i] == EMPTY)
//		{
//			//if (cos_angle >= 0.0 && cos_angle <= cos(M_PI / 2.0 - degree_epsilon))
//			//{
//			//	F_accessibility[i] = POSITIVE;
//			//	std::cout << "Positive: " << i << std::endl;
//			//}
//			//if (cos_angle < 0.0 && cos_angle >= cos(M_PI / 2.0 + degree_epsilon))
//			//{
//			//	F_accessibility[i] = NEGATIVE;
//			//	std::cout << "Negative: " << i << std::endl;
//			//}
//
//			if (cos_angle <= cos(M_PI / 2.0 - degree_epsilon) && cos_angle >= cos(M_PI / 2.0 + degree_epsilon))
//			{
//				F_accessibility[i] = BOTH;
//			}
//		}
//	}
//
//	std::vector<BPolygon> polygons_pos;
//	std::vector<int> polygons_idx_pos;
//
//	std::vector<BPolygon> polygons_neg;
//	std::vector<int> polygons_idx_neg;
//
//	std::cout << "Project faces ......" << std::endl;
//	project_faces(slice_dir, V, F, N_f, degree_epsilon, polygons_pos, polygons_idx_pos, polygons_neg, polygons_idx_neg, F_accessibility);
//	std::cout << "Finish projecting faces!" << std::endl;
//	std::cout << std::endl;
//
//	intersection_test(POSITIVE, slice_dir, polygons_pos, polygons_idx_pos, V, F, area_epsilon, F_accessibility);
//	intersection_test(NEGATIVE, slice_dir, polygons_neg, polygons_idx_neg, V, F, area_epsilon, F_accessibility);
//}




/// =============================================================
/// Determine the order of triangles by centroid
//int triangle_order(
//	ACCESSIBLE dir,
//	Eigen::Vector3d & slice_dir,
//	int idx1,
//	int idx2,
//	Eigen::MatrixXd &V,
//	Eigen::MatrixXi &F)
//{
//	Eigen::Vector3d centroid1, centroid2;
//	get_tri_centroid(idx1, V, F, centroid1);
//	get_tri_centroid(idx2, V, F, centroid2);
//
//	double dist1 = centroid1.dot(slice_dir);
//	double dist2 = centroid2.dot(slice_dir);
//
//	if (dir == POSITIVE)
//	{
//		if (dist1 > dist2)
//			return idx1;
//		else if (dist1 < dist2)
//			return idx2;
//		else
//		{
//			std::cout << "Those 2 triangles intersect with each other in 3D!" << std::endl;
//			return -1;
//		}
//	}
//
//	if (dir == NEGATIVE)
//	{
//		if (dist1 > dist2)
//			return idx2;
//		else if (dist1 < dist2)
//			return idx1;
//		else
//		{
//			std::cout << "Those 2 triangles intersect with each other in 3D!" << std::endl;
//			return -1;
//		}
//	}
//
//	return -1;
//}
