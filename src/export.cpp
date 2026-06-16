#include "export.h"


/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
/// along with obj file with Fusion setup (rotate the slice 
/// so that the flat intersection surfaces are slong with z
/// axis)
void export_to_OBJ(
	std::string & basedir,
	std::string & modelname,
	AXIS slice_axis,
	std::string & direction_str,
	int slice_count,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility,
	bool export2Fusion)
{
	FILE *mtu_file, *slice_file, *slice_fusion_file;
	std::string mtu_name, mtu_file_name, file_name, fusion_file_name;

	mtu_name = modelname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + "_" + direction_str;

	if (export2Fusion)
		fusion_file_name = basedir + "/" + modelname + "_" + direction_str;

	if (slice_count >= 0)
	{
		file_name = file_name + "_slice" + std::to_string(slice_count) + ".obj";
		if (export2Fusion)
			fusion_file_name = fusion_file_name + "_slice" + std::to_string(slice_count) + "_fusionSetup.obj";
	}
	else
	{
		file_name = file_name + ".obj";
	}
	std::cout << "Save slice to " << file_name << std::endl;
	std::cout << std::endl;

	// Rotate the model to make sure the flatbase aligns with z-axis - simulation ready
	Eigen::MatrixXd V_aligned;
	Eigen::MatrixXd rotation;
	switch (slice_axis)
	{
	case 0:
		rotation = (Eigen::MatrixXd(3, 3) << cos(M_PI / 2.0), 0, sin(M_PI / 2.0), 0, 1, 0, -sin(M_PI / 2.0), 0, cos(M_PI / 2.0)).finished();
		break;
	case 1:
		rotation = (Eigen::MatrixXd(3, 3) << 1, 0, 0, 0, cos(M_PI / 2.0), -sin(M_PI / 2.0), 0, sin(M_PI / 2.0), cos(M_PI / 2.0)).finished();
		break;
	case 2:
		rotation = (Eigen::MatrixXd(3, 3) << 1, 0, 0, 0, 1, 0, 0, 0, 1).finished();
	default:
		break;
	}
	V_aligned = V * rotation;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	slice_file = fopen(file_name.c_str(), "w");
	if (export2Fusion)
		slice_fusion_file = fopen(fusion_file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && slice_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(slice_file, "mtllib %s\n", mtu_name.c_str());

		if (accessibility.size() == V.rows())
			color_point = true;
		if (accessibility.size() == F.rows())
			color_face = true;

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			if (color_point)
				fprintf(slice_file, "%s", color_map[accessibility[i]]);
			fprintf(slice_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

			if (export2Fusion)
				fprintf(slice_fusion_file, "v %f %f %f\n", V_aligned(i, 0), V_aligned(i, 1), V_aligned(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			if (color_face)
				fprintf(slice_file, "%s", color_map[accessibility[i]]);
			fprintf(slice_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);

			if (export2Fusion)
				fprintf(slice_fusion_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(slice_file);
		if (export2Fusion)
			fclose(slice_fusion_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
void simple_export_to_OBJ(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility)
{
	FILE *mtu_file, *slice_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = mtuname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + ".obj";
	//std::cout << "  Save slice to " << file_name << std::endl;
	//std::cout << std::endl;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	slice_file = fopen(file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && slice_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(slice_file, "mtllib %s\n", mtu_name.c_str());

		if (accessibility.size() == V.rows())
			color_point = true;
		if (accessibility.size() == F.rows())
			color_face = true;

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			if (color_point)
				fprintf(slice_file, "%s", color_map[accessibility[i]]);
			fprintf(slice_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			if (color_face)
				fprintf(slice_file, "%s", color_map[accessibility[i]]);
			fprintf(slice_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(slice_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
/// and intersection faces
void simple_export_wit_intersection_to_OBJ(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<ACCESSIBLE> & accessibility,
	std::vector<bool> & is_intersection_face)
{
	FILE *mtu_file, *slice_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = mtuname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + ".obj";
	//std::cout << "  Save slice to " << file_name << std::endl;
	//std::cout << std::endl;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	slice_file = fopen(file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && slice_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(slice_file, "mtllib %s\n", mtu_name.c_str());

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(slice_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			if (is_intersection_face.at(i))
				fprintf(slice_file, "%s", color_map[4]);
			else
				fprintf(slice_file, "%s", color_map[accessibility[i]]);
			fprintf(slice_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(slice_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void simple_export_wit_intersection_to_OBJ2(
	std::string & basedir,
	std::string & mtuname,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility,
	std::vector<bool> & is_intersection_face)
{
	FILE *mtu_file, *slice_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = mtuname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + ".obj";
	//std::cout << "  Save slice to " << file_name << std::endl;
	//std::cout << std::endl;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	slice_file = fopen(file_name.c_str(), "w");

	if (mtu_file && slice_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(slice_file, "mtllib %s\n", mtu_name.c_str());

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(slice_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			int color_idx = accessibility(i);
			if (color_idx == -1|| is_intersection_face.at(i))
				color_idx = 4;
			
			fprintf(slice_file, "%s", color_map[color_idx]);
			fprintf(slice_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(slice_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



/// =========================================================
/// Export mesh with colors (from occlusion test) to obj file
void simple_export_to_OBJ2(
	int dir_idx,
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility)
{
	FILE *mtu_file, *model_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = modelname + "_model.mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname + "_" + std::to_string(dir_idx) + ".obj";
	//std::cout << "  Save model to " << file_name << std::endl;
	//std::cout << std::endl;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	model_file = fopen(file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && model_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(model_file, "mtllib %s\n", mtu_name.c_str());

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			fprintf(model_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			int color_idx = accessibility(i);
			if (color_idx == -1)
				color_idx = 4;
			fprintf(model_file, "%s", color_map[color_idx]);
			fprintf(model_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



/// =========================================================
/// Export mesh with labels (from graph-cut) to obj file
void simple_export_to_OBJ_GC(
	std::vector<int> & unique_labels,
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<Eigen::Vector3d> & slice_dirs,
	std::vector<int> & labels)
{
	FILE *mtu_file, *model_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = modelname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + modelname +".obj";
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

			//Eigen::Vector3d directions = slice_dirs.at(unique_labels.at(i));
			//fprintf(mtu_file, "# directions: %f %f %f\n", directions.x(), directions.y(), directions.z());
		}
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
			std::string mtl = "usemtl " + std::to_string(labels.at(i)) + "\n";
			fprintf(model_file, "%s", mtl);
			fprintf(model_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




/// =========================================================
/// Export point cloud of the closest distance
///		- color them red if beyond the error
void export_points(
	std::string & basedir,
	std::string & modelname,
	std::string & direction_str,
	Eigen::MatrixXd & P1,
	Eigen::MatrixXd & P2,
	Eigen::VectorXd & square_distance,
	double error)
{
	FILE *points_file1;
	FILE *points_file2;
	std::string points_file_name1 = basedir + "/" + modelname + "_" + direction_str + "_points_sample.obj";
	std::string points_file_name2 = basedir + "/" + modelname + "_" + direction_str + "_points_closest.obj";

	points_file1 = fopen(points_file_name1.c_str(), "w");
	points_file2 = fopen(points_file_name2.c_str(), "w");

	if (points_file1 && points_file2)
	{
		std::cout << "Export sample points to: " << points_file_name1 << std::endl;
		std::cout << "Export closest points to: " << points_file_name2 << std::endl;
		std::cout << std::endl;

		// Write Points
		for (int i = 0; i < square_distance.size(); i++)
		{
			double distance = sqrt(square_distance[i]);
			if (distance < error)
			{
				fprintf(points_file1, "v %lf %lf %lf %f %f %f\n", P1(i, 0), P1(i, 1), P1(i, 2), 0.0f, 1.0f, 1.0f);
				fprintf(points_file2, "v %lf %lf %lf %f %f %f\n", P2(i, 0), P2(i, 1), P2(i, 2), 0.0f, 1.0f, 1.0f);
			}
			else
			{
				fprintf(points_file1, "v %lf %lf %lf %f %f %f\n", P1(i, 0), P1(i, 1), P1(i, 2), 1.0f, 0.0f, 0.0f);
				fprintf(points_file2, "v %lf %lf %lf %f %f %f\n", P2(i, 0), P2(i, 1), P2(i, 2), 1.0f, 0.0f, 0.0f);

				// Add more points in between for better visualization
				double step = 0.2;
				int n_points_between = floor(1 / step);
				for (int k = 1; k < n_points_between; k++)
				{
					double ratio = k * step;
					Eigen::Vector3d p = ratio * P1.row(i) + (1 - ratio) * P2.row(i);
					fprintf(points_file1, "v %lf %lf %lf %f %f %f\n", p.x(), p.y(), p.z(), 1.0f, 0.0f, 0.0f);
				}
			}
		}

		fclose(points_file1);
		fclose(points_file2);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void export_points2(
	std::string & outname,
	std::vector<int> & points,	
	Eigen::MatrixXd & V)
{
	FILE *points_file;

	points_file = fopen(outname.c_str(), "w");

	if (points_file)
	{
		// Write Points
		for (int i = 0; i < points.size(); i++)
		{
			int v_id = points.at(i);
			fprintf(points_file, "v %lf %lf %lf\n", V(v_id, 0), V(v_id, 1), V(v_id, 2));
		}

		fclose(points_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void simple_export_to_OBJ_point_color(
	std::string & outname,
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F, 
	std::unordered_set<int>& total_visited_vs)
{
	FILE *out_file;
	
	out_file = fopen(outname.c_str(), "w");

	if (out_file)
	{
		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			if (total_visited_vs.find(i) != total_visited_vs.end())
				fprintf(out_file, "v %f %f %f 1.0 1.0 0.0\n", V(i, 0), V(i, 1), V(i, 2));
			else
				fprintf(out_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			fprintf(out_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(out_file);
	}
	else
		std::cout << "ERROR while saving OBJ dump files" << std::endl;
}




/// =========================================================
/// Export meshes with face label
///		- color interface triangle yellow
void export_with_colored_tri(
	std::string & outname, 
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F, 
	std::vector<int> & colored_triangles)
{
	FILE *file, *mtu_file;

	//std::cout << outname << std::endl;
	//std::cout << mtuname << std::endl;
	//std::cout << mtufile << std::endl;
	
	file = fopen(outname.c_str(), "w");
	mtu_file = fopen(mtufile.c_str(), "w");

	if (file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(file, "mtllib %s\n", mtuname.c_str());

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			if (std::find(colored_triangles.begin(), colored_triangles.end(), i) != colored_triangles.end())
				fprintf(file, "%s", "usemtl yellow\n");
			else
				fprintf(file, "%s", "usemtl gray\n");
				
			fprintf(file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}





/// =========================================================
/// Export meshes with face label
///		- color interface triangle yellow
void export_with_colored_tri2(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & colored_triangles)
{
	FILE *file, *mtu_file;

	file = fopen(outname.c_str(), "w");
	mtu_file = fopen(mtufile.c_str(), "w");

	if (file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(file, "mtllib %s\n", mtuname.c_str());

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			if (colored_triangles.at(i))
				fprintf(file, "%s", "usemtl yellow\n");
			else
				fprintf(file, "%s", "usemtl gray\n");

			fprintf(file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}





/// =========================================================
/// Export line segment
void export_line(
	std::string & outname, 
	Eigen::MatrixXd & points,
	Eigen::MatrixXi & edges)
{
	FILE *file;
	file = fopen(outname.c_str(), "w");

	if (file)
	{
		// Write V
		for (int i = 0; i < points.rows(); i++)
		{
			Eigen::Vector3d color;
			if (i % 2 == 0)
				color << 0.7, 0.7, 0.2;
			else
				color << 0.2, 0.2, 0.7;

			if (points.cols() == 2)
				fprintf(file, "v %f %f %f %f %f %f\n", points(i, 0), points(i, 1), 0.0, color.x(), color.y(), color.z());
			else if (points.cols() == 3)
				fprintf(file, "v %f %f %f %f %f %f\n", points(i, 0), points(i, 1), points(i, 2), color.x(), color.y(), color.z());
		}

		// Write L
		for (int i = 0; i < edges.rows(); i++)
		{
			fprintf(file, "l %d %d\n", edges(i, 0) + 1, edges(i, 1) + 1);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}





/// Export line segment
void export_line2(
	std::string & outname,
	std::vector<int> & points,
	Eigen::MatrixXd & V)
{
	FILE *file;
	file = fopen(outname.c_str(), "w");

	if (file)
	{
		// Write V
		for (int i = 0; i < points.size(); i++)
		{
			int v_id = points.at(i);
			fprintf(file, "v %f %f %f %f %f %f\n", V(v_id, 0), V(v_id, 1), V(v_id, 2));
		}

		// Write L
		for (int i = 0; i < points.size(); i++)
		{
			if (i == points.size() - 1)
				fprintf(file, "l %d %d\n", points.size(), 1);
			else
				fprintf(file, "l %d %d\n", i + 1, i + 2);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void export_line3(
	std::string & outname,
	std::vector<Eigen::Vector3d> & points)
{
	FILE *file;
	file = fopen(outname.c_str(), "w");

	if (file)
	{
		// Write V
		for (int i = 0; i < points.size(); i++)
		{
			Eigen::Vector3d a_point = points.at(i);
			fprintf(file, "v %f %f %f %f %f %f\n", a_point.x(), a_point.y(), a_point.z());
		}

		// Write L
		for (int i = 0; i < points.size(); i++)
		{
			if (i == points.size() - 1)
				fprintf(file, "l %d %d\n", points.size(), 1);
			else
				fprintf(file, "l %d %d\n", i + 1, i + 2);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void export_edges(
	std::string & outname,
	std::vector<Eigen::VectorXi> & edges,
	Eigen::MatrixXd & V)
{
	FILE *file;
	file = fopen(outname.c_str(), "w");

	if (file)
	{
		int count = 1;
		// Write V
		for (int e = 0; e < edges.size(); e++)
		{
			Eigen::VectorXi a_edge = edges.at(e);
			Eigen::Vector3d v0 = V.row(a_edge(0));
			Eigen::Vector3d v1 = V.row(a_edge(1));

			fprintf(file, "v %f %f %f\n", v0(0), v0(1), v0(2));
			fprintf(file, "v %f %f %f\n", v1(0), v1(1), v1(2));
			fprintf(file, "l %d %d\n", count, count + 1);

			count += 2;
		}
		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void export_directions(
	std::string & outname,
	Eigen::Vector3d & dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::VectorXi & accessibility)
{
	FILE *file;
	file = fopen(outname.c_str(), "w");

	if (file)
	{
		int count = 1;
		for (int f = 0; f < F.rows(); f++)
		{
			int access = accessibility(f);
			if (access == 0 || access == 1)
			{
				Eigen::Vector3d v1;
				get_tri_centroid(f, V, F, v1);
				Eigen::Vector3d v2;

				//if (access == 0)
					v2 = v1 + 3 * dir;
				//else if (access == 1)
				//	v2 = v1 - 3 * dir;

				fprintf(file, "v %f %f %f\n", v1.x(), v1.y(), v1.z());
				fprintf(file, "v %f %f %f\n", v2.x(), v2.y(), v2.z());
				fprintf(file, "l %d %d\n", count, count + 1);

				count += 2;
			}
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




void export_ranked_dirs(
	std::string & outname, 
	std::string & mtuname, 
	Eigen::MatrixXd & V, 
	Eigen::MatrixXi & F, 
	Eigen::VectorXi & accessibility)
{
	FILE *mtu_file, *model_file;

	mtu_file = fopen(mtuname.c_str(), "w");
	model_file = fopen(outname.c_str(), "w");

	if (mtu_file && model_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(model_file, "mtllib %s\n", mtuname.c_str());

		char const * const color_map[5] =
		{
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl red\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
		{
			fprintf(model_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));
		}

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			int access = accessibility(i);
			fprintf(model_file, "%s", color_map[access]);
			fprintf(model_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(model_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}




/// =========================================================
/// Export several meshes
void export_several_meshes(
	std::string & outdir, 
	std::vector<Eigen::MatrixXd>& V_list, 
	std::vector<Eigen::MatrixXi>& F_list)
{
	FILE *file = fopen(outdir.c_str(), "w");

	if (file)
	{
		int v_count = 0;

		for (int m = 0; m < V_list.size(); m++)
		{
			Eigen::MatrixXd V = V_list.at(m);
			Eigen::MatrixXi F = F_list.at(m);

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



/// =========================================================
/// Export mesh colored with different accessibility
void export_with_different_accessibility(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufilename,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> is_cutting_face,
	std::vector<ACCESSIBLE> accessibility_one_voxel_size,
	std::vector<ACCESSIBLE> accessibility_half_voxel_size,
	std::vector<ACCESSIBLE> accessibility_quater_voxel_size)
{
	FILE *file, *mtu_file;
	file = fopen(outname.c_str(), "w");
	mtu_file = fopen(mtufilename.c_str(), "w");

	if (file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl orange\nKd 1.0 0.6 0.0\n");
		fprintf(mtu_file, "newmtl red\nKd 1.0 0.2 0.2\n");
		fprintf(mtu_file, "newmtl other\nKd %.2f %.2f %.2f\n", ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)));
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(file, "mtllib %s\n", mtuname.c_str());

		// Write V
		for (int n = 0; n < (int)V.rows(); n++)
			fprintf(file, "v %f %f %f\n", V(n, 0), V(n, 1), V(n, 2));

		// Write F
		for (int j = 0; j < (int)F.rows(); j++)
		{
			if (!is_cutting_face.at(j))
			{
				if (accessibility_one_voxel_size.at(j) == 2)
				{
					//fprintf(file, "%s", "usemtl red\n");
					fprintf(file, "%s", "usemtl other\n");
				}
				else if (accessibility_half_voxel_size.at(j) == 2)
				{
					//fprintf(file, "%s", "usemtl orange\n");
					fprintf(file, "%s", "usemtl other\n");
				}
				else if (accessibility_quater_voxel_size.at(j) == 2)
				{
					//fprintf(file, "%s", "usemtl yellow\n");
					fprintf(file, "%s", "usemtl other\n");
				}
				else
				{
					fprintf(file, "%s", "usemtl other\n");
				}
			}
			else
				fprintf(file, "%s", "usemtl gray\n");

			fprintf(file, "f %d %d %d\n", F(j, 0) + 1, F(j, 1) + 1, F(j, 2) + 1);
		}

		fclose(file);
	}
	else
		printf("\nERROR while saving OBJ + MTU dump files");
}



/// =========================================================
/// Export mesh with random surface color
void export_with_color(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufilename,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & is_cutting_face)
{
	FILE *file, *mtu_file;
	file = fopen(outname.c_str(), "w");
	mtu_file = fopen(mtufilename.c_str(), "w");

	if (file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl other\nKd %.2f %.2f %.2f\n", ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)), ((double)rand() / (RAND_MAX)));
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(file, "mtllib %s\n", mtuname.c_str());

		// Write V
		for (int n = 0; n < (int)V.rows(); n++)
			fprintf(file, "v %f %f %f\n", V(n, 0), V(n, 1), V(n, 2));

		// Write F
		for (int j = 0; j < (int)F.rows(); j++)
		{
			if (!is_cutting_face.at(j))
			{
				fprintf(file, "%s", "usemtl other\n");
			}
			else
				fprintf(file, "%s", "usemtl gray\n");

			fprintf(file, "f %d %d %d\n", F(j, 0) + 1, F(j, 1) + 1, F(j, 2) + 1);
		}

		fclose(file);
	}
	else
		printf("\nERROR while saving OBJ + MTU dump files");
}



void export_with_skinny(
	std::string & basedir,
	std::string & mtuname,
	std::string & outname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<int> & color)
{
	FILE *mtu_file, *slice_file;
	std::string mtu_name, mtu_file_name, file_name;

	mtu_name = mtuname + ".mtl";
	mtu_file_name = basedir + "/" + mtu_name;
	file_name = basedir + "/" + outname + ".obj";
	//std::cout << "  Save slice to " << file_name << std::endl;
	//std::cout << std::endl;

	mtu_file = fopen(mtu_file_name.c_str(), "w");
	slice_file = fopen(file_name.c_str(), "w");

	bool color_point = false;
	bool color_face = false;

	if (mtu_file && slice_file)
	{
		// Create MTU color map
		fprintf(mtu_file, "newmtl green\nKd 0.2 1.0 0.2\n");
		fprintf(mtu_file, "newmtl blue\nKd 0.2 0.2 1.0\n");
		fprintf(mtu_file, "newmtl yellow\nKd 1.0 1.0 0.0\n");
		fprintf(mtu_file, "newmtl white\nKd 1.0 1.0 1.0\n");
		fprintf(mtu_file, "newmtl gray\nKd 0.7 0.7 0.7\n");
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(slice_file, "mtllib %s\n", mtu_name.c_str());

		char const * const color_map[5] =
		{
			"usemtl white\n",
			"usemtl green\n",
			"usemtl blue\n",
			"usemtl yellow\n",
			"usemtl gray\n"
		};

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(slice_file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int i = 0; i < (int)F.rows(); i++)
		{
			fprintf(slice_file, "%s", color_map[color[i]]);
			fprintf(slice_file, "f %d %d %d\n", F(i, 0) + 1, F(i, 1) + 1, F(i, 2) + 1);
		}

		fclose(slice_file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void export_dir_accessibility(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int max_dir_count,
	std::vector<int> & f_num_non_accessible_dirs)
{
	FILE *mtu_file, *file;

	mtu_file = fopen(mtufile.c_str(), "w");
	file = fopen(outname.c_str(), "w");

	double start_r = 0.0;
	double start_g = 0.0;

	double target_r = 189.0;
	double target_g = 255.0;


	if (mtu_file && file)
	{
		int dir_scale = max_dir_count + 1;
		//double unit_color = 1.0 / dir_scale;
		//for (int i = 0; i <= dir_scale; i++)
		//	fprintf(mtu_file, "newmtl %d\nKd %f %f %f\n", i, (dir_scale - i) * unit_color, (dir_scale - i) * unit_color, (dir_scale - i) * unit_color);
		

		double step_r = (target_r - start_r) / dir_scale / 255.0;
		double step_g = (target_g - start_g) / dir_scale / 255.0;

		for (int i = 0; i <= dir_scale; i++)
			fprintf(mtu_file, "newmtl %d\nKd %f %f %f\n", i, i * step_r, i * step_g, 1.0);
		fclose(mtu_file);

		// Create OBJ mesh file
		fprintf(file, "mtllib %s\n", mtuname.c_str());

		// Write V
		for (int i = 0; i < (int)V.rows(); i++)
			fprintf(file, "v %f %f %f\n", V(i, 0), V(i, 1), V(i, 2));

		// Write F
		for (int f = 0; f < (int)F.rows(); f++)
		{
			fprintf(file, "usemtl %s\n", std::to_string(f_num_non_accessible_dirs.at(f)).c_str());
			fprintf(file, "f %d %d %d\n", F(f, 0) + 1, F(f, 1) + 1, F(f, 2) + 1);
		}

		fclose(file);
	}
	else
		std::cout << "ERROR while saving OBJ + MTU dump files" << std::endl;
}



void export_segmentation(
	std::string & outname,
	std::string & mtuname,
	std::string & mtufile,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F)
{

}