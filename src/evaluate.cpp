#include "evaluate.h"

/// =================================================
/// Random sampling more points on mesh V
void sampling(
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int n_samples,
	Eigen::MatrixXd & samples)
{
	Eigen::MatrixXi E;
	igl::edges(F, E);

	std::cout << "# vertices: " << V.rows() << std::endl;
	std::cout << "# edges: " << E.rows() << std::endl;
	std::cout << "# faces: " << F.rows() << std::endl;

	// Edge sampling
	Eigen::MatrixXd ES; // edge samples
	igl::sample_edges(V, E, 1, ES);
	std::cout << "# edge samples: " << ES.rows() << std::endl;

	// Face sampling
	Eigen::VectorXd areas;
	igl::doublearea(V, F, areas);
	double area = 0.0;
	for (int i = 0; i < areas.rows(); i++)
	{
		area += areas[i];
	}
	double n_samples_per_area_unit = n_samples / (0.5 * area);
	//std::cout << "total area: " << area << std::endl;
	//std::cout << "# samples per area unit: " << n_samples_per_area_unit << std::endl;

	//srand(clock());

	std::vector<Eigen::Vector3d> face_samples;
	double n_samples_decimal = 0.0;
	for (int i = 0; i < F.rows(); i++)
	{
		n_samples_decimal += 0.5 * areas[i] * n_samples_per_area_unit;
		int n_sample_f = (int)n_samples_decimal;

		Eigen::Vector3d v0 = V.row(F(i, 0));
		Eigen::Vector3d v1 = V.row(F(i, 1));
		Eigen::Vector3d v2 = V.row(F(i, 2));

		Eigen::Vector3d e1 = v1 - v0;
		Eigen::Vector3d e2 = v2 - v0;

		for (int j = 0; j < n_sample_f; j++)
		{
			double rnd1 = (double)rand() / (double)RAND_MAX;
			double rnd2 = (double)rand() / (double)RAND_MAX;

			if (rnd1 + rnd2 > 1.0)
			{
				rnd1 = 1.0 - rnd1;
				rnd2 = 1.0 - rnd2;
			}

			Eigen::Vector3d new_v = (v0 + (rnd1 * e1 + rnd2 * e2));
			face_samples.push_back(new_v);

			n_samples_decimal -= (double)n_sample_f;
		}
	}
	std::cout << "# face samples: " << face_samples.size() << std::endl;

	int total_n_samples = ES.rows() + face_samples.size();
	samples.resize(total_n_samples, 3);

	int idx = 0;
	for (int i = 0; i < ES.rows(); i++)
	{
		samples.row(idx + i) = ES.row(i);
	}
	idx += ES.rows();
	for (int i = 0; i < face_samples.size(); i++)
	{
		samples.row(idx + i) = face_samples[i];
	}
	std::cout << "# total samples: " << samples.size() << std::endl;
}


/// =================================================
/// Calculate the closest distance between original 
/// model and milled output
void evaluate_by_distance(
	std::string & direction,
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & samplePoints,
	double dis_error)
{
	Eigen::VectorXd sqrD;  // squared distance from each sample point to V 
	Eigen::VectorXi I;  // which element in F that closest point in
	Eigen::MatrixXd C;  // closest point which lies on V

	igl::point_mesh_squared_distance(samplePoints, V, F, sqrD, I, C);
	std::cout << "min dis: " << sqrt(sqrD.minCoeff()) << std::endl;
	std::cout << "max dis: " << sqrt(sqrD.maxCoeff()) << std::endl;

	// if the distance is bigger than dis_error
	// color that point red
	export_points(basedir, modelname, direction, samplePoints, C, sqrD, dis_error);
}