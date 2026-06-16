#include "ray_intersect_embree.h"


/// =====================================================================
/// Using embree to perform intersection test
double ray_intersect_mesh_embree1(
	Eigen::MatrixXd & ray_origins,
	Eigen::MatrixXd & ray_normals,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int & closest_hit_origin)
{
	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	double t = 1000000.0;
	for (int i = 0; i < ray_origins.rows(); i++)
	{
		igl::Hit ahit;

		// Shoot positive ray

		//printf("i: %d\n", i);
		//printf("origin: %f %f %f\n", ray_origins.row(i).x(), ray_origins.row(i).y(), ray_origins.row(i).z());
		//printf("normal: %f %f %f\n", ray_normals.row(i).x(), ray_normals.row(i).y(), ray_normals.row(i).z());

		Eigen::RowVector3d ray_pos = ray_origins.row(i) + 0.001 * ray_normals.row(i);
		Eigen::RowVector3d ray_dir = -1.0 * slice_dir.transpose();

		bool ifhit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.cast<float>(), ahit);
		if (ahit.t < t)
		{
			t = ahit.t;
			closest_hit_origin = i;
		}
	}

	return t;
}



// =====================================================================
/// Using embree to perform intersection test
void ray_intersect_mesh_embree(
	Eigen::MatrixXd & ray_origins,
	Eigen::MatrixXd & ray_normals,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_faces,
	double offset,
	double thickness,
	std::vector<int> & R)
{
	R.resize(ray_origins.rows(), -1);

	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	//std::string outname = "D:\\research\\slicingfab\\models_fabricate\\bunny\\slice\\slices\\deformation\\packed\\ray_pos.obj";
	//FILE *points_file;
	//points_file = fopen(outname.c_str(), "w");


	for (int i = 0; i < ray_origins.rows(); i++)
	{
		igl::Hit positive_hit, negative_hit;

		// Shoot positive ray
		Eigen::RowVector3d ray_pos = ray_origins.row(i) + offset * ray_normals.row(i);
		Eigen::RowVector3d ray_dir = slice_dir.transpose();

		//fprintf(points_file, "v %lf %lf %lf\n", ray_pos.x(), ray_pos.y(), ray_pos.z());

		//std::cout << "idx: " << i << std::endl;
		//std::cout << "v pos: " << ray_origins.row(i) << std::endl;
		//std::cout << "v normal: " << ray_normals.row(i) << std::endl;
		//std::cout << "ray pos: " << ray_pos << std::endl;
		//std::cout << "ray dir: " << ray_dir << std::endl;


		std::vector<igl::Hit> positive_hits;
		std::vector<igl::Hit> negative_hits;

		int num_pos_hits, num_neg_hits;

		bool pos_hit = false, neg_hit = false;
		double pos_dis = 10000.0, neg_dis = 10000.0;

		embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hits, num_pos_hits);
		for (int h = 0; h < positive_hits.size(); h++)
		{
			igl::Hit a_hit = positive_hits.at(h);
			int tri_id = a_hit.id;

			Eigen::Vector3d tri_normal = N_faces.row(tri_id);
			if (tri_normal.dot(ray_dir) >= 0)
				continue;
			else
			{
				if (a_hit.t < thickness)
				{
					pos_hit = true;
					break;
				}
			}
		}

		// Shoot negative ray
		ray_dir = -1.0 * ray_dir;

		embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hits, num_neg_hits);

		for (int h = 0; h < negative_hits.size(); h++)
		{
			igl::Hit a_hit = negative_hits.at(h);
			int tri_id = a_hit.id;

			Eigen::Vector3d tri_normal = N_faces.row(tri_id);
			if (tri_normal.dot(ray_dir) >= 0)
				continue;
			else
			{
				if (a_hit.t < thickness)
				{
					neg_hit = true;
					break;
				}
			}
		}


		//bool pos_hit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hit);
		//if (positive_hit.t < thickness)
		//	pos_hit = true;
		//else
		//	pos_hit = false;
		//
		//// Shoot negative ray
		//ray_dir = -1.0 * ray_dir;
		//bool neg_hit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hit);
		//if (negative_hit.t < thickness)
		//	neg_hit = true;
		//else
		//	neg_hit = false;


		if (pos_hit && !neg_hit)
			R.at(i) = 0;
		else if (!pos_hit && neg_hit)
			R.at(i) = 1;
		else if (pos_hit && neg_hit)
			R.at(i) = 2;
	}

	//fclose(points_file);
}



/// =====================================================================
/// Using embree to perform intersection test
void ray_intersect_mesh_multi_dir_embree(
	Eigen::MatrixXd & ray_origins,
	Eigen::MatrixXd & ray_normals,
	std::vector<Eigen::Vector3d> & slice_dirs,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	Eigen::MatrixXd & N_faces,
	double offset,
	double thickness,
	std::vector<std::vector<int>> & R,
	std::vector<std::vector<double>> & hit_dis_pos,
	std::vector<std::vector<double>> & hit_dis_neg)
{
	for (int r = 0; r < ray_origins.rows(); r++)
	{
		std::vector<int> accessibility(slice_dirs.size(), -1);
		R.push_back(accessibility);

		std::vector<double> dis(slice_dirs.size(), 0.0);
		hit_dis_pos.push_back(dis);
		hit_dis_neg.push_back(dis);
	}
	assert(R.size() == ray_origins.rows());

	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	for (int r = 0; r < ray_origins.rows(); r++)
	{
		//igl::Hit positive_hit, negative_hit;

		// Shoot positive ray
		Eigen::RowVector3d ray_pos = ray_origins.row(r) + offset * ray_normals.row(r);
		//std::cout << "idx: " << r << std::endl;
		//std::cout << "v pos: " << ray_origins.row(r) << std::endl;
		//std::cout << "v normal: " << ray_normals.row(r) << std::endl;
		//std::cout << "ray pos: " << ray_pos << std::endl;

		for (int d = 0; d < slice_dirs.size(); d++)
		{
			Eigen::RowVector3d ray_dir = slice_dirs.at(d).transpose();
			//std::cout << "dir idx: " << d << std::endl;
			//std::cout << "ray dir: " << ray_dir << std::endl;
			
			//bool pos_hit = embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hit);
			//bool pos_hit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hit);
			//if (positive_hit.t < thickness && positive_hit.t > 0.0)
			////if (positive_hit.t < 10000.0)
			//{
			//	pos_hit = true;
			//	hit_dis_pos.at(r).at(d) = positive_hit.t;
			//}
			//else
			//	pos_hit = false;
			
			std::vector<igl::Hit> positive_hits;
			std::vector<igl::Hit> negative_hits;
			
			int num_pos_hits, num_neg_hits;
			
			bool pos_hit = false, neg_hit = false;
			bool final_pos_hit = false, final_neg_hit = false;
			
			double pos_dis = 10000.0, neg_dis = 10000.0;

			embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hits, num_pos_hits);

			for (int h = 0; h < positive_hits.size(); h++)
			{
				igl::Hit a_hit = positive_hits.at(h);
				int tri_id = a_hit.id;

				Eigen::Vector3d tri_normal = N_faces.row(tri_id);
				if (tri_normal.dot(ray_dir) >= 0)
					continue;
				else
				{
					pos_hit = true;
					pos_dis = a_hit.t;
					break;
				}
			}


			// Shoot negative ray
			ray_dir = -1.0 * ray_dir;

			
			//bool neg_hit = embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hit);
			//bool neg_hit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hit);
			//if (negative_hit.t < thickness && negative_hit.t > 0.0)
			////if (negative_hit.t < 10000.0)
			//{
			//	neg_hit = true;
			//	hit_dis_neg.at(r).at(d) = negative_hit.t;
			//}
			//else
			//	neg_hit = false;


			embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hits, num_neg_hits);

			for (int h = 0; h < negative_hits.size(); h++)
			{
				igl::Hit a_hit = negative_hits.at(h);
				int tri_id = a_hit.id;

				Eigen::Vector3d tri_normal = N_faces.row(tri_id);
				if (tri_normal.dot(ray_dir) >= 0)
					continue;
				else
				{
					neg_hit = true;
					neg_dis = a_hit.t;
					break;
				}
			}


			double distance_sum = pos_dis + neg_dis;
			if (pos_hit && neg_hit && distance_sum < thickness)
			{
				final_pos_hit = true;
				final_neg_hit = true;
				hit_dis_pos.at(r).at(d) = pos_dis;
				hit_dis_neg.at(r).at(d) = neg_dis;
			}
			else
			{
				if (pos_hit && !neg_hit)
				{
					final_pos_hit = true;
				}

				if (neg_hit && !pos_hit)
				{
					final_neg_hit = true;
				}
			}

			if (final_pos_hit && !final_neg_hit)
				R.at(r).at(d) = 0;
			else if (!final_pos_hit && final_neg_hit)
				R.at(r).at(d) = 1;
			else if (final_pos_hit && final_neg_hit)
				R.at(r).at(d) = 2;


			/// This is for testing single direction height field
			//if (!pos_hit)
			//	R.at(r).at(d) = 0;
			//else if (pos_dis > thickness)
			//	R.at(r).at(d) = 0;
			//else
			//	R.at(r).at(d) = 2;
		}
	}
}




/// =====================================================================
/// Using embree to perform voxel intersection test
void voxel_intersect(
	Eigen::MatrixXd & voxel_centers,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & inside,
	std::vector<int> & n_intersects)
{
	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	std::vector<igl::Hit> positive_hits, negative_hits;
	int num_positive_rays, num_negative_rays;

	for (int i = 0; i < voxel_centers.rows(); i++)
	{
		// Shoot positive ray
		Eigen::RowVector3d ray_pos = voxel_centers.row(i);
		Eigen::RowVector3d ray_dir = slice_dir.transpose();
		bool pos_hit = embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), positive_hits, num_positive_rays);

		// Shoot negative ray
		ray_dir = -1.0 * ray_dir;
		bool neg_hit = embree.intersectRay(ray_pos.cast<float>(), ray_dir.cast<float>(), negative_hits, num_negative_rays);

		if (positive_hits.size() % 2 == 1 || negative_hits.size() % 2 == 1)
			inside.at(i) = true;

		// This voxel cannot be seen from both directions
		if (positive_hits.size() == 0 || negative_hits.size() == 0)
			n_intersects.at(i) = 0;
	}
}



/// =====================================================================
/// Using embree to perform intersection test
void ray_intersect_mesh_dis_embree(
	Eigen::MatrixXd & ray_origins,
	Eigen::Vector3d & ray_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<double> & distances)
{
	distances.resize(ray_origins.rows(), 0.0);

	// Initialize embree
	igl::embree::EmbreeIntersector embree;
	embree.init(V.cast<float>(), F.cast<int>());

	for (int i = 0; i < ray_origins.rows(); i++)
	{
		igl::Hit ahit;

		// Shoot positive ray
		Eigen::RowVector3f ray_pos = ray_origins.row(i).cast<float>();
		Eigen::RowVector3f direction = ray_dir.transpose().cast<float>();
		
		//bool ifhit = embree.intersectBeam(ray_pos.cast<float>(), ray_dir.transpose().cast<float>(), ahit, samples);
		//std::cout << ahit.t << std::endl;

		bool hasHit = false;
		igl::Hit bestHit;

		bestHit.t = std::numeric_limits<float>::max();

		if ((embree.intersectRay(ray_pos, direction, ahit) && (ahit.gid == 0)))
		{
			bestHit = ahit;
			hasHit = true;
		}


		// sample points around actual ray (conservative hitcheck)
		const float eps = 1e-4;
		int samples = 10;

		Eigen::RowVector3f up(0, 1, 0);
		if (direction.cross(up).norm() < eps) 
			up = Eigen::RowVector3f(1, 0, 0);
		Eigen::RowVector3f offset = direction.cross(up).normalized();

		Eigen::Matrix3f rot = Eigen::AngleAxis<float>(2 * 3.14159265358979 / samples, direction).toRotationMatrix();

		for (int r = 0; r < (int)samples; r++)
		{
			if (embree.intersectRay(ray_pos + offset * eps, direction, ahit) &&
				(ahit.t < bestHit.t))
			{
				bestHit = ahit;
				hasHit = true;
			}
			offset = rot * offset.transpose();
		}

		if (hasHit)
			distances.at(i) = bestHit.t;
	}
}