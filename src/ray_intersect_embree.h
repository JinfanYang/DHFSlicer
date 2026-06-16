#ifndef RAY_INTERSECT_H
#define RAY_INTERSECT_H

#include <igl/embree/EmbreeIntersector.h>
#include <igl/Hit.h>


/// =====================================================================
/// Using embree to perform intersection test
double ray_intersect_mesh_embree1(
	Eigen::MatrixXd & ray_origins,
	Eigen::MatrixXd & ray_normals,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int & closest_hit_origin
);


/// =====================================================================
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
	std::vector<int> & R
);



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
	std::vector<std::vector<double>> & hit_dis_neg
);



/// =====================================================================
/// Using embree to perform voxel intersection test
void voxel_intersect(
	Eigen::MatrixXd & voxel_centers,
	Eigen::Vector3d & slice_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<bool> & inside,
	std::vector<int> & n_intersects
);



/// =====================================================================
/// Using embree to perform intersection test
void ray_intersect_mesh_dis_embree(
	Eigen::MatrixXd & ray_origins,
	Eigen::Vector3d & ray_dir,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	std::vector<double> & distances
);


#endif // !RAY_INTERSECT_H

