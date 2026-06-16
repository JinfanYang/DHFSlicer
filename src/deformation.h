#ifndef DEFORMATION_H
#define DEFORMATION	

#include <Eigen/Core>
#include <unordered_set>
#include <memory>
#include <string>

#include <igl/adjacency_list.h>
#include <igl/triangle_triangle_adjacency.h>
#include <igl/vertex_triangle_adjacency.h>

#include "definition.h"
#include "helper.h"

#include "force_mileability.h"
#include "occlusion_test.h"
#include "common_types.h"


void deform(
	const Eigen::Vector3d & slice_dir,
	const Eigen::MatrixXd & V,
	const Eigen::MatrixXi & F,
	const std::vector<bool> & is_cutting_face,
	const double thickness,
	const double ray_offset_high_accuracy,
	const double ray_offset_low_accuracy,
	const double degree_epsilon,
	const double area_tolerance,
	const double n_samples_per_area_unit,
	const std::string outFolder,
	const std::string modelName
);

#endif // !DEFORMATION_H

