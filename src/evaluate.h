#ifndef EVALUATE_H
#define EVALUATE_H

#include <iostream>
#include <ctime>

#include <igl/edges.h>
#include <igl/sample_edges.h>
#include <igl/doublearea.h>
#include <igl/point_mesh_squared_distance.h>

#include "export.h"


/// =================================================
/// Random sampling more points on mesh V
void sampling(
	std::string & basedir,
	std::string & modelname,
	Eigen::MatrixXd & V,
	Eigen::MatrixXi & F,
	int n_samples,
	Eigen::MatrixXd & samples
);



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
	double dis_error
);



#endif // !EVALUATE_H

