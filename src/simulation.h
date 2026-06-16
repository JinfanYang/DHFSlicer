#ifndef SIMULATION_H
#define SIMULATION_H

#define _USE_MATH_DEFINES

#include <math.h>
#include <iostream>

#include <igl/readOBJ.h>
#include <igl/writeOBJ.h>
#include <igl/avg_edge_length.h>
#include <igl/copyleft/cgal/intersect_other.h>
#include <igl/copyleft/cgal/mesh_boolean.h>

#include "definition.h"

struct Stock {
	Eigen::Vector3d min_corner;
	Eigen::Vector3d max_corner;

	Eigen::MatrixXd V;
	Eigen::MatrixXi F;
};

struct Cutter {
	double diameter;
	double length;

	Eigen::MatrixXd V;
	Eigen::MatrixXi F;
};


class Simulator
{
public:
	Simulator();
	~Simulator();

	void milling(AXIS slice_dir, Eigen::MatrixXd &V_model, Eigen::MatrixXi &F_model);

private:

	double depth;
	
	void createStock(double top_offset, double bottom_offset, double side_offset, Eigen::Vector3d &max_model, Eigen::Vector3d &min_model, Stock &stock);

	void createCutter(double d, double l, Cutter &cutter);

	void moveCutter(AXIS slice_dir, Eigen::Vector3d &location, Cutter &cutter, Eigen::MatrixXd &V);

	void rotateCutter(AXIS slice_dir, Cutter &cutter);
};

#endif