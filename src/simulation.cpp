#include "simulation.h"

Simulator::Simulator() {}

Simulator::~Simulator() {}

void Simulator::milling(
	AXIS slice_dir, 
	Eigen::MatrixXd & V_model, 
	Eigen::MatrixXi & F_model)
{
	Eigen::Vector3d bb_min = V_model.colwise().minCoeff();
	Eigen::Vector3d bb_max = V_model.colwise().maxCoeff();

	// Create the stock
	double top_offset = 0.0;
	double bottom_offset = 0.0;
	double side_offset = 0.0;
	Stock aStock;
	createStock(top_offset, bottom_offset, side_offset, bb_max, bb_min, aStock);
	igl::writeOBJ("D:\\research\\slicingfab\\dataset_test\\stock.obj", aStock.V, aStock.F);
	
	// Create the cutter
	double avg_edge_length = igl::avg_edge_length(V_model, F_model);
	double cutter_diameter = avg_edge_length / 2.0;
	double cutter_length = (bb_max[slice_dir] - bb_min[slice_dir]) * 1.5;
	std::cout << "Cutter diameter: " << cutter_diameter << std::endl;
	std::cout << "Cutter length: " << cutter_length << std::endl;
	
	Cutter aCutter;
	createCutter(cutter_diameter, cutter_length, aCutter);
	
	// Rotate the cutter to slicing direction
	rotateCutter(slice_dir, aCutter);

	// Simulate milling
	// Start from the max corner of stock
	// Add sweep through the stock
	double step_size = cutter_diameter / 2.0;
	std::cout << "Step size: " << step_size << std::endl;
	std::cout << std::endl;

	Eigen::Vector3d start_location = aStock.min_corner;
	Eigen::Vector3d end_location = aStock.max_corner;

	Eigen::Vector3d current_location = aStock.min_corner;

	// Move the cutter to the starting position
	current_location[slice_dir] += step_size;
	start_location[slice_dir] += step_size;

	Eigen::MatrixXd cutter_V_prev = aCutter.V;
	Eigen::MatrixXi cutter_F_prev = aCutter.F;

	Eigen::MatrixXd cutter_V_current = aCutter.V;

	std::string prefix = "D:\\research\\slicingfab\\dataset_test\\";
	int count = 0;

	Eigen::MatrixXd tool_V;
	Eigen::MatrixXi tool_F;

	while (current_location[slice_dir] <= end_location[slice_dir])
	{
		while (current_location[(slice_dir + 1) % 3] <= end_location[(slice_dir + 1) % 3])
		{
			while (current_location[(slice_dir + 2) % 3] <= end_location[(slice_dir + 2) % 3])
			{
				moveCutter(slice_dir, current_location, aCutter, cutter_V_current);
				
				// Checking whether the tool intersects the model
				Eigen::MatrixXi IF;   // intersection face pair
				if (!igl::copyleft::cgal::intersect_other(V_model, F_model, cutter_V_current, aCutter.F, true, IF))
				{
					// If no intersection
					// Boolean operation with the stock and store the left stock geometry
					//Eigen::MatrixXd V_left;
					//Eigen::MatrixXi F_left;
					//igl::copyleft::cgal::mesh_boolean(aStock.V, aStock.F, cutter_V, aCutter.F, igl::MESH_BOOLEAN_TYPE_MINUS, V_left, F_left);

					//aStock.V = V_left;
					//aStock.F = F_left;

					if (count == 0)
					{
						tool_V = cutter_V_current;
						tool_F = aCutter.F;
					}
					else
					{
						igl::copyleft::cgal::mesh_boolean(cutter_V_current, aCutter.F, cutter_V_prev, cutter_F_prev, igl::MESH_BOOLEAN_TYPE_UNION, tool_V, tool_F);
					}
					
					cutter_V_prev = tool_V;
					cutter_F_prev = tool_F;
					
					std::string file = prefix + "tool" + std::to_string(count) + ".obj";
					std::cout << file << std::endl;
					igl::writeOBJ(file, tool_V, tool_F);
					
					std::cout << "Step count: " << count << std::endl;
					count++;
				}

				current_location[(slice_dir + 2) % 3] += step_size;
			}

			current_location[(slice_dir + 1) % 3] += step_size;
			current_location[(slice_dir + 2) % 3] = start_location[(slice_dir + 2) % 3];
		}

		current_location[slice_dir] += step_size;
		current_location[(slice_dir + 1) % 3] = start_location[(slice_dir + 1) % 3];
		current_location[(slice_dir + 2) % 3] = start_location[(slice_dir + 2) % 3];
	}

	//std::string file = prefix + "stock_left" + std::to_string(count) + ".obj";
	//std::cout << file << std::endl;
	//igl::writeOBJ(file, aStock.V, aStock.F);
}


// top and bottom are for z-axis
void Simulator::createStock(
	double top_offset,
	double bottom_offset, 
	double side_offset,
	Eigen::Vector3d & max_model, 
	Eigen::Vector3d & min_model, 
	Stock & stock)
{
	Eigen::Vector3d stock_max = max_model + Eigen::Vector3d(side_offset, side_offset, top_offset);
	Eigen::Vector3d stock_min = min_model - Eigen::Vector3d(side_offset, side_offset, bottom_offset);

	Eigen::MatrixXd V = (Eigen::MatrixXd(8, 3) <<
		stock_min.x(), stock_min.y(), stock_min.z(),
		stock_max.x(), stock_min.y(), stock_min.z(),
		stock_max.x(), stock_min.y(), stock_max.z(),
		stock_min.x(), stock_min.y(), stock_max.z(),
		stock_min.x(), stock_max.y(), stock_min.z(),
		stock_max.x(), stock_max.y(), stock_min.z(),
		stock_max.x(), stock_max.y(), stock_max.z(),
		stock_min.x(), stock_max.y(), stock_max.z()).finished();

	Eigen::MatrixXi F = (Eigen::MatrixXi(12, 3) <<
		4, 1, 0,
		4, 5, 1,
		5, 2, 1,
		5, 6, 2,
		6, 3, 2,
		6, 7, 3,
		7, 0, 3,
		7, 4, 0,
		7, 5, 4,
		7, 6, 5,
		1, 2, 0,
		2, 3, 0).finished();

	stock.max_corner = stock_max;
	stock.min_corner = stock_min;
	stock.V = V;
	stock.F = F;
}


void Simulator::createCutter(
	double d, // diameter of the cutter
	double l, // length of the cutter
	Cutter &cutter)
{
	std::string tool_file = "D:\\research\\slicingfab\\dataset_test\\tool.obj";
	
	Eigen::MatrixXd V;
	Eigen::MatrixXi F;
	igl::readOBJ(tool_file, V, F);

	Eigen::Vector3d cutter_min = V.colwise().minCoeff();
	Eigen::Vector3d cutter_max = V.colwise().maxCoeff();

	bool if_scale = false;
	if ((cutter_max.y() - cutter_min.y()) < l)
		if_scale = true;

	double r = d / 2.0;
	double angle = M_PI / (V.rows() / 4.0);
	double start_angle = -M_PI / 2.0;

	for (int i = 0; i < V.rows() / 2.0; i++)
	{
		double alpha = angle * i;

		double x = r * cos(start_angle + alpha);
		double z = r * sin(start_angle + alpha);

		V(i * 2, 0)     = x;     V(i * 2, 2) = z;
		V(i * 2 + 1, 0) = x; V(i * 2 + 1, 2) = z;

		if (if_scale)
		{
			V(i * 2, 1) *= l / 2.0;
			V(i * 2 + 1, 1) *= l / 2.0;
		}
	}

	cutter.diameter = d;
	cutter.length = l;
	cutter.V = V;
	cutter.F = F;
}

void Simulator::moveCutter(
	AXIS slice_dir, 
	Eigen::Vector3d & location, 
	Cutter & cutter, 
	Eigen::MatrixXd & current_V)
{
	current_V.resize(cutter.V.rows(), 3);

	for (int i = 0; i < current_V.rows(); i++)
	{
		current_V(i, 0) = cutter.V(i, 0) + location.x();
		current_V(i, 1) = cutter.V(i, 1) + location.y();
		current_V(i, 2) = cutter.V(i, 2) + location.z();

		current_V(i, slice_dir) -= cutter.length / 2.0;
	}
}

void Simulator::rotateCutter(
	AXIS slice_dir, 
	Cutter & cutter)
{
	Eigen::MatrixXd rotationM;
	switch (slice_dir)
	{
	case 0:
		rotationM = (Eigen::MatrixXd(3, 3) << cos(M_PI/2.0), -sin(M_PI/2.0), 0, sin(M_PI/2.0), cos(M_PI/2.0), 0, 0, 0, 1).finished();
		break;
	case 1:
		rotationM = Eigen::MatrixXd::Identity(3, 3);
		break;
	case 2:
		rotationM = (Eigen::MatrixXd(3, 3) << 1, 0, 0, 0, cos(M_PI / 2.0), -sin(M_PI / 2.0), 0, sin(M_PI / 2.0), cos(M_PI / 2.0)).finished();
		break;
	default:
		break;
	}

	Eigen::MatrixXd new_V = cutter.V * rotationM;
	cutter.V = new_V;
}


