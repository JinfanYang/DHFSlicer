#include "optimal_slicing.h"
#include "gurobi_c++.h"

#include "gurobi_env.h"
#include <registration/io/saveOBJ.h> // TODO: move it out from registration
#include <gurobi_c++.h>
#include <Eigen/Core>
#include <fstream>

SlicingOutput getOptimalSlicing(const SlicingInput &in)
{
    //printOptimizationInput(in);

    const int num_intervals = in.allowed_intervals.size();
	const double interval_extremes[2] = {in.extremes[0], in.extremes[1]};

	GRBModel model = GRBModel(GurobiEnv::GetEnv());

	// Kill solver output (comment for debugging)
	model.getEnv().set(GRB_IntParam_OutputFlag, 0);

    // Adding variables
    std::vector<GRBVar> vars_flattened;
    for(int i = 0; i < num_intervals; ++i)
    {
        const int num_cuts = in.num_cuts_per_interval.at(i);

        const double interval_min = in.allowed_intervals.at(i).first;
        const double interval_max = in.allowed_intervals.at(i).second;

        for(int c = 0; c < num_cuts; ++c)
        {
            std::string var_name = "x" + std::to_string(c);
            vars_flattened.push_back(model.addVar(interval_min, interval_max, 0.0, GRB_CONTINUOUS, var_name));
        }
    }

    //////////////////////////////////////////////////////////////////////////////
    // Set the quadratic objective function
    //////////////////////////////////////////////////////////////////////////////
    GRBQuadExpr obj = 0.0;

    // First cut (it was separated from the general cuts to ease readibility)
    GRBVar &x0 = vars_flattened.at(0);
    obj += (x0 - interval_extremes[0] - in.b_max) * (x0 - interval_extremes[0] - in.b_max);

    // Last cut 
    GRBVar &xn = vars_flattened.at(vars_flattened.size() - 1);
    obj += (interval_extremes[1] - xn - in.b_max) * (interval_extremes[1] - xn - in.b_max);

    // All the intermediate cuts
    for(int x = 1; x < vars_flattened.size(); ++x)
    {
        GRBVar &x_curr = vars_flattened.at(x);
        GRBVar &x_prev = vars_flattened.at(x - 1);
        obj += (x_curr - x_prev - in.b_max) * (x_curr - x_prev - in.b_max);
    }

    //////////////////////////////////////////////////////////////////////////////
    // Define linear constraints
    //////////////////////////////////////////////////////////////////////////////
    model.addConstr(x0 - interval_extremes[0] >= in.b_min);
    model.addConstr(x0 - interval_extremes[0] <= in.b_max);
    model.addConstr(interval_extremes[1] - xn >= in.b_min);
    model.addConstr(interval_extremes[1] - xn <= in.b_max);

    // All the intermediate cuts
    for(int x = 1; x < vars_flattened.size(); ++x)
    {
        GRBVar &x_curr = vars_flattened.at(x);
        GRBVar &x_prev = vars_flattened.at(x - 1);

        model.addConstr(x_curr - x_prev >= in.b_min);
        model.addConstr(x_curr - x_prev <= in.b_max);
    }

    model.update();
    model.setObjective(obj, GRB_MINIMIZE);
    model.optimize();

    int status = model.get(GRB_IntAttr_Status);
    std::string status_str = statusToString(status);

    SlicingOutput res;
    //res.optimal = status == GRB_OPTIMAL;
	res.optimal = status != GRB_INFEASIBLE;

    // Get all the solutions
    if(res.optimal)
    {
        res.energy = model.get(GRB_DoubleAttr_ObjVal);

        std::vector<double> cuts(vars_flattened.size());
		for (int i = 0; i < vars_flattened.size(); ++i)
		{
			cuts.at(i) = vars_flattened.at(i).get(GRB_DoubleAttr_X);
			//printf("%f\n", cuts.at(i));
		}

        res.slices.resize(cuts.size() + 1);

        res.slices.at(0) = {interval_extremes[0], cuts.at(0)};
        res.slices.at(cuts.size()) = {*std::prev(cuts.end()),  interval_extremes[1]};

		for (int i = 1; i < vars_flattened.size(); ++i)
		{
			res.slices.at(i) = { cuts.at(i - 1), cuts.at(i) };
			//printf("Slice %d: {%f, %f}\n", i, cuts.at(i - 1), cuts.at(i));
		}
    }

	//printf("Status: %s\n", statusToString(status).c_str());
    return res;
}

BatchSlicingOutputs getBatchOptimalSlicing(const BatchSlicingInputs &in)
{
    const int num_runs = in.num_cuts_per_interval.size();

    printf("Running Multithread Optimal Slicing\n");
    printf("   #Runs   : %d\n", num_runs);
    //printf("   #Threads: %d\n\n", omp_get_num_threads());

    BatchSlicingOutputs out;
    out.is_optimal.resize(num_runs);
    out.energy.resize(num_runs);
    out.slices.resize(num_runs);

    // This is a hack to count the number of running threads.
    // omp_get_num_threads only works inside a parallel block.
    // To avoid using it inside the parallel blocks and create
    // race conditions, we created this simple hack (should be 
    // improved).
    std::vector<bool> thread_check(omp_get_max_threads(), false);

#pragma omp parallel for
    for(int i = 0; i < num_runs; ++i)
    {
        int thread_idx = omp_get_thread_num();
        if(!thread_check.at(thread_idx))
            thread_check.at(thread_idx) = true;

        SlicingInput run_in;
        run_in.extremes = in.extremes;
        run_in.b_min    = in.b_min;
        run_in.b_max    = in.b_max;
        run_in.allowed_intervals     = in.allowed_intervals;
        run_in.num_cuts_per_interval = in.num_cuts_per_interval.at(i);

        SlicingOutput run_out = getOptimalSlicing(run_in);
        out.energy.at(i) = run_out.energy;
        out.is_optimal.at(i) = run_out.optimal;
        out.slices.at(i) = run_out.slices;
    }

    int num_threads = std::count(thread_check.begin(), thread_check.end(), true);
    printf("Batch executed with %d threads.\n\n\n", num_threads);

    return out;
}

std::string statusToString(int status)
{
  if (status == GRB_OPTIMAL)
      return "Optimal objective found";
  else if (status == GRB_INF_OR_UNBD)
      return "Model is infeasible or unbounded";
  else if (status == GRB_INFEASIBLE)
      return "Model is infeasible";
  else if (status == GRB_UNBOUNDED)
      return "Model is unbounded";
  else
      return "Optimization was stopped with unknown status. " + std::to_string(status);
}

void exportSlicingSolution(const std::string   &fn,
                           const SlicingInput  &in,
                           const SlicingOutput &out)
{
    const int num_slices = out.slices.size();

    std::vector<io::OBJMaterial> materials;
    materials.push_back(io::OBJMaterial(0.7, 0.3, 0.3));
    materials.push_back(io::OBJMaterial(0.7, 0.7, 0.3));

    std::vector<double> verts;
    std::vector<int> faces;
    std::vector<int> faceToMat;
    auto addFace = [&verts, &faces, &faceToMat](const Eigen::Vector3d &v0,
                                                const Eigen::Vector3d &v1,
                                                const Eigen::Vector3d &v2,
                                                int matID)
    {
        const int baseVID = verts.size() / 3;
        verts.push_back(v0.x()); verts.push_back(v0.y()); verts.push_back(v0.z());
        verts.push_back(v1.x()); verts.push_back(v1.y()); verts.push_back(v1.z());
        verts.push_back(v2.x()); verts.push_back(v2.y()); verts.push_back(v2.z());

        faces.push_back(baseVID);
        faces.push_back(baseVID + 1);
        faces.push_back(baseVID + 2);

        faceToMat.push_back(matID);
    };

    // Adding forbidden intervals
    for(int i = 0; i < in.allowed_intervals.size() - 1; ++i)
    {
        const double f0 = in.allowed_intervals.at(i).second;
        const double f1 = in.allowed_intervals.at(i + 1).first;

        Eigen::Vector3d v0(f0, 0.1, 0.0);
        Eigen::Vector3d v1(f1, 0.1, 0.0);
        Eigen::Vector3d v2(f1, 0.9, 0.0);
        Eigen::Vector3d v3(f0, 0.9, 0.0);

        addFace(v0, v1, v2, 0);
        addFace(v0, v2, v3, 0);
    }

    // Adding slices
    for(int i = 0; i < out.slices.size(); ++i)
    {
        const double f0 = out.slices.at(i).first;
        const double f1 = out.slices.at(i).second;

        Eigen::Vector3d v0(f0, 0.0, -0.1);
        Eigen::Vector3d v1(f1, 0.0, -0.1);
        Eigen::Vector3d v2(f1, 1.0, -0.1);
        Eigen::Vector3d v3(f0, 1.0, -0.1);

        addFace(v0, v1, v2, 1);
        addFace(v0, v2, v3, 1);
    }

    io::saveOBJ(fn.c_str(), verts, faces, materials, faceToMat);

    std::string fn2 = fn + "_cuts.obj";
    std::ofstream of(fn2);
    for(int i = 1; i < out.slices.size(); ++i)
    {
        const double f0 = out.slices.at(i).first;

        Eigen::Vector3d v0(f0,  1.2, -0.01);
        Eigen::Vector3d v1(f0, -0.2, -0.01);
        of << "v " << v0.x() << " " << v0.y() << " " << v0.z() << std::endl;
        of << "v " << v1.x() << " " << v1.y() << " " << v1.z() << std::endl;
        of << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
    }
}

void exportSlicingSolution(const std::string   &fn,
 						   const std::vector<Interval> &allowed_intervals,
						   const std::vector<Interval> &slices)
{
	const int num_slices = slices.size();

	std::vector<io::OBJMaterial> materials;
	materials.push_back(io::OBJMaterial(0.7, 0.3, 0.3));
	materials.push_back(io::OBJMaterial(0.7, 0.7, 0.3));

	std::vector<double> verts;
	std::vector<int> faces;
	std::vector<int> faceToMat;
	auto addFace = [&verts, &faces, &faceToMat](const Eigen::Vector3d &v0,
		const Eigen::Vector3d &v1,
		const Eigen::Vector3d &v2,
		int matID)
	{
		const int baseVID = verts.size() / 3;
		verts.push_back(v0.x()); verts.push_back(v0.y()); verts.push_back(v0.z());
		verts.push_back(v1.x()); verts.push_back(v1.y()); verts.push_back(v1.z());
		verts.push_back(v2.x()); verts.push_back(v2.y()); verts.push_back(v2.z());

		faces.push_back(baseVID);
		faces.push_back(baseVID + 1);
		faces.push_back(baseVID + 2);

		faceToMat.push_back(matID);
	};

	// Adding forbidden intervals
	for (int i = 0; i < allowed_intervals.size() - 1; ++i)
	{
		const double f0 = allowed_intervals.at(i).second;
		const double f1 = allowed_intervals.at(i + 1).first;

		Eigen::Vector3d v0(f0, 0.1, 0.0);
		Eigen::Vector3d v1(f1, 0.1, 0.0);
		Eigen::Vector3d v2(f1, 0.9, 0.0);
		Eigen::Vector3d v3(f0, 0.9, 0.0);

		addFace(v0, v1, v2, 0);
		addFace(v0, v2, v3, 0);
	}

	// Adding slices
	for (int i = 0; i < slices.size(); ++i)
	{
		const double f0 = slices.at(i).first;
		const double f1 = slices.at(i).second;

		Eigen::Vector3d v0(f0, 0.0, -0.1);
		Eigen::Vector3d v1(f1, 0.0, -0.1);
		Eigen::Vector3d v2(f1, 1.0, -0.1);
		Eigen::Vector3d v3(f0, 1.0, -0.1);

		addFace(v0, v1, v2, 1);
		addFace(v0, v2, v3, 1);
	}

	io::saveOBJ(fn.c_str(), verts, faces, materials, faceToMat);

	std::string fn2 = fn + "_cuts.obj";
	std::ofstream of(fn2);
	for (int i = 1; i < slices.size(); ++i)
	{
		const double f0 = slices.at(i).first;

		Eigen::Vector3d v0(f0, 1.2, -0.01);
		Eigen::Vector3d v1(f0, -0.2, -0.01);
		of << "v " << v0.x() << " " << v0.y() << " " << v0.z() << std::endl;
		of << "v " << v1.x() << " " << v1.y() << " " << v1.z() << std::endl;
		of << "l " << i * 2 + 1 << " " << i * 2 + 2 << std::endl;
	}
}

std::vector<Interval> forbiddenToAllowedIntervals(const double beg,
                                                  const double end,
                                                  const std::vector<Interval> &forbidden_intervals)
{
    std::vector<Interval> allowed_intervals;

    for(int i = 0; i < forbidden_intervals.size(); ++i)
    {
        const auto &curr_int = forbidden_intervals.at(i);
        
        const double int_start = i == 0 ? beg : forbidden_intervals.at(i - 1).second;
        const double int_end   = curr_int.first;
        allowed_intervals.emplace_back(int_start, int_end);
    }

    allowed_intervals.emplace_back(std::prev(forbidden_intervals.end())->second, end);
    return allowed_intervals;
}

void printOptimizationInput(const SlicingInput &in)
{
    printf("Optimal Slicing Input Data\n");
    printf(    "Bmin: %f\n", in.b_min);
    printf(    "Bmax: %f\n", in.b_max);
    printf("    Allowed intervals\n");
    for(int i = 0; i < in.allowed_intervals.size(); ++i)
        printf("        %d: {%f, %f}   Size = %f\n", i, in.allowed_intervals.at(i).first, in.allowed_intervals.at(i).second, in.allowed_intervals.at(i).second - in.allowed_intervals.at(i).first);

    printf("    #Cuts per interval\n");
    for(int i = 0; i < in.allowed_intervals.size(); ++i)
        printf("        %d: %d\n", i, in.num_cuts_per_interval.at(i));
}

void printOptimizationInput(const BatchSlicingInputs &in)
{
	printf("Optimal Slicing Input Data\n");
	printf("Bmin: %f\n", in.b_min);
	printf("Bmax: %f\n", in.b_max);
	printf("    Allowed intervals\n");
	for (int i = 0; i < in.allowed_intervals.size(); ++i)
		printf("        %d: {%f, %f}   Size = %f\n", i, in.allowed_intervals.at(i).first, in.allowed_intervals.at(i).second, in.allowed_intervals.at(i).second - in.allowed_intervals.at(i).first);
}
