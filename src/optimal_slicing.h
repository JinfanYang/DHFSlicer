#pragma once

#include <vector>
#include <array>
#include <string>

using Interval = std::pair<double, double>;

struct SlicingInput
{
    std::vector<Interval> allowed_intervals;
    std::vector<int> num_cuts_per_interval;

    double b_min;
    double b_max;
    std::array<double, 2> extremes;
};

struct SlicingOutput
{
    bool optimal;
    double energy;
    std::vector<Interval> slices;
};

struct BatchSlicingInputs
{
    std::vector<Interval> allowed_intervals;
    
    // There will be one output for each each intervals group.
    std::vector<std::vector<int>> num_cuts_per_interval;

    double b_min;
    double b_max;
    std::array<double, 2> extremes;
};

struct BatchSlicingOutputs
{
    std::vector<bool> is_optimal;
    std::vector<double> energy;
    std::vector<std::vector<Interval>> slices;
};

// compute the optimal slicing solution 
SlicingOutput getOptimalSlicing(const SlicingInput &in);

// compute the optimal slicing solution  for the given options of 
// cuts count
BatchSlicingOutputs getBatchOptimalSlicing(const BatchSlicingInputs &in);

// Converts Gurobi status code to string message
std::string statusToString(int status);

// Exports a slicing solution to obj format
void exportSlicingSolution(const std::string   &fn,
                           const SlicingInput  &in,
                           const SlicingOutput &out);

void exportSlicingSolution(const std::string   &fn,
						   const std::vector<Interval> &allowed_intervals,
						   const std::vector<Interval> &slices);

// Converts a list of forbidden intervals into allowed intervals
std::vector<Interval> forbiddenToAllowedIntervals(const double beg,
                                                  const double end,
                                                  const std::vector<Interval> &forbidden_intervals);

// Prints the input data to the terminal
void printOptimizationInput(const SlicingInput &in);
void printOptimizationInput(const BatchSlicingInputs &in);