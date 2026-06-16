#pragma once

#include <Eigen/Core>
#include <vector>
#include <string>

struct ComponentsInfo;
namespace reg{
struct SlicesInfo;
};

// Deforms the slicing interfaces so as to facilitate assembling
//
// Params:
//    V: tetrahedral mesh vertices
//    T: tetrahedral mesh elements
//    label: for each tet, it encodes the component it belongs to
//    numCyclesPerBboxDiag: defines the number of cycles associated with
//                          length of the bbox's diagonal
//    safetyConeAngle: defines the safety cone aperture (degrees). This is
//                     used to define the wave function amplitute. The bigger
//                     the aperture, the wider the cone is.
//    waveAmplitude: percentage of the the slice thickness (should go from 0 to 1)
//    smoothRegionMult: the smooth region length is defined as smoothRegionMult * waveAmplitute (model unit)   
void registerSlicingInterfaces(const Eigen::MatrixXd  &V,
                               const Eigen::MatrixXi  &T,
                               const std::vector<int> &labels,
                               const reg::SlicesInfo &data,
                               const ComponentsInfo &compInfo,
                               const double safetyConeAngle,
                               const double waveAmplitudePerc,
                               const double smoothRegionMult,
                               Eigen::MatrixXd &wavedV);
