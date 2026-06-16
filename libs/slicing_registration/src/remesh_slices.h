#pragma once

#include <Eigen/Core>

namespace reg{
struct SlicesInfo;
struct RemeshingData;
};

void remeshSlices(const reg::SlicesInfo    &slices,
                  const reg::RemeshingData &options,
                  const std::string &inFN,
                  const std::string &outFN,
                  Eigen::MatrixXd &tetV,
                  Eigen::MatrixXi &tetT);

