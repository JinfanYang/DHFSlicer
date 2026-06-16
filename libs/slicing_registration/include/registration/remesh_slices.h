#pragma once

#include <Eigen/Core>

struct SlicesInfo;
struct RemeshingData;

void remeshSlices(const SlicesInfo    &slices,
                  const RemeshingData &options,
                  Eigen::MatrixXd &tetV,
                  Eigen::MatrixXi &tetT);

