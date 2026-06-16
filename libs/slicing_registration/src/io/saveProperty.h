#pragma once

#include <vector>

namespace io
{
template <typename SCALAR>
bool saveProperty(const char *fn, 
                  const std::vector<SCALAR> &prop,
                  const char *name);
};

