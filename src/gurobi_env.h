#pragma once

#include <gurobi_c++.h>

class GurobiEnv
{
public:
    // In the first call to this function, the gurobi environment will be initialized.
    // This is the time it checks for a license. For this reason, this function might
    // throw a runtime_error when it is first called.
    static GRBEnv& GetEnv();

private:
    GurobiEnv();
    static GRBEnv *s_env;
};
