#include "gurobi_env.h"

GRBEnv* GurobiEnv::s_env = nullptr;

GRBEnv& GurobiEnv::GetEnv()
{
    if(!s_env)
        try
        {
            s_env = new GRBEnv();
        }
        catch(const GRBException &error)
        {
            throw std::runtime_error(error.getErrorCode() + ": " + error.getMessage());
        }

    return *s_env;
}
