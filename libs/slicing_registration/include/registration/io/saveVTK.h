#pragma once

#include <Eigen/Geometry>
#include <vector>

namespace io
{
class VTKProperty
{
public:
    enum PropType
    {
        POINT_TYPE = 0,
        POLY_TYPE  = 1,
    };

    VTKProperty(const char* name,
                int dim,
                const std::vector<double> &values,
                PropType type=POLY_TYPE);

    const char* Name() const;
    int Dim() const;
    double const* const Values() const;

    std::string m_name;
    int         m_dim;
    PropType    m_type;
    const std::vector<double> &m_values;
};

// E can contain triangles or tetrahedra
bool saveVTK(const char* fn,
             const Eigen::MatrixXd &V,
             const Eigen::MatrixXi &E,
             const std::vector<VTKProperty> &props);
};
