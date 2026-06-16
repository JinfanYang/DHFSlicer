#include "saveVTK.h"

#include "vtk_writer.h"
#include <array>
#include <numeric>
#include <fstream>

using namespace io;

VTKProperty::VTKProperty(const char* name,
                         int dim,
                         const std::vector<double> &values,
                         VTKProperty::PropType type)
: m_name(name)
, m_dim(dim)
, m_values(values)
, m_type(type)
{
    bool has_nan = false;
    for (int i = 0; i < values.size(); ++i)
        if (values.at(i) != values.at(i))
        {
            has_nan = true;
            printf("....ExportProperty (%s, %d, %d) HasNan (%d)\n", name, dim, (int) values.size(), has_nan);
            break;
        }
}

const char* VTKProperty::Name() const
{
    return m_name.c_str();
}

int VTKProperty::Dim() const
{   
    return m_dim;
}

double const* const VTKProperty::Values() const 
{
    return m_values.data();
}

bool io::saveVTK(const char* fn,
                 const Eigen::MatrixXd &V,
                 const Eigen::MatrixXi &E,
                 const std::vector<VTKProperty> &props)
{
    std::ofstream f(fn);
    if (!f.good())
      return false;

    const int numProps = (int) props.size();
    const int numVerts = (int) V.rows();
    const int numElems = (int) E.rows();

    std::vector<double> coords(numVerts * 3);
    for(int i = 0; i < numVerts; ++i)
    {
        coords.at(i * 3 + 0) = V(i, 0);
        coords.at(i * 3 + 1) = V(i, 1);
        coords.at(i * 3 + 2) = V(i, 2);
    }

    std::vector<int> elems(numElems * E.cols());
    for (int i = 0; i < numElems; ++i)
        for(int v = 0; v < E.cols(); ++v)
            elems.at(i * E.cols() + v) = E(i, v);

    const int numExtraProps = 2;

    const std::string faceIDsName = "FaceIDS";
    std::vector<double> faceIDS(numElems);
    std::iota(faceIDS.begin(), faceIDS.end(), 0);

    const std::string vertIDsName = "VertIDS";
    std::vector<double> vertIDS(numVerts);
    std::iota(vertIDS.begin(), vertIDS.end(), 0);

    const int numAllProps = numProps + numExtraProps;

    std::vector<int>           all_dims     (numAllProps);
    std::vector<const double*> all_values   (numAllProps);
    std::vector<int>           all_centering(numAllProps, 0); // centering = 0: cell-based properties
    std::vector<int>           cell_type    (numElems, E.cols() == 3 ? VISIT_TRIANGLE : VISIT_TETRA);

    const char** all_names = new const char*[numAllProps];
    for (int i = numExtraProps; i < numAllProps; ++i)
    {
        auto &prop = props.at(i - numExtraProps);
        all_dims.at(i)   = prop.Dim();
        all_values.at(i) = prop.Values();
        all_names[i]     = prop.Name();
        all_centering[i] = prop.m_type == VTKProperty::POLY_TYPE ? 0 : 1;
    }

    all_dims.at(0)   = 1;
    all_values.at(0) = faceIDS.data();
    all_names[0]     = faceIDsName.c_str();
    all_centering[0] = 0;

    all_dims.at(1)   = 1;
    all_values.at(1) = vertIDS.data();
    all_names[1]     = vertIDsName.c_str();
    all_centering[1] = 1;

    write_unstructured_mesh(fn                  , false           , numVerts,
                            coords.data()       , numElems        , cell_type.data(),
                            elems.data()        , numAllProps     , all_dims.data(),
                            all_centering.data(), &all_names[0]   , &all_values[0]);
    return true;
}
