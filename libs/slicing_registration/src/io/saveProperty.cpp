#include "saveProperty.h"

#include <fstream>
#include <iomanip>
#include <algorithm>
#include <limits>

using namespace io;

template <typename SCALAR>
bool saveProperty(const char *fn, 
                  const std::vector<SCALAR> &prop,
                  const char *name)
{
    std::ofstream propFile(fn);
    if(!propFile.good())
    {
        printf("Error while saving prop file: %s\n", fn);
        return false;
    }

    SCALAR minVal = std::numeric_limits<SCALAR>::max();
    SCALAR maxVal = std::numeric_limits<SCALAR>::min();
    double accumVal = 0.0;

    for(int i = 0; i < prop.size(); ++i)
    {
        minVal = std::min(minVal, prop.at(i));
        maxVal = std::max(maxVal, prop.at(i));
        accumVal += (double) prop.at(i);
    }

    propFile << "Property: " << name << std::endl;
    propFile << "Min: " << std::fixed << std::setprecision(6) << minVal << std::endl;
    propFile << "Max: " << std::fixed << std::setprecision(6) << maxVal << std::endl;
    propFile << "AVG: " << std::fixed << std::setprecision(6) << accumVal / (double) prop.size() << std::endl;
    propFile << "# Values: " << prop.size() << std::endl;

    for(SCALAR val : prop)
        propFile << val << std::endl;

    return true;
}

template
bool saveProperty(const char *fn, const std::vector<double> &prop, const char *name);
template
bool saveProperty(const char *fn, const std::vector<bool>   &prop, const char *name);
