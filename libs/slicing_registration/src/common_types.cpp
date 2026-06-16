#include "common_types.h"

std::string reg::RegistrationData::tempFolder;
bool reg::RegistrationData::exportDebugData;

reg::RemeshingData::RemeshingData()
: keepResolution(false)
, errorTol(1e-3)
{

}

const std::string& reg::RegistrationData::TempFolder()
{
    return tempFolder;
}

void reg::RegistrationData::SetTempFolder(const std::string &folder)
{
    tempFolder = folder;
}

bool reg::RegistrationData::ExportDebugData()
{
    return exportDebugData;
}

void reg::RegistrationData::EnableExportDebugData(bool val)
{
    exportDebugData = val;
}
