#include "filesystem_utils.h"
#include <fstream>

std::string fs_utils::getFileName (const std::string &fn)
{
    std::string strFN = fn;
    const size_t lastSlashIdx = strFN.find_last_of("\\/");
    if(lastSlashIdx != std::string::npos)
    {
      strFN.erase(0, lastSlashIdx + 1);
    }
  
    // Remove extension if present
    const size_t periodIdx = strFN.rfind('.');
    if(periodIdx != std::string::npos)
      strFN.erase(periodIdx);
  
    return strFN;
}

std::string fs_utils::getFileExtension(const std::string &fn)
{
    const size_t periodIdx = fn.rfind('.');
    if(periodIdx == std::string::npos)
          return fn;

    return fn.substr(periodIdx + 1, std::string::npos);
}

std::string fs_utils::getPath(const std::string &fn)
{
    const size_t lastSlashIdx = fn.find_last_of("\\/");
    return fn.substr(0, lastSlashIdx);
}

std::string fs_utils::joinPath(const std::string & comp0, const std::string & comp1)
{
#ifdef WIN32
    const char sep[] = "\\";
#else
    const char sep[] = "/";
#endif
	if(comp0.empty())
		return comp1;
	else if (comp1.empty())
		return comp0;

    if(comp0.substr(comp0.size() - 2) == "\\" ||
       comp0.substr(comp0.size() - 1) == "/")
        return comp0 + comp1;
    else
        return comp0 + sep + comp1;
}

void fs_utils::createFolder(const std::string &path)
{
#ifdef WIN32
    char cmdStr[500];
    sprintf_s(cmdStr, 500, "mkdir \"%s\" 2> NUL", path.c_str());
    system(cmdStr);
#else
    assert(false);
#endif
}

bool fs_utils::fileExists(const std::string &fn)
{
    // TODO: use c++17 filesystem
    std::ifstream infile(fn);
    return infile.good();
}

std::string fs_utils::getUniqueFilename(const std::string &fn,
                                        const char suffixSep[],
                                        int maxSuffixCounter)
{
    std::string dir  = fs_utils::getPath(fn);
    std::string name = fs_utils::getFileName(fn);
    std::string ext  = fs_utils::getFileExtension(fn);

    int suffixCounter = 0;
    do
    {
        std::string fn = name;
        if(suffixCounter++ > 0)
            fn += "_" + std::to_string(suffixCounter - 1);
        fn += "." + ext;

        std::string fullPath = fs_utils::joinPath(dir, fn);
        if(!fs_utils::fileExists(fullPath))
            return fullPath;

    } while(suffixCounter <= maxSuffixCounter);

    return "";
}

std::string fs_utils::quotePath(const std::string &fn)
{
    if(fn.at(0) != '\"' && fn.at(fn.size() -1) != '\"')
        return "\"" + fn + "\"";
    else
        return fn;
}
