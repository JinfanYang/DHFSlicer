#pragma once

#include <string>

namespace fs_utils
{
    // Returns the name (no extension) of a file given its full path.
    std::string getFileName(const std::string &fn);

    // Returns the extension of a file given its full path.
    std::string getFileExtension(const std::string &fn);

    // Returns the directory of a file given its full path.
    std::string getPath(const std::string &fn);

    // Joins two path components
    std::string joinPath(const std::string &comp0, const std::string &comp1);

    // Creates the given folder if it does not exist yet.
    // Only supported on windows based systems.
    void createFolder(const std::string &path);

    // Returns whether the given file exists.
    bool fileExists(const std::string &fn);

    // Get a unique filename
    //
    // Considering a given filename "d:/image.png" associated with an existing file,
    // the returned filename would be "d:/image_1.png" if we consider the default parameter
    // values.
    //
    // When the maximum suffix counter is reached, an empty string is returned.
    std::string getUniqueFilename(const std::string &fn,
                                  const char suffixSep[] = "_",
                                  int maxSuffixCounter = 5000);

    std::string quotePath(const std::string &fn);
};
