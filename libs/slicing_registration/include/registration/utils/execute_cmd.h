#pragma once

namespace fs_utils
{

// Executes command given as string and returns and output code
// This function only supports Windows OS
int executeCommand(const char *cmd, const char *args);
};
