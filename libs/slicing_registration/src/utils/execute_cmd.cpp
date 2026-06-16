#include "execute_cmd.h"

#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <Windows.h>
#include <shellapi.h>
#include <Lmcons.h>
#pragma comment(lib, "Shell32.lib")

int fs_utils::executeCommand(const char *cmd, const char *args)
{
  SHELLEXECUTEINFOA info = { 0 };
  info.cbSize = sizeof(SHELLEXECUTEINFOA);
  info.fMask = SEE_MASK_NOCLOSEPROCESS;
  info.hwnd = NULL;
  info.lpVerb = NULL;
  info.lpFile = cmd;
  info.lpParameters = args;
  info.lpDirectory = NULL;
  info.nShow = SW_SHOW;
  info.hInstApp = NULL;

  ShellExecuteEx(&info);

  WaitForSingleObject(info.hProcess, INFINITE);
  CloseHandle(info.hProcess);

  DWORD exit_code = 0;
  GetExitCodeProcess(info.hProcess, &exit_code);
  return exit_code;
}

