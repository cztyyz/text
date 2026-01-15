#ifndef __FileUtils__
#define __FileUtils__
#ifdef WIN32
#define WINDOWS
#elif WIN64
#define WINDOWS
#endif
#ifdef WINDOWS
#include <direct.h>
#define _CRT_INTERNAL_NONSTDC_NAMES 1
#include <sys/stat.h>
#if !defined(S_ISREG) && defined(S_IFMT) && defined(S_IFREG)
#define S_ISREG(m) (((m) & S_IFMT) == S_IFREG)
#endif
#if !defined(S_ISDIR) && defined(S_IFMT) && defined(S_IFDIR)
#define S_ISDIR(m) (((m) & S_IFMT) == S_IFDIR)
#endif
#endif
#include <string>
#include <iostream>
#include <sys/stat.h>
class FileUtils {
public:
	static int exists_path(const char* path);
	static int create_directory(std::string path);
};
#endif