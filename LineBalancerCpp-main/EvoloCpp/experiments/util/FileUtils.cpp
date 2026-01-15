#include <FileUtils.h>

/*
* Checks if a path exists and if it is a file or a folder
* Returns: -1 for error; 0 for path doesn't exist; 1 for path is a folder; 2 for path is a file
*/
int FileUtils::exists_path(const char* path) {
	int result = -1;
	struct stat statbuf;
	if (stat(path, &statbuf) != -1) {
		if (S_ISDIR(statbuf.st_mode)) {
			return 1;
		}
		else {
			return 2;
		}
	}
	else {
		return 0;
	}
	return result;
}
/*
* Creates a directory in the specified path
*/
int FileUtils::create_directory(std::string path) {
	int result;
	std::cout << "Creating directory: " << path << std::endl;
	if (path.size() > 512) {
		result = 1;
	}
	else {
		for (int i = 0; i <= path.size(); i++)
			if (path[i] == '/' || i == path.size() - 1) {
				std::string path2 = path.substr(0, i + 1);
#ifdef WINDOWS
				result = _mkdir(path2.c_str());
#else
				res = mkdir(path2.c_str(), S_IRWXU | S_IRWXG | S_IRWXO);
#endif
			}
	}
	return result;
}
