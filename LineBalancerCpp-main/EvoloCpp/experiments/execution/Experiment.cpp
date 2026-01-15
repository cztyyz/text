#include "Experiment.h"

Experiment::Experiment() {
}
void Experiment::check_experiment_directory() {
	int result = FileUtils::exists_path(experiment_base_directory_.c_str());
	switch (result) {
	case 0:
		std::cout << "Experiment directory does NOT exist. Creating" << std::endl;
		if (FileUtils::create_directory(experiment_base_directory_) == -1) {
			std::cout << "Error creating directory" << std::endl;
			exit(-1);
		}
		break;
	case 1:
		std::cout << "Experiment directory exists." << std::endl;
		std::cout << "Experiment directory is a directory" << std::endl;
		break;
	case 2:
		std::cout << "Experiment directory exists." << std::endl;
		std::cout << "Experiment directory is not a directory. Deleting file and creating directory" << std::endl;
		if (remove(experiment_base_directory_.c_str()) != 0) {
			std::cout << "Error deleting file." << std::endl;
			exit(-1);
		}
		else {
			std::cout << "File successfully deleted." << std::endl;
		}
		if (FileUtils::create_directory(experiment_base_directory_) == -1) {
			std::cout << "Error creating directory" << std::endl;
			exit(-1);
		}
		break;
	case -1:
		std::cout << "Error checking experiment directory" << std::endl;
		exit(-1);
	}
}
void Experiment::reset_file(std::string file) {
	int result = FileUtils::exists_path(file.c_str());
	switch (result) {
	case 0:
		std::cout << "File (" << file << ") does NOT exist." << std::endl;
		break;
	case 1:
		std::cout << "File (" << file << ") exists." << std::endl;
		std::cout << "File (" << file << ") is a directory. Deleting directory." << std::endl;
		if (remove(file.c_str()) != 0) {
			std::cout << "Error deleting directory." << std::endl;
			exit(-1);
		}
		else {
			std::cout << "Directory successfully deleted." << std::endl;
		}
		break;
	case 2:
		std::cout << "File (" << file << ") exists." << std::endl;
		std::cout << "File (" << file << ") is a file. Deleting file." << std::endl;
		if (remove(file.c_str()) != 0) {
			std::cout << "Error deleting file." << std::endl;
			exit(-1);
		}
		else {
			std::cout << "File successfully deleted." << std::endl;
		}
		break;
	case -1:
		std::cout << "Error checking file (" << file << ")" << std::endl;
		exit(-1);
	}
}