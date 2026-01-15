#include "InputOutput.h"

// This method reads a Pareto Front for a file.
std::vector<std::vector<double>>read_front(std::string path) {
	std::vector<std::vector<double>>front;
	std::ifstream in(path.c_str());
	if (!in) {
		std::cout << "Error trying to read Pareto Front file: " << path << std::endl;
		exit(-1);
	}
	std::string line;
	while (getline(in, line)) {
		std::vector<double>list;
		std::istringstream iss(line);
		while (iss) {
			std::string token;
			iss >> token;
			if (token.compare("") != 0) {
				list.push_back(atof(token.c_str()));
			}
		}
		front.push_back(list);
	}
	in.close();
	return front;
}
// Reads a set of non dominated solutions from a file
std::vector<Solution*>read_non_dominated_solution_set(std::string path) {
	std::ifstream in(path.c_str());
	if (!in) {
		std::cout << "Error trying to read non dominated solutions file: " << path << std::endl;
		exit(-1);
	}
	NonDominatedSolutionsArchive* solution_set = new NonDominatedSolutionsArchive();
	std::string line;
	while (getline(in, line)) {
		std::vector<double>list;
		std::istringstream iss(line);
		while (iss) {
			std::string token;
			iss >> token;
			if (token.compare("") != 0) {
				list.push_back(atof(token.c_str()));
			}
		}
		Solution* solution = new Solution(list.size());
		for (int i = 0; i < list.size(); i++) {
			solution->objectives_[i] = list[i];
		}
		solution_set->add(solution);
	}
	in.close();
	return solution_set->solution_list_;
}
// Reads a set of non dominated solutions from a file and store it in a existing non dominated solution set
void read_non_dominated_solution_set(std::string path, NonDominatedSolutionsArchive* solution_set) {
	std::ifstream in(path.c_str());
	if (!in) {
		std::cout << "Error trying to read non dominated solutions file: " << path << std::endl;
		exit(-1);
	}
	std::string line;
	while (getline(in, line)) {
		std::vector<double>list;
		std::istringstream iss(line);
		while (iss) {
			std::string token;
			iss >> token;
			if (token.compare("") != 0) {
				list.push_back(atof(token.c_str()));
			}
		}
		Solution* solution = new Solution(list.size());
		for (int i = 0; i < list.size(); i++) {
			solution->objectives_[i] = list[i];
		}
		solution_set->add(solution);
	}
	in.close();
}
void print_objectives_to_file(std::vector<Solution*>solutions, std::string file) {
	std::cout << "Objectives values have been written to file FUN" << std::endl;
	std::ofstream out(file.c_str());
	std::cout.setf(std::ios::fixed);
	for (int j = 0; j < solutions.size(); j++) {
		int number_of_objectives = solutions[j]->number_of_objectives_;
		for (int i = 0; i < number_of_objectives; i++) {
			out << solutions[j]->objectives_[i] << " ";
		}
		out << std::endl;
	}
	out.close();
}
void print_objectives_to_file(std::vector<Solution*>solutions, std::string file, bool append) {
	if (append) {
		std::cout << "Objectives values have been written to file FUN" << std::endl;
		std::fstream out(file.c_str(), std::ios::out | std::ios::app);
		std::cout.setf(std::ios::fixed);
		for (int j = 0; j < solutions.size(); j++) {
			int number_of_objectives = solutions[j]->number_of_objectives_;
			for (int i = 0; i < number_of_objectives; i++) {
				out << solutions[j]->objectives_[i] << " ";
			}
			out << std::endl;
		}
		out.close();
	}
	else {
		print_objectives_to_file(solutions, file);
	}
}
void print_variables_to_file(std::vector<Solution*>solutions, std::string file) {
	std::cout << "Variables values have been written to file VAR" << std::endl;
	std::ofstream out(file.c_str());
	for (int i = 0; i < solutions.size(); i++) {
		out << solutions[i]->to_string() << std::endl;
	}
	out.close();
}
void print_variables_to_file(std::vector<Solution*>solutions, std::string file, bool append) {
	if (append) {
		std::cout << "Variables values have been written to file VAR" << std::endl;
		std::fstream out(file.c_str(), std::ios::out | std::ios::app);
		for (int i = 0; i < solutions.size(); i++) {
			out << solutions[i]->to_string() << std::endl;
		}
		out.close();
	}
	else {
		print_variables_to_file(solutions, file);
	}
}
std::vector<std::vector<double>>write_objectives_to_matrix(std::vector<Solution*>solutions) {
	std::vector<std::vector<double>>objectives;
	for (int i = 0; i < solutions.size(); i++) {
		std::vector<double>list;
		for (int j = 0; j < solutions[0]->number_of_objectives_; j++) {
			list.push_back(solutions[i]->objectives_[j]);
		}
		objectives.push_back(list);
	}
	return objectives;
}
void getFiles(std::string path, std::vector<std::string>& file_name_list) {
	//文件句柄
	intptr_t hFile = 0;
	//文件信息
	struct _finddata_t fileinfo;
	std::string p;
	if ((hFile = _findfirst(p.assign(path).append("\\*").c_str(), &fileinfo)) != -1) {
		do {
			//如果是目录,迭代之; 如果不是,加入列表
			if ((fileinfo.attrib & _A_SUBDIR)) {
				if (strcmp(fileinfo.name, ".") != 0 && strcmp(fileinfo.name, "..") != 0) {
					getFiles(p.assign(path).append("\\").append(fileinfo.name), file_name_list);
				}
			}
			else {
				//file_name_list.push_back(p.assign(path).append("\\").append(fileinfo.name));
				file_name_list.push_back(fileinfo.name);
			}
		} while (_findnext(hFile, &fileinfo) == 0);
		_findclose(hFile);
	}
}