#ifndef __METRICSUTIL__
#define __METRICSUTIL__
#include <string>
#include <vector>
#include <limits>
#include <iostream>
#include <cstdlib>
#include <fstream>
#include <sstream>
#include <io.h>
#include <math.h>
#include "Solution.h"
#include "Archive.h"
std::vector<std::vector<double>>read_front(std::string path);
std::vector<Solution*>read_non_dominated_solution_set(std::string path);
void read_non_dominated_solution_set(std::string path, NonDominatedSolutionsArchive* solution_set);
void print_objectives_to_file(std::vector<Solution*>solutions, std::string path);
void print_objectives_to_file(std::vector<Solution*>solutions, std::string path, bool append);
void print_variables_to_file(std::vector<Solution*>solutions, std::string file);
void print_variables_to_file(std::vector<Solution*>solutions, std::string file, bool append);
std::vector<std::vector<double>>write_objectives_to_matrix(std::vector<Solution*>solutions);
void getFiles(std::string path, std::vector<std::string>& file_name_list);
#endif