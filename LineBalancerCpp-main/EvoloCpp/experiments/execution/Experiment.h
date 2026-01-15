#ifndef __Experiment__
#define __Experiment__
#include <string>
#include <vector>
#include "FileUtils.h"
class Experiment {
public:
	std::string experiment_name_;
	std::vector<std::string>algorithm_name_list_;
	std::vector<std::string>problem_name_list_;
	std::string experiment_base_directory_;
	int num_of_runs_;
	bool is_single_objective_;
	Experiment();
	void check_experiment_directory();
	void reset_file(std::string file);
};
#endif