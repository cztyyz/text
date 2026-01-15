#ifndef __RunExperiment__
#define __RunExperiment__
#include <map>
#include <string>
#include <vector>
#include <iostream>
#include <mutex>
#include <stdlib.h>
#include <stddef.h>
#include <sys/stat.h>
#include "Problem.h"
#include "Algorithm.h"
#include "ExperimentExecution.h"
#include "FileUtils.h"
#include "InputOutput.h"
class ExperimentExecution;
class RunExperiment {
private:
	int num_of_runs_;
	std::string experiment_name_;
	std::vector<std::string>algorithm_name_list_;
	std::vector<std::string>problem_name_list_;
	int thread_index_;
	std::mutex* mutex_;
	std::string experiment_base_directory_;
	std::string pareto_front_directory_;

	std::string latex_directory_;
	std::string r_directory_;		
public:
	ExperimentExecution* experiment_execution_;
	int id_;
	int number_of_threads_;
	int number_of_problems_;
	RunExperiment(ExperimentExecution* experiment, int id, int number_of_threads, int number_of_problems, int thread_index, std::mutex* mtx);
	void run();
};
#endif