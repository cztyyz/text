#include "PointerOperator.h"
#include "Solution.h"
#include "Problem.h"
#include <SALBPI_problems.h>
#include "Operator.h"
#include "Comparator.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Selection.h"
#include "Algorithm.h"
#include "InputOutput.h"

#include <SALBPI_heuristic.h>

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int num_run) {
	Problem* problem;
	/*
	* Heuristic methods
	*/
	clock_t start_computing_time;
	double total_computing_time_;
	Solution* solution;
	start_computing_time = clock();
	if (algorithm_name == "LongestOperationTime") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->longest_operation_time_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "ShortestOperationTime") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->shortest_operation_time_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumTotalNumberOfSuccessors") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->maximum_total_number_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MinimumTotalNumberOfSuccessors") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->minimum_total_number_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumTotalOperationTimeOfSuccessors") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->maximum_total_operation_time_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MinimumTotalOperationTimeOfSuccessors") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->minimum_total_operation_time_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumRankedPositionalWeight") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->maximum_ranked_positional_weight_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumAverageRankedPositionalWeight") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->maximum_average_ranked_positional_weight_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumWeightedOperationTimeAndSuccessors") {
		problem = new PermutationSALBPI(file_path, problem_name);
		SALBPISimpleHeuristic* SALBPI_simple_heuristic = new SALBPISimpleHeuristic(problem);
		solution = SALBPI_simple_heuristic->maximum_weighted_operation_time_and_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	total_computing_time_ = (double)(clock() - start_computing_time) / 1000.0;

	std::string output_path = "F:/QualityIndicatorSummary";
	output_path = output_path + algorithm_name.c_str();
	output_path.append(".txt");
	FILE* fs;
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	std::string indicator_name = "Fit";
	fprintf(fs, "%s\t%s\t%s\t", algorithm_name.c_str(), problem_name.c_str(), indicator_name.c_str());
	fprintf(fs, "%.2f\t%.8f\t", solution->objectives_[0], total_computing_time_);
	fprintf(fs, "\n");
	fclose(fs);
}

int main(int argc, char** argv) {
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"LongestOperationTime",
		"ShortestOperationTime",
		"MaximumTotalNumberOfSuccessors",
		"MinimumTotalNumberOfSuccessors",
		"MaximumTotalOperationTimeOfSuccessors",
		"MinimumTotalOperationTimeOfSuccessors",
		"MaximumRankedPositionalWeight",
		"MaximumAverageRankedPositionalWeight",
		"MaximumWeightedOperationTimeAndSuccessors",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int num_run = 0; num_run < num_of_runs; num_run++) {
				select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index], num_run);
			}
		}
	}
}
