#include "PointerOperator.h"
#include "Solution.h"
#include "Problem.h"
#include "Operator.h"
#include "Comparator.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Selection.h"
#include "Algorithm.h"
#include "InputOutput.h"

#include "StochasticALBPI_problems.h"
#include "StochasticALBPI_heuristic.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int variance_type, double z_alpha, int num_run) {
	Problem* problem;

	/*
	* Heuristic methods
	*/
	if (algorithm_name == "LongestOperationTime") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->longest_operation_time_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "ShortestOperationTime") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->shortest_operation_time_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumTotalNumberOfSuccessors") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->maximum_total_number_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MinimumTotalNumberOfSuccessors") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->minimum_total_number_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumTotalOperationTimeOfSuccessors") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->maximum_total_operation_time_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MinimumTotalOperationTimeOfSuccessors") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->minimum_total_operation_time_of_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumRankedPositionalWeight") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->maximum_ranked_positional_weight_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumAverageRankedPositionalWeight") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->maximum_average_ranked_positional_weight_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "MaximumWeightedOperationTimeAndSuccessors") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPISimpleHeuristic* StochasticALBPI_simple_heuristic = new StochasticALBPISimpleHeuristic(problem);
		Solution* solution = StochasticALBPI_simple_heuristic->maximum_weighted_operation_time_and_successors_heuristic();
		std::cout << solution->objectives_[0] << std::endl;
	}
	if (algorithm_name == "ModifiedHoffman") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		StochasticALBPIHoffmanHeuristic* StochasticALBPI_hoffman_heuristic = new StochasticALBPIHoffmanHeuristic(problem);
		Solution* solution = StochasticALBPI_hoffman_heuristic->modified_hoffman();
		std::cout << solution->objectives_[0] << std::endl;
	}

}

int main(int argc, char** argv) {
	std::string file_path = "F:/Benchmarks/ALBPInstances/Stochastic_ALBPI/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		//"LongestOperationTime","ShortestOperationTime","MaximumTotalNumberOfSuccessors",
		//"MinimumTotalNumberOfSuccessors","MaximumTotalOperationTimeOfSuccessors",
		//"MinimumTotalOperationTimeOfSuccessors","MaximumRankedPositionalWeight",
		//"MaximumAverageRankedPositionalWeight","MaximumWeightedOperationTimeAndSuccessors",
		"ModifiedHoffman",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int type = 0; type < 6; type++) {
				for (int num_run = 0; num_run < num_of_runs; num_run++) {
					int variance_type;
					double z_alpha;
					if (type == 0) { variance_type = 1; z_alpha = 1.28; }
					if (type == 1) { variance_type = 1; z_alpha = 1.645; }
					if (type == 2) { variance_type = 1; z_alpha = 1.96; }
					if (type == 3) { variance_type = 2; z_alpha = 1.28; }
					if (type == 4) { variance_type = 2; z_alpha = 1.645; }
					if (type == 5) { variance_type = 2; z_alpha = 1.96; }
					select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index], variance_type, z_alpha, num_run);
				}
			}
		}
	}
}
