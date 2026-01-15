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
#include "StochasticALBPI_Model.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int variance_type, double z_alpha, int num_run) {
	Problem* problem;	
	Algorithm* algorithm;	
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 10000;

	// Mathematical models
	if (algorithm_name == "StochasticUALBPIMPModelLinearApproach") {
		problem = new PermutationStochasticUALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticUALBPIMPModelLinearApproach(problem);
	}
	if (algorithm_name == "StochasticUALBPIMPModelPureLinearTransformation") {
		problem = new PermutationStochasticUALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticUALBPIMPModelPureLinearTransformation(problem,30);
	}
	if (algorithm_name == "StochasticUALBPICPModel") {
		problem = new PermutationStochasticUALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticUALBPICPModel(problem,30);
	}
	if (algorithm_name == "StochasticUALBPIMIPModel") {
		problem = new PermutationStochasticUALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticUALBPIMIPModel(problem,30);
	}

	algorithm->algorithm_name_ = algorithm_name;
	problem->problem_name_ = problem_name;
	algorithm->run();

	delete algorithm;
	algorithm = NULL;
	problem = NULL;
}

int main(int argc, char** argv) {
	std::string file_path = "F:/Benchmarks/ALBPInstances/Stochastic_UALBPI/all-size instances/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 50);
	//problem_name_list.erase(problem_name_list.begin() + 1, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		//"StochasticUALBPIMPModelLinearApproach", 
		//"StochasticUALBPIMPModelPureLinearTransformation",
		"StochasticUALBPICPModel",
		//"StochasticUALBPIMIPModel",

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
