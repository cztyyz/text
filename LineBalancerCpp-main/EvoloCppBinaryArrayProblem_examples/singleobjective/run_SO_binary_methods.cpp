#include "PointerOperator.h"
#include "Solution.h"
#include "Problem.h"
#include "Mutation.h"
#include "Crossover.h"
#include "Selection.h"
#include "Algorithm.h"
#include "InputOutput.h"
#include "ProblemFactory.h"

#include "GA.h"

void select_and_run_algorithm(std::string algorithm_name, std::string problem_name, int num_run) {
	Problem* problem;
	Algorithm* algorithm;	
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 1000;

	// Population-based algorithms
	if (algorithm_name == "GABase") {
		problem = ProblemFactory::get_problem((char*)problem_name.c_str());
		double crossover_probability = 0.9;
		double mutation_probability = 1.0 / problem->get_number_of_bits();
		algorithm = new GABase(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new BinaryArraySinglePointCrossover(crossover_probability),
			new BitFlipMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}

	algorithm->algorithm_name_ = algorithm_name;
	problem->problem_name_ = problem_name;
	algorithm->run();
	std::vector<Solution*>result_solutions = algorithm->get_result();
	std::cout << "Total execution time: " << algorithm->total_computing_time_ << "s" << std::endl;
	print_variables_to_file(result_solutions, "VAR");
	print_objectives_to_file(result_solutions, "FUN");
	result_solutions.clear();

	delete algorithm;
	algorithm = NULL;
	problem = NULL;
}
int main(int argc, char** argv) {
	std::vector<std::string>problem_name_list{
		"OneMax",
	};
	std::vector<std::string>algorithm_name_list = {
		"GABase",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int num_run = 0; num_run < num_of_runs; num_run++) {
				select_and_run_algorithm(algorithm_name_list[algorithm_index], problem_name_list[problem_index], num_run);
			}
		}
	}
}
