#include "PointerOperator.h"
#include "Solution.h"
#include "Problem.h"
#include "Operator.h"
#include "Selection.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "InputOutput.h"
#include "ProblemFactory.h"

#include "MOCHC.h"
#include "MOGAII.h"

void select_and_run_algorithm(std::string algorithm_name, std::string problem_name, int num_run) {
	Problem* problem;
	Algorithm* algorithm;	
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 1000;

	// Population-based algorithms
	if (algorithm_name == "MOCHC") {
		problem = ProblemFactory::get_problem((char*)problem_name.c_str());
		double crossover_probability = 1.0;
		double mutation_probability = 0.50;
		algorithm = new MOCHC(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new BinaryRealArrayHalfUniformCrossover(crossover_probability),
			new BitFlipMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		double initial_convergence_count = 0.25;
		double preserved_population = 0.05;
		int convergence_value = 3;
		algorithm->set_input_parameter("max_evaluations", &max_evaluations);
		algorithm->set_input_parameter("initial_convergence_count", &initial_convergence_count);
		algorithm->set_input_parameter("preserved_population", &preserved_population);
		algorithm->set_input_parameter("convergence_value", &convergence_value);
	}
	if (algorithm_name == "NSGAII") {
		problem = ProblemFactory::get_problem((char*)problem_name.c_str());
		double crossover_probability = 0.9;
		double mutation_probability = 1.0 / problem->get_number_of_bits();
		algorithm = new NSGAII(problem, 100, 100,
			new BinaryTournament2Selection({ new SolutionAttributeComparator("dominance_ranking", true), new SolutionAttributeComparator("crowding_distance", false) }),
			new BinaryRealArrayHalfUniformCrossover(crossover_probability),
			new BitFlipMutation(mutation_probability),
			new DominanceWithConstraintsComparator(),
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
		"ZDT5",
	};
	std::vector<std::string>algorithm_name_list = {
		"MOCHC","NSGAII",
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


