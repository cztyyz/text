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
#include "RS.h"
#include "HC.h"
#include "PermutationILS.h"
#include "LS.h"
#include "SA.h"
#include "PermutationTS.h"
#include "VNS.h"
#include "ABC.h"
#include "StochasticALBPIACO.h"
#include "BA.h"
#include "CS.h"
#include "ES.h"
#include "GA.h"
#include "MA.h"
#include "MBO.h"
#include "PSO.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int variance_type, double z_alpha, int num_run) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 10000;

	// Local search algorithms
	if (algorithm_name == "RSBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new RSBase(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "HCBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new HCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "LAHCBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new LAHCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "LSBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new LSBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SABase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new SABase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "RSA") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new RSA(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "VNSBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSBase(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPermutationIntegerInversionMutation(mutation_probability),
			},
			new StoppingByEvaluations(max_evaluations)
			);
	}
	if (algorithm_name == "VNSSA") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSSA(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPermutationIntegerInversionMutation(mutation_probability),
			},
			new StoppingByEvaluations(max_evaluations)
			);
	}
	if (algorithm_name == "PermutationIG") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new PermutationIG(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "PermutationILS") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new PermutationILS(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "PermutationTS") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new PermutationTS(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	// Population-based algorithms
	if (algorithm_name == "ABCBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new ABCBase(problem, 100,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "ABC1") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC1(problem, 100,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "ABC2") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC2(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IABC") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IABC(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "BABase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new BABase(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IBA") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IBA(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "CSBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new CSBase(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "DCS") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new DCS(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "ICS") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ICS(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "ESBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new ESBase(problem, 100, 10,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			true,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "GABase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GABase(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "GA_steady_state") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GABase(problem, 100, 1,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		algorithm->algorithm_name_ = "Steady_state genetic algorithm";
	}
	if (algorithm_name == "GAElite") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GAElite(problem, 100, 80,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IGA") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new IGA(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "MABase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new MABase(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "MBOBase") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new MBOBase(problem, 121,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IMBO") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new IMBO(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "MBOSA") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new MBOSA(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "DiscretePSO") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new DiscretePSO(problem, 100,
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SAPopulation") {
		problem = new PermutationStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		double mutation_probability = 1.0;
		algorithm = new SAPopulation(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	// Ant colony algorithms
	if (algorithm_name == "StochasticALBPIPermutationACO") {
		problem = new AntStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticALBPIPermutationACO(problem, 100,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "StochasticALBPIIntergerACO") {
		problem = new AntStochasticALBPI(file_path, problem_name, variance_type, z_alpha);
		algorithm = new StochasticALBPIIntergerACO(problem, 100,
			new StoppingByEvaluations(max_evaluations)
		);
	}

	algorithm->algorithm_name_ = algorithm_name;
	problem->problem_name_ = problem_name;
	algorithm->run();
	std::vector<Solution*>result_solutions = algorithm->get_result();
	std::cout << "Total execution time: " << algorithm->total_computing_time_ << "s" << std::endl;
	std::cout << "The best result is: " << result_solutions[0]->objectives_[0] << std::endl;
	print_variables_to_file(result_solutions, "VAR");
	print_objectives_to_file(result_solutions, "FUN");
	result_solutions.clear();

	std::string output_path = "F:/QualityIndicatorSummary";
	//output_path = output_path + algorithm->algorithm_name_.c_str();
	output_path.append(".txt");
	FILE* fs;
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	std::string indicator_name = "Fit";
	fprintf(fs, "%s\t%s\t%s\t", algorithm_name.c_str(), problem_name.c_str(), indicator_name.c_str());
	for (int i = 0; i < algorithm->get_result()[0]->number_of_objectives_; i++) {
		fprintf(fs, "%.2f\t", algorithm->get_result()[0]->objectives_[i]);
	}
	fprintf(fs, "%.2f\n", algorithm->total_computing_time_);
	fclose(fs);

	delete algorithm;
	algorithm = NULL;
	problem = NULL;
}

int main(int argc, char** argv) {
	std::string file_path = "F:/Benchmarks/ALBPInstances/Stochastic_ALBPI/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"RSBase","HCBase","LAHCBase","LSBase","SABase","RSA","VNSBase", "VNSSA",
		"PermutationIG", "PermutationILS","PermutationTS",
		"ABCBase","ABC1","ABC2", "IABC", "BABase","IBA","CSBase","DCS","ICS","ESBase",
		"GABase","GA_steady_state","GAElite","IGA","MABase","MBOBase","IMBO","MBOSA","DiscretePSO","SAPopulation",
		"StochasticALBPIPermutationACO", "StochasticALBPIIntergerACO",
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
