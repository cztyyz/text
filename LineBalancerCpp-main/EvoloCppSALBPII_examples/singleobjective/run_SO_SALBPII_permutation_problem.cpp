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

#include "SALBPII_problems.h"
#include "RS.h"
#include "HC.h"
#include "PermutationILS.h"
#include "LS.h"
#include "SA.h"
#include "SALBPIISA.h"
#include "PermutationTS.h"
#include "SALBPIITS.h"
#include "VNS.h"
#include "ABC.h"
#include "SALBPIACO.h"
#include "BA.h"
#include "CS.h"
#include "ES.h"
#include "GA.h"
#include "MA.h"
#include "MBO.h"
#include "PSO.h"
#include "SALBPIRS.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int num_run) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 1000000;
	double max_seconds = 10;

	// Local search algorithms
	if (algorithm_name == "RSBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new RSBase(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SALBPIRandSearch") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new SALBPIRandSearch(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SALBPIRandomPriority") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new SALBPIRandomPriority(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "HCBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new HCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "LAHCBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new LAHCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "LSBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new LSBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SABase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new SABase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "RSA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new RSA(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "VNSBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSBase(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPermutationIntegerInversionMutation(mutation_probability),
			},
			new StoppingByTime(max_seconds)
			);
	}
	if (algorithm_name == "VNSSA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSSA(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPermutationIntegerInversionMutation(mutation_probability),
			},
			new StoppingByTime(max_seconds)
			);
	}
	if (algorithm_name == "PermutationIG") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new PermutationIG(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PermutationILS") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new PermutationILS(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SALBPIIIntergerSA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new SALBPIIIntergerSA(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PermutationTS") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new PermutationTS(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SALBPIIIntergerTS") {
		problem = new PermutationSALBPII(file_path, problem_name);
		algorithm = new SALBPIIIntergerTS(problem,
			new StoppingByTime(max_seconds)
		);
	}
	// Population-based algorithms
	if (algorithm_name == "ABCBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new ABCBase(problem, 100,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ABC1") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC1(problem, 100,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ABC2") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC2(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IABC") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IABC(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "BABase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new BABase(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IBA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IBA(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "CSBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new CSBase(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "DCS") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new DCS(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ICS") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ICS(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ESBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new ESBase(problem, 100, 10,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			true,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GABase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GABase(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GA_steady_state") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GABase(problem, 100, 1,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
		algorithm->algorithm_name_ = "Steady_state genetic algorithm";
	}
	if (algorithm_name == "GAElite") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new GAElite(problem, 100, 80,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IGA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new IGA(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MABase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new MABase(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MBOBase") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new MBOBase(problem, 121,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IMBO") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new IMBO(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MBOSA") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_;
		algorithm = new MBOSA(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "DiscretePSO") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double crossover_probability = 0.9;
		double mutation_probability = 1.0;
		algorithm = new DiscretePSO(problem, 100,
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SAPopulation") {
		problem = new PermutationSALBPII(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new SAPopulation(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByTime(max_seconds)
		);
	}
	// Ant colony algorithms
	if (algorithm_name == "SALBPIPermutationACO") {
		problem = new AntSALBPII(file_path, problem_name);
		algorithm = new SALBPIPermutationACO(problem, 100,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SALBPIIntergerACO") {
		problem = new AntSALBPII(file_path, problem_name);
		algorithm = new SALBPIIntergerACO(problem, 100,
			new StoppingByTime(max_seconds)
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
	output_path = output_path + algorithm_name.c_str();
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
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP2_by_Scholl/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"RSBase",
		/*"RSBase","SALBPIRandSearch", "SALBPIRandomPriority","HCBase","LAHCBase","LSBase","SABase","RSA","VNSBase", "VNSSA",
		"PermutationIG", "PermutationILS","SALBPIIIntergerSA","PermutationTS","SALBPIIIntergerTS",
		"ABCBase","ABC1","ABC2", "IABC", "BABase","IBA","CSBase","DCS","ICS","ESBase",
		"GABase","GA_steady_state","GAElite","IGA","MABase","MBOBase","IMBO","MBOSA","DiscretePSO","SAPopulation",
		"SALBPIPermutationACO", "SALBPIIntergerACO",*/
	};
	int num_of_runs = 1;
	for (int num_run = 0; num_run < num_of_runs; num_run++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
				select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index], num_run);
			}
		}
	}
}
