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

#include "RS.h"
#include "HC.h"
#include "PermutationILS.h"
#include "LS.h"
#include "SA.h"
#include "SALBPISA.h"
#include "PermutationTS.h"
#include "SALBPITS.h"
#include "VNS.h"

#include "ABC.h"
#include "BA.h"
#include "CS.h"
#include "ES.h"
#include "GA.h"
#include "MA.h"
#include "MBO.h"
#include "PSO.h"
#include "SALBPIRS.h"
#include "SALBPIACO.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int num_run) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 10;
	double max_seconds = 1;

	// Local search algorithms
	if (algorithm_name == "RSBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		algorithm = new RSBase(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SALBPIRandSearch") {
		problem = new PermutationSALBPI(file_path, problem_name);
		algorithm = new SALBPIRandSearch(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SALBPIRandomPriority") {
		problem = new PermutationSALBPI(file_path, problem_name);
		algorithm = new SALBPIRandomPriority(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "HCBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new HCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "LAHCBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new LAHCBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "LSBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new LSBase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SABase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new SABase(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "RSA") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new RSA(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "VNSBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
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
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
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
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new PermutationIG(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "PermutationILS") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new PermutationILS(problem,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SALBPIIntergerSA") {
		problem = new PermutationSALBPI(file_path, problem_name);
		algorithm = new SALBPIIntergerSA(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "PermutationTS") {
		problem = new PermutationSALBPI(file_path, problem_name);
		PermutationTS* TSalgorithm = new PermutationTS(problem,
			new StoppingByEvaluations(max_evaluations)
		);
		TSalgorithm->tabu_length_ = 40;
		TSalgorithm->neighbor_size_ = 40;
		TSalgorithm->offspring_population_size_ = TSalgorithm->neighbor_size_;
		algorithm = TSalgorithm;
	}
	if (algorithm_name == "SALBPIIntergerTS") {
		problem = new PermutationSALBPI(file_path, problem_name);
		algorithm = new SALBPIIntergerTS(problem,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	// Population-based algorithms
	if (algorithm_name == "ABCBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		ABCBase* ABCalgorithm = new ABCBase(problem, 120,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		ABCalgorithm->scout_time_ = 80;
		algorithm = ABCalgorithm;
	}
	if (algorithm_name == "ABC1") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new ABC1(problem, 80,
			new RouletteWheelSelection(),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "ABC2") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new ABC2(problem, 60,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IABC") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new IABC(problem, 20,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "BABase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		BABase* BAalgorithm = new BABase(problem, 40,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		BAalgorithm->num_of_elite_bees_ = 2;
		BAalgorithm->num_of_selected_bees_ = 9;
		BAalgorithm->neighbor_size_of_elite_bee_ = 5;
		BAalgorithm->neighbor_size_of_selected_bee_ = 1;
		algorithm = BAalgorithm;
	}
	if (algorithm_name == "IBA") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new IBA(problem, 40,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "CSBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		CSBase* CSalgorithm = new CSBase(problem, 120,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		CSalgorithm->abandon_rate_ = 0.2;
		algorithm = CSalgorithm;
	}
	if (algorithm_name == "DCS") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		DCS* CSalgorithm = new DCS(problem, 200,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		CSalgorithm->abandon_rate_ = 0.2;
		algorithm = CSalgorithm;
	}
	if (algorithm_name == "ICS") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		ICS* CSalgorithm = new ICS(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		CSalgorithm->abandon_rate_ = 0.1;
		CSalgorithm->neighbour_size_ = 10;
		CSalgorithm->local_search_probability_ = 0.1;
		CSalgorithm->scout_time_ = 10;
		algorithm = CSalgorithm;
	}
	if (algorithm_name == "ESBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new ESBase(problem, 80, 40,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			true,
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "GABase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 0.6;
		algorithm = new GABase(problem, 200, 200,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "GA_steady_state") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 0.6;
		algorithm = new GABase(problem, 100, 1,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		algorithm->algorithm_name_ = "Steady_state genetic algorithm";
	}
	if (algorithm_name == "GAElite") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 0.6;
		algorithm = new GAElite(problem, 100, 80,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "IGA") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 0.6;
		algorithm = new IGA(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "MABase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 0.6;
		algorithm = new MABase(problem, 200, 200,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "MBOBase") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		MBOBase* MBOalgorithm = new MBOBase(problem, 201,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		MBOalgorithm->para_k_ = 9;
		MBOalgorithm->para_x_ = 4;
		MBOalgorithm->para_m_ = 10;
		algorithm = MBOalgorithm;
	}
	if (algorithm_name == "IMBO") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		IMBO* MBOalgorithm = new IMBO(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		MBOalgorithm->para_k_ = 5;
		MBOalgorithm->para_x_ = 2;
		MBOalgorithm->para_m_ = 10;
		MBOalgorithm->scout_time_ = 120;
		algorithm = MBOalgorithm;
	}
	if (algorithm_name == "MBOSA") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		MBOSA* MBOalgorithm = new MBOSA(problem, 5,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
		MBOalgorithm->para_k_ = 3;
		MBOalgorithm->para_x_ = 1;
		MBOalgorithm->para_m_ = 20;
		MBOalgorithm->temperature_start_ = 1.0;
		MBOalgorithm->minimum_temperature_ = 0.000001;
		MBOalgorithm->cooling_rate_ = 0.95;
		algorithm = MBOalgorithm;
	}
	if (algorithm_name == "DiscretePSO") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double crossover_probability = 1.0;
		double mutation_probability = 1.0;
		algorithm = new DiscretePSO(problem, 120,
			new PermutationOrderCrossover(crossover_probability),
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	if (algorithm_name == "SAPopulation") {
		problem = new PermutationSALBPI(file_path, problem_name);
		double mutation_probability = 1.0;
		algorithm = new SAPopulation(problem, 100,
			new FloatPermutationIntegerSwapMutation(mutation_probability),
			new StoppingByEvaluations(max_evaluations)
		);
	}
	// Ant colony algorithms
	if (algorithm_name == "SALBPIPermutationACO") {
		problem = new AntSALBPI(file_path, problem_name);
		SALBPIPermutationACO* ACOalgorithm = new SALBPIPermutationACO(problem, 160,
			new StoppingByEvaluations(max_evaluations)
		);
		ACOalgorithm->t0_ = 10.0;
		ACOalgorithm->Q_ = 100;
		ACOalgorithm->rho_ = 0.05;
		algorithm = ACOalgorithm;
	}
	if (algorithm_name == "SALBPIIntergerACO") {
		problem = new AntSALBPI(file_path, problem_name);
		algorithm = new SALBPIIntergerACO(problem, 160,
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
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 1050);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"RSBase",
		//"PermutationTS1","PermutationTS2","PermutationTS3","PermutationTS4","PermutationTS5",
		//"PermutationTS6","PermutationTS7","PermutationTS8","PermutationTS9",
		/*"RSBase","SALBPIRandSearch", "SALBPIRandomPriority","HCBase","LAHCBase","LSBase","SABase","RSA","VNSBase", "VNSSA",
		"PermutationIG", "PermutationILS","SALBPIIntergerSA","PermutationTS","SALBPIIntergerTS",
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
