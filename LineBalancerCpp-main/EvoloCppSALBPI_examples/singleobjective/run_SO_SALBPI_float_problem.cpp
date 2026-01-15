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
#include "LS.h"
#include "SA.h"
#include "VNS.h"

#include "ABC.h"
#include "AOA.h"
#include "BA.h"
#include "CMAES.h"
#include "CS.h"
#include "DE.h"
#include "ES.h"
#include "GA.h"
#include "GWO.h"
#include "JAYA.h"
#include "MA.h"
#include "MBO.h"
#include "MFO.h"
#include "NMRA.h"
#include "PSO.h"
#include "SCA.h"
#include "SSO.h"
#include "TLBO.h"
#include "WOA.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int num_run) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 100000;
	double max_seconds = 180;

	// Local search algorithms
	if (algorithm_name == "RSBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new RSBase(problem,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "HCBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new HCBase(problem,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "LAHCBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new LAHCBase(problem,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "LSBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new LSBase(problem,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new SABase(problem,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "RSA") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new RSA(problem,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "VNSBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSBase(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPolynomialMutation(mutation_probability, mutation_distribution_index)
			},
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "VNSSA") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new VNSSA(problem,
			{
				new FloatPermutationIntegerSwapMutation(mutation_probability),
				new FloatPermutationIntegerInsertionMutation(mutation_probability),
				new FloatPolynomialMutation(mutation_probability, mutation_distribution_index)
			},
			new StoppingByTime(max_seconds)
		);
	}
	// Population-based algorithms
	if (algorithm_name == "ABCBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		ABCBase* ABCalgorithm = new ABCBase(problem, 120,
			new RouletteWheelSelection(),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		ABCalgorithm->scout_time_ = 120;
		algorithm = ABCalgorithm;
	}
	if (algorithm_name == "ABC1") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC1(problem, 60,
			new RouletteWheelSelection(),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ABC2") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ABC2(problem, 60,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IABC") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IABC(problem, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "AOABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new AOABase(problem, 120,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "BABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new BABase(problem, 40,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IBA") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		IBA* BAalgorithm = new IBA(problem, 40,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		BAalgorithm->num_of_elite_bees_ = 3;
		BAalgorithm->num_of_selected_bees_ = 9;
		BAalgorithm->neighbor_size_of_elite_bee_ = 5;
		BAalgorithm->neighbor_size_of_selected_bee_ = 1;
		BAalgorithm->scout_time_ = 10;
		BAalgorithm->neighbour_size_ = 10;
		algorithm = BAalgorithm;
	}
	if (algorithm_name == "CSBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		CSBase* CSalgorithm = new CSBase(problem, 120,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		CSalgorithm->abandon_rate_ = 0.2;
		algorithm = CSalgorithm;
	}
	if (algorithm_name == "DCS") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new DCS(problem, 100,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ICS") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		ICS* CSalgorithm = new ICS(problem, 60,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		CSalgorithm->abandon_rate_ = 0.1;
		CSalgorithm->neighbour_size_ = 10;
		CSalgorithm->local_search_probability_ = 0.1;
		CSalgorithm->scout_time_ = 10;
		algorithm = CSalgorithm;
	}
	if (algorithm_name == "DEBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double CR = 0.5, F = 0.5, K = 0.5;
		std::string DE_Variant = "rand/1/bin";
		algorithm = new DEBase(problem, 80,
			new DifferentialEvolutionSelection(),
			new FloatDifferentialEvolutionCrossover(CR, F, K, DE_Variant),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "ESBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new ESBase(problem, 200, 40,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			true,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double crossover_probability = 1.0, crossover_distribution_index = 20.0;
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new GABase(problem, 200, 200,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatSimulatedBinaryCrossover(crossover_probability, crossover_distribution_index),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GA_steady_state") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double crossover_probability = 0.8, crossover_distribution_index = 20.0;
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new GABase(problem, 100, 1,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatSimulatedBinaryCrossover(crossover_probability, crossover_distribution_index),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		algorithm->algorithm_name_ = "Steady_state genetic algorithm";
	}
	if (algorithm_name == "GAElite") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double crossover_probability = 0.8, crossover_distribution_index = 20.0;
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new GAElite(problem, 100, 80,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatSimulatedBinaryCrossover(crossover_probability, crossover_distribution_index),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "IGA") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double crossover_probability = 0.8, crossover_distribution_index = 20.0;
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IGA(problem, 100, 100,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatSimulatedBinaryCrossover(crossover_probability, crossover_distribution_index),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GWOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new GWOBase(problem, 160,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "GWORW") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new GWORW(problem, 160,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "JAYABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new JAYABase(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double crossover_probability = 1.0, crossover_distribution_index = 20.0;
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new MABase(problem, 200, 200,
			new BinaryTournamentSelection(new DominanceWithConstraintsComparator()),
			new FloatSimulatedBinaryCrossover(crossover_probability, crossover_distribution_index),
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MBOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		MBOBase* MBOalgorithm = new MBOBase(problem, 201,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
		MBOalgorithm->para_k_ = 9;
		MBOalgorithm->para_x_ = 4;
		MBOalgorithm->para_m_ = 10;
		algorithm = MBOalgorithm;
	}
	if (algorithm_name == "IMBO") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new IMBO(problem, 5,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MBOSA") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new MBOSA(problem, 5,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "MFOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new MFOBase(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "NMRABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new NMRABase(problem, 160,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PSOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new PSOBase(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PSO2007") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new PSO2007(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PSO2011") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		int number_of_particles_to_inform = 3;
		algorithm = new PSO2011(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "PSOPhasor") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new PSOPhasor(problem, 100,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SAPopulation") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		double mutation_probability = 1.0 / problem->number_of_variables_, mutation_distribution_index = 20.0;
		algorithm = new SAPopulation(problem, 100,
			new FloatPolynomialMutation(mutation_probability, mutation_distribution_index),
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SCABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new SCABase(problem, 120,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "SSOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new SSOBase(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "TLBOBase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new TLBOBase(problem, 200,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "WOABase") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new WOABase(problem, 120,
			new StoppingByTime(max_seconds)
		);
	}
	if (algorithm_name == "WOAHI") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new WOAHI(problem, 100,
			new StoppingByTime(max_seconds)
		);
	}

	if (algorithm_name == "CMAES") {
		problem = new PointerFloatSALBPI(file_path, problem_name);
		algorithm = new CMAES(problem, 100,
			new StoppingByTime(max_seconds)
		);
		algorithm->set_input_parameter("max_evaluations", &max_evaluations);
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
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"MABase",
		/*"RSBase","HCBase","LAHCBase","LSBase","SABase","RSA","VNSBase", "VNSSA",
		"ABCBase","ABC1","ABC2","IABC","AOABase","BABase","IBA", "CSBase","DCS","ICS",
		"DEBase", "ESBase","GABase","GA_steady_state","GAElite","IGA",
		"GWOBase","GWORW","JAYABase","MABase","MBOBase","IMBO","MBOSA","MFOBase","NMRABase",
		"PSOBase","PSO2007","PSO2011","PSOPhasor",
		"SAPopulation","SCABase","SSOBase","TLBOBase","WOABase","WOAHI",*/
		//"CMAES", 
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
