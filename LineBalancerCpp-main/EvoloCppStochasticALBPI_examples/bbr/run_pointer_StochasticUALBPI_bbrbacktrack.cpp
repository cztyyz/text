#include "pointer_StochasticUALBPI_bbrbacktrack.h"
#include "InputOutput.h"
void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name, int variance_type, double z_alpha) {
	PointerStochasticUALBPIBbrbacktrackBaseProblem* problem = new PointerStochasticUALBPIBbrbacktrackBaseProblem(file_path, problem_name, variance_type, z_alpha);
	PointerStochasticUALBPIBbrbacktrackBase* branch_and_bound = new PointerStochasticUALBPIBbrbacktrackBase(problem,300);
	branch_and_bound->run_branch_bound_and_remember();
	//branch_and_bound->run_beam_search_with_hoffman_initilization();
	branch_and_bound->generate_quality_indicators();
	delete branch_and_bound;
	//branch_and_bound = NULL;
	//problem = NULL;
}

int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/Stochastic_UALBPI/test instances/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);

	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 5);
	//problem_name_list.erase(problem_name_list.begin() + 1, problem_name_list.end());
	/*for (int i = 0; i < problem_name_list.size(); i++) {
		std::cout << problem_name_list[i] << std::endl;
	}*/
	std::vector<std::string>algorithm_name_list = {
		"BBR"//"BS",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int type = 5; type < 6; type++) {
				for (int num_run = 0; num_run < num_of_runs; num_run++) {
					int variance_type;
					double z_alpha;
					if (type == 0) { variance_type = 1; z_alpha = 1.28; }
					if (type == 1) { variance_type = 1; z_alpha = 1.645; }
					if (type == 2) { variance_type = 1; z_alpha = 1.96; }
					if (type == 3) { variance_type = 2; z_alpha = 1.28; }
					if (type == 4) { variance_type = 2; z_alpha = 1.645; }
					if (type == 5) { variance_type = 2; z_alpha = 1.96; }
					select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index], variance_type, z_alpha);
				}
			}
		}
	}
}