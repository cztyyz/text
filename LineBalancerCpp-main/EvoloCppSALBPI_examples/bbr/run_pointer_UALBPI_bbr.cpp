#include "InputOutput.h"
#include "pointer_UALBPI_bbr.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name) {
	PointerUALBPIBbrBaseProblem* problem = new PointerUALBPIBbrBaseProblem(file_path, problem_name);
	PointerUALBPIBbrBase* branch_and_bound = new PointerUALBPIBbrBase(problem, 180);
	branch_and_bound->run_branch_bound_and_remember();
	//branch_and_bound->run_beam_search_with_hoffman_initilization();
	delete branch_and_bound;
	branch_and_bound = NULL;
	problem = NULL;
}

int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 1050);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"BBR","BS",
	};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int algorithm_index = 0; algorithm_index < algorithm_name_list.size(); algorithm_index++) {
			for (int num_run = 0; num_run < num_of_runs; num_run++) {
				select_and_run_algorithm(algorithm_name_list[algorithm_index], file_path, problem_name_list[problem_index]);
			}
		}
	}
}


