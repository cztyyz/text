#include "InputOutput.h"
#include "pointer_SALBPI_bbr.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	double max_seconds = 900;

	if (algorithm_name == "BBR") {
		problem = new PointerSALBPIBbrBaseProblem(file_path, problem_name);
		algorithm = new PointerSALBPIBbr(problem, max_seconds);
	}
	if (algorithm_name == "BS") {
		problem = new PointerSALBPIBbrBaseProblem(file_path, problem_name);
		algorithm = new PointerSALBPIBS(problem, max_seconds);
	}

	algorithm->algorithm_name_ = algorithm_name;
	problem->problem_name_ = problem_name;
	algorithm->run();
	std::vector<Solution*>result_solutions = algorithm->get_result();
	std::cout << "Total execution time: " << algorithm->total_computing_time_ << "s" << std::endl;
	//std::cout << "The best result is: " << result_solutions[0]->objectives_[0] << std::endl;
	print_variables_to_file(result_solutions, "VAR");
	print_objectives_to_file(result_solutions, "FUN");
	result_solutions.clear();

	delete algorithm;
	algorithm = NULL;
	problem = NULL;
}

int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 213);
	//problem_name_list.erase(problem_name_list.begin() + 1, problem_name_list.end());
	problem_name_list.erase(problem_name_list.begin() + 525, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"BBR",
		//"BS",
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