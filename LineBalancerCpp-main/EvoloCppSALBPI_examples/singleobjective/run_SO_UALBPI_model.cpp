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

#include "SALBPI_Model.h"

void select_and_run_algorithm(std::string algorithm_name, std::string file_path, std::string problem_name) {
	Problem* problem;
	Algorithm* algorithm;	
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	int max_evaluations = 10000;

	// Mathematical models
	if (algorithm_name == "MPModel1") {
		problem = new PermutationUALBPI(file_path, problem_name);
		algorithm = new UALBPIMPModel1(problem);
	}
	if (algorithm_name == "MPModel2") {
		problem = new PermutationUALBPI(file_path, problem_name);
		algorithm = new UALBPIMPModel2(problem);
	}
	if (algorithm_name == "MPModel3") {
		problem = new PermutationUALBPI(file_path, problem_name);
		algorithm = new UALBPIMPModel3(problem);
	}
	if (algorithm_name == "MPModel4") {
		problem = new PermutationUALBPI(file_path, problem_name);
		algorithm = new UALBPIMPModel4(problem);
	}
	if (algorithm_name == "CPModel") {
		problem = new PermutationUALBPI(file_path, problem_name);
		algorithm = new UALBPICPModel(problem);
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
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 1050);
	//problem_name_list.erase(problem_name_list.begin() + 500, problem_name_list.end());

	std::vector<std::string>algorithm_name_list = {
		"MPModel1","MPModel2","MPModel3","MPModel4", "CPModel",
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
