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

#include "pointer_SALBPI_bbr.h"


#ifndef __ExperimentExecutionSALBPIBBR__
#define __ExperimentExecutionSALBPIBBR__
#include <string>
#include "ExperimentExecution.h"
class ExperimentExecutionSALBPIBBR : public ExperimentExecution {
public:
	Algorithm* algorithm_settings(std::string problem_name, std::string algorithm_name);
};
#endif


#ifndef __ExperimentReportSALBPIBBR__
#define __ExperimentReportSALBPIBBR__
#include <string>
#include "ExperimentReport.h"
class ExperimentReportSALBPIBBR : public ExperimentReport {
};
#endif


Algorithm* ExperimentExecutionSALBPIBBR::algorithm_settings(std::string problem_name, std::string algorithm_name) {
	Problem* problem;
	Algorithm* algorithm;
	std::cout << "the solving problem is " << problem_name << std::endl;
	std::cout << "the running algorithm is " << algorithm_name << std::endl;
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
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
	problem = NULL;
	return algorithm;
}


int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/SALBP1/";
	std::vector<std::string>problem_name_list;
	getFiles(file_path, problem_name_list);
	//problem_name_list.erase(problem_name_list.begin(), problem_name_list.begin() + 525);
	//problem_name_list.erase(problem_name_list.begin() + 525, problem_name_list.end());
	//random_shuffle(problem_name_list.begin(), problem_name_list.end());

	std::vector<std::string>algorithm_name_list{
		"BBR",
		//"BS",
	};
	ExperimentExecutionSALBPIBBR* experiment_execution = new ExperimentExecutionSALBPIBBR();
	experiment_execution->experiment_name_ = "ExperimentExecutionSO";
	experiment_execution->experiment_base_directory_ = "F:/jMetal/" + experiment_execution->experiment_name_;
	experiment_execution->num_of_runs_ = 1;
	int number_of_threads = 6;
	experiment_execution->algorithm_name_list_ = algorithm_name_list;
	experiment_execution->problem_name_list_ = problem_name_list;
	experiment_execution->is_single_objective_ = true;
	std::cout << "Experiment (" << experiment_execution->experiment_name_ << ") is starting." << std::endl;
	experiment_execution->run_experiment(number_of_threads);
	std::cout << "Experiment (" << experiment_execution->experiment_name_ << ") has finished." << std::endl;
	delete experiment_execution;
	experiment_execution = NULL;

	std::vector<std::string>indicator_name_list_{
		"FIT",
	};
	ExperimentReportSALBPIBBR* experiment_report = new ExperimentReportSALBPIBBR();
	experiment_report->experiment_name_ = "ExperimentExecutionSO";
	experiment_report->algorithm_name_list_ = algorithm_name_list;
	experiment_report->problem_name_list_ = problem_name_list;
	experiment_report->indicator_name_list_ = indicator_name_list_;
	experiment_report->experiment_base_directory_ = "F:/jMetal/" + experiment_report->experiment_name_;
	experiment_report->num_of_runs_ = 1;
	experiment_report->is_single_objective_ = true;
	experiment_report->generate_quality_indicators();
	experiment_report->generate_latex_tables();
	int rows = 3, columns = 2;
	std::string prefix = "SO";
	bool notch;
	experiment_report->generate_RBoxplot_scripts(rows, columns, problem_name_list, prefix, notch = false, experiment_report);
	experiment_report->generate_RWilcoxon_scripts(problem_name_list, prefix, experiment_report);
	delete experiment_report;
	experiment_report = NULL;
}