#include "ExperimentExecution.h"

ExperimentIndividual::ExperimentIndividual(Algorithm* algorithm, int algorithm_index, int problem_index, int num_run) {
	algorithm_ = algorithm;
	algorithm_index_ = algorithm_index;
	problem_index_ = problem_index;
	num_run_ = num_run;
}
ExperimentIndividual::~ExperimentIndividual() {
	delete algorithm_;
	algorithm_ = NULL;
}
int ExperimentIndividual::get_algorithm_index() {
	return algorithm_index_;
}
int ExperimentIndividual::get_problem_index() {
	return problem_index_;
}
int ExperimentIndividual::get_num_run() {
	return num_run_;
}
Algorithm* ExperimentIndividual::get_algorithm() {
	return algorithm_;
}


void* executeRun(void* ctx) {
	RunExperiment* cptr = (RunExperiment*)ctx;
	cptr->run();
}
ExperimentExecution::ExperimentExecution() {
	experiment_name_ = "no_name";
	experiment_base_directory_ = "";
	num_of_runs_ = 0;
	experiment_individual_list_index_ = 0;
	is_single_objective_ = false;
}
void ExperimentExecution::run_experiment(int number_of_threads) {
	check_experiment_directory();
	std::cout << "Initializing task list..." << std::endl;	
	for (int i = 0; i < problem_name_list_.size(); i++) {
		for (int j = 0; j < algorithm_name_list_.size(); j++) {
			for (int num_run = 0; num_run < num_of_runs_; num_run++) {
				Algorithm* algorithm = algorithm_settings(problem_name_list_[i], algorithm_name_list_[j]);
				std::cout << algorithm->algorithm_name_ << std::endl;
				ExperimentIndividual* experiment_individual = new ExperimentIndividual(algorithm, j, i, num_run);
				experiment_individual_list_.push_back(experiment_individual);
			}
		}
	}

	std::mutex mtx;
	std::vector<std::thread> threads;
	RunExperiment** experiments_ = new RunExperiment * [number_of_threads];
	for (int i = 0; i < number_of_threads; i++) {
		experiments_[i] = new RunExperiment(this, i, number_of_threads, (int)problem_name_list_.size(), i, &mtx);
		threads.push_back(std::thread(executeRun, experiments_[i]));
	}
	for (auto& th : threads) th.join();
	std::cout << "All the experiments have finished." << std::endl;
	experiment_individual_list_.clear();
	for (int i = 0; i < number_of_threads; i++) {
		delete experiments_[i];
		experiments_[i] = NULL;
	}
	delete[] experiments_;
}
void ExperimentExecution::run_experiment() {
	run_experiment(1);
}