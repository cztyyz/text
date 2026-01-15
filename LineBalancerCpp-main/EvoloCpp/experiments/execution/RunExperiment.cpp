#include "RunExperiment.h"

RunExperiment::RunExperiment(ExperimentExecution* experiment_execution, int id, int number_of_threads, int number_of_problems, int thread_index, std::mutex* mtx) {
	experiment_execution_ = experiment_execution;
	id_ = id;
	number_of_threads_ = number_of_threads;
	number_of_problems_ = number_of_problems;
	thread_index_ = thread_index;
	mutex_ = mtx;
}
void RunExperiment::run() {
	Algorithm* algorithm;
	std::string experiment_name = experiment_execution_->experiment_name_;
	experiment_base_directory_ = experiment_execution_->experiment_base_directory_;
	algorithm_name_list_ = experiment_execution_->algorithm_name_list_;
	problem_name_list_ = experiment_execution_->problem_name_list_;
	num_of_runs_ = experiment_execution_->num_of_runs_;
	std::cout << "Experiment name: " << experiment_name << std::endl;
	std::cout << "Experiment directory: " << experiment_base_directory_ << std::endl;
	std::cout << "Number of threads: " << number_of_threads_ << std::endl;
	std::cout << "num_of_runs: " << num_of_runs_ << std::endl;

	int problem_index = -1, algorithm_index = -1, num_run = -1;
	bool end = false;
	while (!end) {
		mutex_->lock();
		int experiment_individual_list_index = experiment_execution_->experiment_individual_list_index_;
		if (experiment_individual_list_index < experiment_execution_->experiment_individual_list_.size()) {
			ExperimentIndividual* experiment_individual = experiment_execution_->experiment_individual_list_[experiment_individual_list_index];
			problem_index = experiment_individual->get_problem_index();
			algorithm_index = experiment_individual->get_algorithm_index();
			num_run = experiment_individual->get_num_run();
			experiment_execution_->experiment_individual_list_index_ = experiment_individual_list_index + 1;
		}
		else {
			end = true;
		}
		mutex_->unlock();
		if (!end) {
			algorithm = experiment_execution_->experiment_individual_list_[experiment_individual_list_index]->get_algorithm();
			std::string directory = experiment_base_directory_ + "/data/" + algorithm_name_list_[algorithm_index] + "/" + problem_name_list_[problem_index];
			if (FileUtils::exists_path(directory.c_str()) != 1) {
				FileUtils::create_directory(directory);
				std::cout << "Creating directory: " << directory << std::endl;
			}
			std::cout << "Thread[" << thread_index_ << "]: Start of algorithm: " << algorithm_name_list_[algorithm_index] << ", problem: " << problem_name_list_[problem_index] << ", run: " << num_run << std::endl;
			algorithm->run();
			std::vector<Solution*>result_solutions = algorithm->get_result();
			std::stringstream output_solutions_objectives_file_path;
			std::stringstream output_solutions_variables_file_path;
			std::stringstream output_solutions_times_file_path;
			output_solutions_objectives_file_path << directory << "/" << "FUN" << "." << num_run;
			output_solutions_variables_file_path << directory << "/" << "VAR" << "." << num_run;
			output_solutions_times_file_path << directory << "/" << "TIME" << "." << num_run;
			print_objectives_to_file(result_solutions, output_solutions_objectives_file_path.str());
			print_variables_to_file(result_solutions, output_solutions_variables_file_path.str());
			std::ofstream out(output_solutions_times_file_path.str());
			out << algorithm->total_computing_time_ << std::endl;
			out.close();

			std::cout << "Thread[" << thread_index_ << "]: End of algorithm: " << algorithm_name_list_[algorithm_index] << ", problem: " << problem_name_list_[problem_index] << ", run: " << num_run << std::endl;
			result_solutions.clear();
			delete experiment_execution_->experiment_individual_list_[experiment_individual_list_index];
			algorithm = NULL;
		}		
	}
	std::cout << "Thread[" << thread_index_ << "] has finished." << std::endl;
}