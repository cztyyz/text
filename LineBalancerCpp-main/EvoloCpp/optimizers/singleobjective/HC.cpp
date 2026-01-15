#include "HC.h"

HCBase::HCBase(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Hill climbing algorithm";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	neighbour_size_ = 15;
	offspring_population_size_ = neighbour_size_;
}
HCBase::~HCBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	for (int j = 0; j < neighbours_.size(); j++) {
		if (neighbours_[j] != NULL) {
			delete neighbours_[j];
			neighbours_[j] = NULL;
		}
	}
	neighbours_.clear();
}
void HCBase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void HCBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void HCBase::evolve() {
	for (int j = 0; j < neighbours_.size(); j++) {
		if (neighbours_[j] != NULL) {
			delete neighbours_[j];
			neighbours_[j] = NULL;
		}
	}
	neighbours_.clear();
	for (int j = 0; j < neighbour_size_; j++) {
		Solution* new_solution_ = mutation_operator_->execute(solution_);
		evaluate_solution(new_solution_);
		neighbours_.push_back(new_solution_);
	}
	Solution* best_solution = best_solution_selection_->execute(neighbours_)[0];
	if (comparator_->compare(solution_, best_solution) == 1) {
		delete solution_;
		solution_ = best_solution->__copy__();
	}
}
void HCBase::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
}
void HCBase::after_evolve() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__();
		problem_->g_best_ = g_best_;
	}
}


LAHCBase::LAHCBase(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : HCBase(problem, mutation, termination_criterion) {
	algorithm_name_ = "Late acceptance hill climbing algorithm";
	neighbour_size_ = 10;
}
LAHCBase::~LAHCBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	for (int j = 0; j < neighbours_.size(); j++) {
		if (neighbours_[j] != NULL) {
			delete neighbours_[j];
			neighbours_[j] = NULL;
		}
	}
	neighbours_.clear();
}
void LAHCBase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
	for (int j = 0; j < neighbour_size_; j++) {
		neighbours_.push_back(solution_->__copy__());
	}
}
void LAHCBase::evolve() {
	for (int j = 0; j < neighbour_size_; j++) {
		Solution* new_solution = mutation_operator_->execute(solution_);
		evaluate_solution(new_solution);
		if (comparator_->compare(new_solution, neighbours_[j]) < 1) {
			delete neighbours_[j];
			neighbours_[j] = new_solution->__copy__();
			delete solution_;
			solution_ = new_solution->__copy__();
		}
		delete new_solution;
		new_solution = NULL;
	}
}

