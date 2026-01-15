#include "LS.h"

LSBase::LSBase(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Local search algorithm";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	offspring_population_size_ = 1;
}
LSBase::~LSBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void LSBase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void LSBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void LSBase::evolve() {
	Solution* new_solution_ = mutation_operator_->execute(solution_);
	evaluate_solution(new_solution_);
	int result = comparator_->compare(new_solution_, solution_);
	if (result == -1) {
		delete solution_;
		solution_ = new_solution_->__copy__();
	}
	else if (result == 1) {
	}
	else if (random_->rand_double(0.0, 1.0) < 0.5) {
		delete solution_;
		solution_ = new_solution_->__copy__();
	}
	delete new_solution_;
	new_solution_ = NULL;
}
void LSBase::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void LSBase::after_evolve() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}
