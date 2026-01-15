#include "RS.h"

RSBase::RSBase(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Random Search";
	termination_criterion_ = termination_criterion;
	offspring_population_size_ = 1;
	solution_ = NULL;
}
RSBase::~RSBase() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void RSBase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void RSBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void RSBase::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void RSBase::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void RSBase::after_evolve() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}

