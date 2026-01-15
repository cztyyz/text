#include "StochasticALBPIRS.h"

StochasticALBPIRandSearch::StochasticALBPIRandSearch(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random Search";
	permutation_stochastic_ALBP_ = (PermutationStochasticALBPI*)problem;
}
StochasticALBPIRandSearch::~StochasticALBPIRandSearch() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void StochasticALBPIRandSearch::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_stochastic_ALBP_->create_evaluate_random_solution();
}
void StochasticALBPIRandSearch::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_stochastic_ALBP_->create_evaluate_random_solution();
}


StochasticALBPIRandomPriority::StochasticALBPIRandomPriority(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random task priority search";
	permutation_stochastic_ALBP_ = (PermutationStochasticALBPI*)problem;
}
StochasticALBPIRandomPriority::~StochasticALBPIRandomPriority() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void StochasticALBPIRandomPriority::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_stochastic_ALBP_->create_evaluate_heuristic_solution();
}
void StochasticALBPIRandomPriority::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_stochastic_ALBP_->create_evaluate_heuristic_solution();
}