#include "SALBPIRS.h"

SALBPIRandSearch::SALBPIRandSearch(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random Search";
	permutation_SALBP_ = (PermutationSALBPI*)problem;
}
SALBPIRandSearch::~SALBPIRandSearch() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void SALBPIRandSearch::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_SALBP_->create_evaluate_random_solution();
}
void SALBPIRandSearch::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_SALBP_->create_evaluate_random_solution();
}


SALBPIRandomPriority::SALBPIRandomPriority(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random task priority search";
	permutation_SALBP_ = (PermutationSALBPI*)problem;
}
SALBPIRandomPriority::~SALBPIRandomPriority() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void SALBPIRandomPriority::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_SALBP_->create_evaluate_heuristic_solution();
}
void SALBPIRandomPriority::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_SALBP_->create_evaluate_heuristic_solution();
}


PointerSALBPIRandSearch::PointerSALBPIRandSearch(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random Search";
	permutation_SALBP_ = (PointerPermutationSALBPI*)problem;
}
PointerSALBPIRandSearch::~PointerSALBPIRandSearch() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void PointerSALBPIRandSearch::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_SALBP_->create_evaluate_random_solution();
}
void PointerSALBPIRandSearch::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_SALBP_->create_evaluate_random_solution();
}


PointerSALBPIRandomPriority::PointerSALBPIRandomPriority(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Random task priority search";
	permutation_SALBP_ = (PointerPermutationSALBPI*)problem;
}
PointerSALBPIRandomPriority::~PointerSALBPIRandomPriority() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void PointerSALBPIRandomPriority::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = permutation_SALBP_->create_evaluate_heuristic_solution();
}
void PointerSALBPIRandomPriority::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = permutation_SALBP_->create_evaluate_heuristic_solution();
}
