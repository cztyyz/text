#include "MORS.h"

MORS::MORS(Problem* problem, TerminationCriterion* termination_criterion) : RSBase(problem, termination_criterion) {
	algorithm_name_ = "Multi-objective random search";
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	solution_ = NULL;
}
MORS::~MORS() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void MORS::evolve() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void MORS::after_initialization() {
	// Optional: Implementation if needed
}
void MORS::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MORS::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
