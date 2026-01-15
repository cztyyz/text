#include "Restart.h"

Restart::Restart() {
}
Restart::~Restart() {
}
std::string Restart::get_name() {
	return typeid(this).name();
}


SimpleReplaceDuplicatedSolution::SimpleReplaceDuplicatedSolution() :Restart() {
	identical_solutions_comparator_ = new IdenticalSolutionsComparator();
}
SimpleReplaceDuplicatedSolution::~SimpleReplaceDuplicatedSolution() {
	if (identical_solutions_comparator_ != NULL) {
		delete identical_solutions_comparator_;
		identical_solutions_comparator_ = NULL;
	}
}
std::vector<Solution*>SimpleReplaceDuplicatedSolution::execute(std::vector<Solution*>solution_list) {
	std::vector<Solution*>result_list = PointerOperator::deep_copy(solution_list);
	for (int j = 0; j < result_list.size() - 1; j++) {
		for (int k = j + 1; k < result_list.size(); k++) {
			if (identical_solutions_comparator_->compare(result_list[j], result_list[k]) == 0) {
				for (int i = 0; i < result_list[k]->number_of_objectives_; i++) {
					result_list[k]->objectives_[i] = 1.0e30;
				}
			}
		}
	}
	return result_list;
}
std::string SimpleReplaceDuplicatedSolution::get_name() {
	return typeid(this).name();
}


ReplaceDuplicatedSolutionWithNewSolution::ReplaceDuplicatedSolutionWithNewSolution(Problem* problem) :Restart() {
	identical_solutions_comparator_ = new IdenticalSolutionsComparator();
	problem_ = problem;
}
ReplaceDuplicatedSolutionWithNewSolution::~ReplaceDuplicatedSolutionWithNewSolution() {
	if (identical_solutions_comparator_ != NULL) {
		delete identical_solutions_comparator_;
		identical_solutions_comparator_ = NULL;
	}
}
std::vector<Solution*>ReplaceDuplicatedSolutionWithNewSolution::execute(std::vector<Solution*>solution_list) {
	std::vector<Solution*>result_list = PointerOperator::deep_copy(solution_list);
	for (int j = 0; j < result_list.size() - 1; j++) {
		for (int k = j + 1; k < result_list.size(); k++) {
			if (identical_solutions_comparator_->compare(result_list[j], result_list[k]) == 0) {
				delete result_list[k];
				result_list[k] = problem_->create_solution();
				problem_->evaluate_solution(result_list[k]);
			}
		}
	}
	return result_list;
}
std::string ReplaceDuplicatedSolutionWithNewSolution::get_name() {
	return typeid(this).name();
}


