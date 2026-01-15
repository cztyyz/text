#include "Archive.h"
#include "Selection.h"

Archive::Archive() {
}
Archive::~Archive() {
}
bool Archive::add(Solution* solution) {
	solution_list_.push_back(solution->__copy__());
	return true;
}
Solution* Archive::get(int index) {
	return solution_list_[index];
}
int Archive::size() {
	return (int)solution_list_.size();
}
std::string Archive::get_name() {
	return typeid(this).name();
}


NonDominatedSolutionsArchive::NonDominatedSolutionsArchive(Comparator* dominance_comparator) : Archive() {
	comparator_ = dominance_comparator;
	equal_solutions_comparator_ = new EqualSolutionsComparator();
}
NonDominatedSolutionsArchive::~NonDominatedSolutionsArchive() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	if (equal_solutions_comparator_ != NULL) {
		delete equal_solutions_comparator_;
		equal_solutions_comparator_ = NULL;
	}
	for (int i = 0; i < solution_list_.size(); i++) {
		delete solution_list_[i];
		solution_list_[i] = NULL;
	}
	solution_list_.clear();
}
bool NonDominatedSolutionsArchive::add(Solution* solution) {
	bool is_dominated = false, is_contained = false;
	if (solution_list_.size() == 0) {
		solution_list_.push_back(solution->__copy__());
		return true;
	}
	else {
		int i = 0;
		int number_of_deleted_solutions = 0;
		while (i < solution_list_.size()) {
			Solution* current_solution = solution_list_[i];
			int is_dominated_flag = comparator_->compare(solution, current_solution);
			if (is_dominated_flag == -1) {
				delete current_solution;
				current_solution = NULL;
				solution_list_.erase(solution_list_.begin() + i);
				number_of_deleted_solutions += 1;
			}
			else if (is_dominated_flag == 1) {
				is_dominated = true;
				break;
			}
			else if (is_dominated_flag == 0) {
				if (equal_solutions_comparator_->compare(solution, current_solution) == 0) {
					is_contained = true;
					break;
				}
				i += 1;
			}
		}
		if ((!is_dominated) && (!is_contained)) {
			if (solution_list_.size() == 0) {
				solution_list_.push_back(solution->__copy__());
				return true;
			}
			else {
				for (int index = 0; index < solution_list_.size(); index++) {
					for (int i = 0; i < solution->number_of_objectives_; i++) {
						if (solution->objectives_[i] <= solution_list_[index]->objectives_[i]) {
							if (solution->objectives_[i] < solution_list_[index]->objectives_[i]) {
								solution_list_.insert(solution_list_.begin() + index, solution->__copy__());
								return true;
							}
						}
						else {
							break;
						}
					}
				}
			}
			solution_list_.push_back(solution->__copy__());
			return true;
		}
		return false;
	}
}


ModifiedNonDominatedSolutionsArchive::ModifiedNonDominatedSolutionsArchive(Comparator* dominance_comparator) : Archive() {
	comparator_ = dominance_comparator;
	equal_solutions_comparator_ = new EqualSolutionsComparator();
	identical_solutions_comparator_ = new IdenticalSolutionsComparator();
}
ModifiedNonDominatedSolutionsArchive::~ModifiedNonDominatedSolutionsArchive() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	if (equal_solutions_comparator_ != NULL) {
		delete equal_solutions_comparator_;
		equal_solutions_comparator_ = NULL;
	}
	if (identical_solutions_comparator_ != NULL) {
		delete identical_solutions_comparator_;
		identical_solutions_comparator_ = NULL;
	}
	for (int i = 0; i < solution_list_.size(); i++) {
		delete solution_list_[i];
		solution_list_[i] = NULL;
	}
	solution_list_.clear();
}
bool ModifiedNonDominatedSolutionsArchive::add(Solution* solution) {
	bool is_dominated = false, is_contained = false;
	if (solution_list_.size() == 0) {
		solution_list_.push_back(solution->__copy__());
		solution_list_[solution_list_.size() - 1]->survive_time_ = 0;
		return true;
	}
	else {
		int i = 0;
		int number_of_deleted_solutions = 0;
		while (i < solution_list_.size()) {
			Solution* current_solution = solution_list_[i];
			int is_dominated_flag = comparator_->compare(solution, current_solution);
			if (is_dominated_flag == -1) {
				delete current_solution;
				current_solution = NULL;
				solution_list_.erase(solution_list_.begin() + i);
				number_of_deleted_solutions += 1;
			}
			else if (is_dominated_flag == 1) {
				is_dominated = true;
				break;
			}
			else if (is_dominated_flag == 0) {
				if (equal_solutions_comparator_->compare(solution, current_solution) == 0) {
					if (identical_solutions_comparator_->compare(solution, current_solution) != 0) {
						int survive_time = solution_list_[i]->survive_time_;
						delete solution_list_[i];
						solution_list_[i] = solution->__copy__();
						solution_list_[i]->survive_time_ = survive_time;
					}
					is_contained = true;
					break;
				}
				i += 1;
			}
		}
		if ((!is_dominated) && (!is_contained)) {
			if (solution_list_.size() == 0) {
				solution_list_.push_back(solution->__copy__());
				solution_list_[solution_list_.size() - 1]->survive_time_ = 0;
				return true;
			}
			else {
				for (int index = 0; index < solution_list_.size(); index++) {
					for (int i = 0; i < solution->number_of_objectives_; i++) {
						if (solution->objectives_[i] <= solution_list_[index]->objectives_[i]) {
							if (solution->objectives_[i] < solution_list_[index]->objectives_[i]) {
								solution_list_.insert(solution_list_.begin() + index, solution->__copy__());
								solution_list_[index]->survive_time_ = 0;
								return true;
							}
						}
						else {
							break;
						}
					}
				}
			}
			solution_list_.push_back(solution->__copy__());
			solution_list_[solution_list_.size() - 1]->survive_time_ = 0;
			return true;
		}
		return false;
	}
}


BoundedArchive::BoundedArchive(int maximum_size, Comparator* dominance_comparator, Comparator* comparator, DensityEstimator* density_estimator) : Archive() {
	maximum_size_ = maximum_size;
	dominance_comparator_ = dominance_comparator;
	comparator_ = comparator;
	density_estimator_ = density_estimator;
	non_dominated_solution_archive_ = new NonDominatedSolutionsArchive(dominance_comparator_->__copy__());
	solution_list_ = non_dominated_solution_archive_->solution_list_;
}
BoundedArchive::~BoundedArchive() {
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
	if (non_dominated_solution_archive_ != NULL) {
		delete non_dominated_solution_archive_;
		non_dominated_solution_archive_ = NULL;
	}
	solution_list_.clear();
}
void BoundedArchive::compute_density_estimator() {
	density_estimator_->compute_density_estimator(solution_list_);
}
bool BoundedArchive::add(Solution* solution) {
	bool success = non_dominated_solution_archive_->add(solution);
	if (success) {
		solution_list_ = non_dominated_solution_archive_->solution_list_;
		if (solution_list_.size() > maximum_size_) {
			compute_density_estimator();
			int worst_index_ = WorstSolutionSelection(comparator_->__copy__()).return_index(solution_list_);
			delete solution_list_[worst_index_];
			solution_list_[worst_index_] = NULL;
			solution_list_.erase(solution_list_.begin() + worst_index_);
			non_dominated_solution_archive_->solution_list_ = solution_list_;
		}
	}
	return success;
}


BoundedCrowdingDistanceArchive::BoundedCrowdingDistanceArchive(int maximum_size, Comparator* dominance_comparator, Comparator* comparator, DensityEstimator* density_estimator) : BoundedArchive(maximum_size, dominance_comparator, comparator, density_estimator) {
}


FastHyperVolumeArchive::FastHyperVolumeArchive(int maximum_size, Comparator* dominance_comparator, Comparator* comparator, DensityEstimator* density_estimator) : BoundedArchive(maximum_size, dominance_comparator, comparator, density_estimator) {
}


