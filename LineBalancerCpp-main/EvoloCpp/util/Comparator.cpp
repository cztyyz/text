#include "Comparator.h"
#include "DensityEstimator.h"

Comparator::Comparator() {
}
Comparator::~Comparator() {
}
int Comparator::compare(Solution* solution1, Solution* solution2) {
	return -1;
}
Comparator* Comparator::__copy__() {
	return new Comparator();
}


MultiComparator::MultiComparator(std::vector<Comparator*>comparator_list) {
	for (int index = 0; index < comparator_list.size(); index++) {
		comparator_list_.push_back(comparator_list[index]);
	}
}
MultiComparator::~MultiComparator() {
	for (int index = 0; index < comparator_list_.size(); index++) {
		delete comparator_list_[index];
		comparator_list_[index] = NULL;
	}
	comparator_list_.clear();
}
int MultiComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	for (int index = 0; index < comparator_list_.size(); index++) {
		int flag = comparator_list_[index]->compare(solution1, solution2);
		if (flag != 0) {
			return flag;
		}
	}
	return 0;
}
Comparator* MultiComparator::__copy__() {
	std::vector<Comparator*>comparator_list;
	for (int index = 0; index < comparator_list_.size(); index++) {
		comparator_list.push_back(comparator_list_[index]->__copy__());
	}
	return new MultiComparator(comparator_list);
}


int OverallConstraintViolationComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	double violation_degree_solution_1, violation_degree_solution_2;
	violation_degree_solution_1 = solution1->overall_constraint_violation_degree_;
	violation_degree_solution_2 = solution2->overall_constraint_violation_degree_;
	int result = 0;
	if ((violation_degree_solution_1 < 0) && (violation_degree_solution_2 < 0)) {
		if (violation_degree_solution_1 > violation_degree_solution_2) {
			result = -1;
		}
		else if (violation_degree_solution_1 < violation_degree_solution_2) {
			result = 1;
		}
		else {
			result = 0;
		}
	}
	else if ((violation_degree_solution_1 == 0) && (violation_degree_solution_2 < 0)) {
		result = -1;
	}
	else if ((violation_degree_solution_1 < 0) && (violation_degree_solution_2 == 0)) {
		result = 1;
	}
	else {
		result = 0;
	}
	return result;
}
Comparator* OverallConstraintViolationComparator::__copy__() {
	return new OverallConstraintViolationComparator();
}


ObjectiveComparator::ObjectiveComparator(int objective_index, bool descending_order) {
	objective_index_ = objective_index;
	ascending_order_ = !descending_order;
}
int ObjectiveComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	double value1 = solution1->objectives_[objective_index_];
	double value2 = solution2->objectives_[objective_index_];
	if (ascending_order_) {
		if (value1 < value2) {
			return -1;
		}
		else if (value1 > value2) {
			return 1;
		}
		else {
			return 0;
		}
	}
	else {
		if (value1 < value2) {
			return 1;
		}
		else if (value1 > value2) {
			return -1;
		}
		else {
			return 0;
		}
	}
}
Comparator* ObjectiveComparator::__copy__() {
	return new ObjectiveComparator(objective_index_, !ascending_order_);
}


EpsilonObjectiveComparator::EpsilonObjectiveComparator(int objective_index, double __EPS) : Comparator() {
	objective_index_ = objective_index;
	__EPS_ = __EPS;
}
int EpsilonObjectiveComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	double value1 = solution1->objectives_[objective_index_];
	double value2 = solution2->objectives_[objective_index_];
	if (value1 / (1 + __EPS_) < value2) {
		return -1;
	}
	else if (value1 / (1 + __EPS_) > value2) {
		return 1;
	}
	else {
		return 0;
	}
}
Comparator* EpsilonObjectiveComparator::__copy__() {
	return new EpsilonObjectiveComparator(objective_index_, __EPS_);
}


int EqualSolutionsComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int dominate1 = 0, dominate2 = 0;
	int flag;
	for (int i = 0; i < solution1->number_of_objectives_; i++) {
		double value1 = solution1->objectives_[i];
		double value2 = solution2->objectives_[i];
		if (value1 < value2) {
			flag = -1;
		}
		else if (value1 > value2) {
			flag = 1;
		}
		else {
			flag = 0;
		}
		if (flag == -1) {
			dominate1 = 1;
		}
		if (flag == 1) {
			dominate2 = 1;
		}
	}
	if (dominate1 == 0 && dominate2 == 0) {
		return 0;
	}
	if (dominate1 == 1) {
		return -1;
	}
	else if (dominate2 == 1) {
		return 1;
	}
	return 2;
}
Comparator* EqualSolutionsComparator::__copy__() {
	return new EqualSolutionsComparator();
}


double EpsilonEqualSolutionComparator::__EPS = 1e-10;
int EpsilonEqualSolutionComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	if (solution1->number_of_variables_ != solution2->number_of_variables_) {
		return -1;
	}
	CrowdingDistance* crowding_distance = new CrowdingDistance();
	if (crowding_distance->distance_between_solutions(solution1, solution2) < __EPS) {
		delete crowding_distance;
		crowding_distance = NULL;
		return 0;
	}
	if (crowding_distance != NULL) {
		delete crowding_distance;
		crowding_distance = NULL;
	}	
	return -1;
}
Comparator* EpsilonEqualSolutionComparator::__copy__() {
	return new EpsilonEqualSolutionComparator();
}


int IdenticalSolutionsComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = 0;
	if (solution1->sub_solutions.size() == 0) {
		for (int i = 0; i < solution1->number_of_variables_; i++) {
			double value1 = solution1->get_value(i);
			double value2 = solution2->get_value(i);
			if (value1 < value2) {
				result = -1;
				break;
			}
			else if (value1 > value2) {
				result = 1;
				break;
			}
			else {
				result = 0;
			}
		}
	}
	else {
		for (int j = 0; j < solution1->sub_solutions.size(); j++) {
			for (int i = 0; i < solution1->sub_solutions[j]->number_of_variables_; i++) {
				double value1 = solution1->sub_solutions[j]->get_value(i);
				double value2 = solution2->sub_solutions[j]->get_value(i);
				if (value1 < value2) {
					result = -1;
					break;
				}
				else if (value1 > value2) {
					result = 1;
					break;
				}
				else {
					result = 0;
				}
			}
			if (result != 0) {
				break;
			}
		}
	}
	return result;
}
Comparator* IdenticalSolutionsComparator::__copy__() {
	return new IdenticalSolutionsComparator();
}


SolutionAttributeComparator::SolutionAttributeComparator(std::string key, bool lowest_is_best) {
	key_ = key;
	lowest_is_best_ = lowest_is_best;
}
int SolutionAttributeComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	double value1 = NULL, value2 = NULL;
	if (key_ == "dominance_ranking") {
		value1 = solution1->dominance_ranking_;
		value2 = solution2->dominance_ranking_;
	}
	else if (key_ == "crowding_distance") {
		value1 = solution1->crowding_distance_;
		value2 = solution2->crowding_distance_;
	}
	else if (key_ == "modified_crowding_distance") {
		value1 = solution1->modified_crowding_distance_;
		value2 = solution2->modified_crowding_distance_;
	}
	else if (key_ == "knn_density") {
		value1 = solution1->knn_density_;
		value2 = solution2->knn_density_;
	}
	else if (key_ == "hv_contribution") {
		value1 = solution1->hv_contribution_;
		value2 = solution2->hv_contribution_;
	}
	else {
		std::cout << "Error in SolutionAttributeComparator" << std::endl;
	}
	int result = 0;
	if (lowest_is_best_) {
		if (value1 < value2) {
			result = -1;
		}
		else if (value1 > value2) {
			result = 1;
		}
		else {
			result = 0;
		}
	}
	else {
		if (value1 > value2) {
			result = -1;
		}
		else if (value1 < value2) {
			result = 1;
		}
		else {
			result = 0;
		}
	}
	return result;
}
Comparator* SolutionAttributeComparator::__copy__() {
	return new SolutionAttributeComparator(key_, lowest_is_best_);
}


RankingAndCrowdingDistanceComparator::RankingAndCrowdingDistanceComparator() : Comparator() {
}
RankingAndCrowdingDistanceComparator::~RankingAndCrowdingDistanceComparator() {
}
int RankingAndCrowdingDistanceComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = SolutionAttributeComparator("dominance_ranking", true).compare(solution1, solution2);
	if (result == 0) {
		result = SolutionAttributeComparator("crowding_distance", false).compare(solution1, solution2);
	}
	return result;
}
Comparator* RankingAndCrowdingDistanceComparator::__copy__() {
	return new RankingAndCrowdingDistanceComparator();
}


RankingAndKNNDistanceComparator::RankingAndKNNDistanceComparator() : Comparator() {
}
RankingAndKNNDistanceComparator::~RankingAndKNNDistanceComparator() {
}
int RankingAndKNNDistanceComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = SolutionAttributeComparator("dominance_ranking", true).compare(solution1, solution2);
	if (result == 0) {
		result = SolutionAttributeComparator("knn_density", false).compare(solution1, solution2);
	}
	return result;
}
Comparator* RankingAndKNNDistanceComparator::__copy__() {
	return new RankingAndKNNDistanceComparator();
}


int DominanceComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	//return __dominance_test(solution1, solution2);
	return  dominance_test(solution1->objectives_, solution2->objectives_, solution1->number_of_objectives_);
}
int DominanceComparator::__dominance_test(Solution* solution1, Solution* solution2) {
	int best_is_one = 0;
	int best_is_two = 0;
	for (int i = 0; i < solution1->number_of_objectives_; i++) {
		double value1 = solution1->objectives_[i];
		double value2 = solution2->objectives_[i];
		if (value1 != value2) {
			if (value1 < value2) {
				best_is_one = 1;
			}
			else if (value1 > value2) {
				best_is_two = 1;
			}
		}
	}
	int result = 0;
	if (best_is_one > best_is_two) {
		result = -1;
	}
	else if (best_is_two > best_is_one) {
		result = 1;
	}
	else {
		result = 0;
	}
	return result;
}
int DominanceComparator::dominance_test(std::vector<double>vector1, std::vector<double>vector2) {
	int result = 0;
	for (int i = 0; i < vector1.size(); i++) {
		if (vector1[i] > vector2[i]) {
			if (result == -1) {
				return 0;
			}
			result = 1;
		}
		else if (vector2[i] > vector1[i]) {
			if (result == 1) {
				return 0;
			}
			result = -1;
		}
	}
	return result;
}
int DominanceComparator::dominance_test(double* objectives1, double* objectives2, int number_of_objectives) {
	int result = 0;
	for (int i = 0; i < number_of_objectives; i++) {
		if (objectives1[i] > objectives2[i]) {
			if (result == -1) {
				return 0;
			}
			result = 1;
		}
		else if (objectives2[i] > objectives1[i]) {
			if (result == 1) {
				return 0;
			}
			result = -1;
		}
	}
	return result;
}
Comparator* DominanceComparator::__copy__() {
	return new DominanceComparator();
}


DominanceWithConstraintsComparator::DominanceWithConstraintsComparator(Comparator* constraint_comparator) : Comparator() {
	constraint_comparator_ = constraint_comparator;
	dominance_comparator_ = new DominanceComparator();
}
DominanceWithConstraintsComparator::~DominanceWithConstraintsComparator() {
	if (constraint_comparator_ != NULL) {
		delete constraint_comparator_;
		constraint_comparator_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
int DominanceWithConstraintsComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = constraint_comparator_->compare(solution1, solution2);
	if (result == 0) {
		result = dominance_comparator_->compare(solution1, solution2);
	}
	return result;
}
Comparator* DominanceWithConstraintsComparator::__copy__() {
	return new DominanceWithConstraintsComparator(constraint_comparator_->__copy__());
}


EpsilonDominanceComparator::EpsilonDominanceComparator(double __EPS, Comparator* constraint_comparator) : Comparator() {
	__EPS_ = __EPS;
	constraint_comparator_ = constraint_comparator;
}
EpsilonDominanceComparator::~EpsilonDominanceComparator() {
	if (constraint_comparator_ != NULL) {
		delete constraint_comparator_;
		constraint_comparator_ = NULL;
	}
}
int EpsilonDominanceComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = constraint_comparator_->compare(solution1, solution2);
	if (result == 0) {
		result = __dominance_test(solution1, solution2);
	}
	return result;
}
int EpsilonDominanceComparator::__dominance_test(Solution* solution1, Solution* solution2) {
	bool best_is_one = false;
	bool best_is_two = false;
	for (int i = 0; i < solution1->number_of_objectives_; i++) {
		double value1 = floor(solution1->objectives_[i] / __EPS_);
		double value2 = floor(solution2->objectives_[i] / __EPS_);
		if (value1 < value2) {
			best_is_one = true;
			if (best_is_two) {
				return 0;
			}
		}
		else if (value1 > value2) {
			best_is_two = true;
			if (best_is_one) {
				return 0;
			}
		}
	}
	if ((!best_is_one) && (!best_is_two)) {
		double dist1 = 0.0;
		double dist2 = 0.0;
		for (int i = 0; i < solution1->number_of_objectives_; i++) {
			double index1 = floor(solution1->objectives_[i] / __EPS_);
			double index2 = floor(solution2->objectives_[i] / __EPS_);
			dist1 += pow(solution1->objectives_[i] - index1 * __EPS_, 2.0);
			dist2 += pow(solution2->objectives_[i] - index2 * __EPS_, 2.0);
		}
		if (dist1 < dist2) {
			return -1;
		}
		else {
			return 1;
		}
	}
	else {
		if (best_is_two) {
			return 1;
		}
		else {
			return -1;
		}
	}
}
Comparator* EpsilonDominanceComparator::__copy__() {
	return new EpsilonDominanceComparator(__EPS_, constraint_comparator_->__copy__());
}


GDominanceComparator::GDominanceComparator(std::vector<double>reference_point) : DominanceComparator() {
	reference_point_ = reference_point;
}
GDominanceComparator::~GDominanceComparator() {
}
int GDominanceComparator::compare(Solution* solution1, Solution* solution2) {
	if (solution1 == NULL) {
		return 1;
	}
	else if (solution2 == NULL) {
		return -1;
	}
	int result = 0;
	if (__flag(solution1) > __flag(solution2)) {
		result = -1;
	}
	else if (__flag(solution1) < __flag(solution2)) {
		result = 1;
	}
	else {
		result = __dominance_test(solution1, solution2);
	}
	return result;
}
int GDominanceComparator::__flag(Solution* solution) {
	int result = 1;
	for (int i = 0; i < solution->number_of_objectives_; i++) {
		if (solution->objectives_[i] > reference_point_[i]) {
			result = 0;
		}
	}
	if (result == 0) {
		result = 1;
		for (int i = 0; i < solution->number_of_objectives_; i++) {
			if (solution->objectives_[i] < reference_point_[i]) {
				result = 0;
			}
		}
	}
	return result;
}
Comparator* GDominanceComparator::__copy__() {
	return new GDominanceComparator(reference_point_);
}
