#include "Replacement.h"

Replacement::Replacement() {
}
Replacement::~Replacement() {
}
std::string Replacement::get_name() {
	return "Replacement";
}


GreedyPopulationReplacement::GreedyPopulationReplacement(Comparator* comparator) :Replacement() {
	comparator_ = comparator;
}
GreedyPopulationReplacement::~GreedyPopulationReplacement() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
}
std::vector<Solution*>GreedyPopulationReplacement::replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) {
	std::vector<Solution*>result_list;
	for (int i = 0; i < solution_list.size(); i++) {
		if (comparator_->compare(solution_list[i], offspring_list[i]) == -1) {
			result_list.push_back(solution_list[i]);
		}
		else {
			result_list.push_back(offspring_list[i]);
		}
	}
	return result_list;
}
std::string GreedyPopulationReplacement::get_name() {
	return "Population greedy replacement";
}


JoinPopulationSelectionReplacement::JoinPopulationSelectionReplacement(Comparator* comparator) :Replacement() {
	comparator_ = comparator;
}
JoinPopulationSelectionReplacement::~JoinPopulationSelectionReplacement() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
}
std::vector<Solution*>JoinPopulationSelectionReplacement::replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) {
	std::vector<Solution*>join_population(solution_list);
	join_population.insert(join_population.end(), offspring_list.begin(), offspring_list.end());
	for (int i = 0; i < join_population.size(); i++) {
		for (int j = i + 1; j < join_population.size(); j++) {
			if ((comparator_->compare(join_population[i], join_population[j])) == 1) {
				std::swap(join_population[i], join_population[j]);
			}
		}
	}
	std::vector<Solution*>result_list;
	for (int i = 0; i < solution_list.size(); i++) {
		result_list.push_back(join_population[i]);
	}
	join_population.clear();
	return  result_list;
}
std::string JoinPopulationSelectionReplacement::get_name() {
	return "Join population selection replacement";
}


GreedyPopulationRankingAndDensityEstimatorReplacement::GreedyPopulationRankingAndDensityEstimatorReplacement(Ranking* ranking, DensityEstimator* density_estimator) :Replacement() {
	ranking_ = ranking;
	density_estimator_ = density_estimator;
	comparator_ = new MultiComparator({ ranking_->get_comparator(),density_estimator_->get_comparator() });
}
GreedyPopulationRankingAndDensityEstimatorReplacement::~GreedyPopulationRankingAndDensityEstimatorReplacement() {
	if (ranking_ != NULL) {
		delete ranking_;
		ranking_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
}
std::vector<Solution*>GreedyPopulationRankingAndDensityEstimatorReplacement::replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) {
	std::vector<Solution*>join_population(solution_list);
	join_population.insert(join_population.end(), offspring_list.begin(), offspring_list.end());
	int size_of_the_result_list = (int)solution_list.size() + (int)offspring_list.size();
	ranking_->compute_ranking(join_population);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < size_of_the_result_list) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() <= (size_of_the_result_list - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
	}
	result_list.clear();
	for (int i = 0; i < solution_list.size(); i++) {
		if (comparator_->compare(solution_list[i], offspring_list[i]) == -1) {
			result_list.push_back(solution_list[i]);
		}
		else {
			result_list.push_back(offspring_list[i]);
		}
	}
	return result_list;
}
std::string GreedyPopulationRankingAndDensityEstimatorReplacement::get_name() {
	return "Greedy population ranking and density estimator replacement";
}


RemovalPolicyType::RemovalPolicyType() {
	SEQUENTIAL = 1;
	ONE_SHOT = 2;
}
RemovalPolicyType::~RemovalPolicyType() {
}


JoinPopulationRankingAndDensityEstimatorReplacement::JoinPopulationRankingAndDensityEstimatorReplacement(Ranking* ranking, DensityEstimator* density_estimator, int removal_policy) :Replacement() {
	ranking_ = ranking;
	density_estimator_ = density_estimator;
	removal_policy_ = removal_policy;
}
JoinPopulationRankingAndDensityEstimatorReplacement::~JoinPopulationRankingAndDensityEstimatorReplacement() {
	if (ranking_ != NULL) {
		delete ranking_;
		ranking_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacement::replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) {
	std::vector<Solution*>join_population(solution_list);
	join_population.insert(join_population.end(), offspring_list.begin(), offspring_list.end());
	std::vector<Solution*>result_list;
	if (removal_policy_ == RemovalPolicyType().SEQUENTIAL) {
		result_list = sequential_truncation_ranks(join_population, (int)solution_list.size());
	}
	else {
		result_list = one_shot_truncation_ranks(join_population, (int)solution_list.size());
	}
	return result_list;
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacement::sequential_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < size_of_the_result_list) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() < (size_of_the_result_list - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>last_ranked_solutions = current_ranked_solutions;
			int remained_capacity = size_of_the_result_list - (int)result_list.size();
			while (last_ranked_solutions.size() > remained_capacity) {
				last_ranked_solutions = density_estimator_->sort(last_ranked_solutions);
				last_ranked_solutions.pop_back();
				density_estimator_->compute_density_estimator(last_ranked_solutions);
			}
			for (int k = 0; k < last_ranked_solutions.size(); k++) {
				result_list.push_back(last_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			last_ranked_solutions.clear();
		}
	}
	return result_list;
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacement::one_shot_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < size_of_the_result_list) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() < (size_of_the_result_list - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>sorted_current_ranked_solutions = density_estimator_->sort(current_ranked_solutions);
			int remained_capacity = size_of_the_result_list - (int)result_list.size();
			for (int k = 0; k < remained_capacity; k++) {
				result_list.push_back(sorted_current_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			sorted_current_ranked_solutions.clear();
		}
	}
	return result_list;
}
std::string JoinPopulationRankingAndDensityEstimatorReplacement::get_name() {
	return "Join population ranking and density estimator replacement";
}


JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution(Ranking* ranking, DensityEstimator* density_estimator, int removal_policy) :Replacement() {
	ranking_ = ranking;
	density_estimator_ = density_estimator;
	removal_policy_ = removal_policy;
}
JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::~JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution() {
	if (ranking_ != NULL) {
		delete ranking_;
		ranking_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) {
	std::vector<Solution*>join_population(solution_list);
	join_population.insert(join_population.end(), offspring_list.begin(), offspring_list.end());
	Comparator* equal_solutions_comparator_ = new EqualSolutionsComparator();
	for (int j = 0; j < join_population.size() - 1; j++) {
		for (int k = j + 1; k < join_population.size(); k++) {
			if (equal_solutions_comparator_->compare(join_population[j], join_population[k]) == 0) {
				for (int i = 0; i < join_population[k]->number_of_objectives_; i++) {
					join_population[k]->objectives_[i] = 1.0e30;
				}
			}
		}
	}
	delete equal_solutions_comparator_;
	std::vector<Solution*>result_list;
	if (removal_policy_ == RemovalPolicyType().SEQUENTIAL) {
		result_list = sequential_truncation_ranks(join_population, (int)solution_list.size());
	}
	else {
		result_list = one_shot_truncation_ranks(join_population, (int)solution_list.size());
	}
	return result_list;
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::sequential_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < size_of_the_result_list) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() < (size_of_the_result_list - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>last_ranked_solutions = current_ranked_solutions;
			int remained_capacity = size_of_the_result_list - (int)result_list.size();
			while (last_ranked_solutions.size() > remained_capacity) {
				last_ranked_solutions = density_estimator_->sort(last_ranked_solutions);
				last_ranked_solutions.pop_back();
				density_estimator_->compute_density_estimator(last_ranked_solutions);
			}
			for (int k = 0; k < last_ranked_solutions.size(); k++) {
				result_list.push_back(last_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			last_ranked_solutions.clear();
		}
	}
	return result_list;
}
std::vector<Solution*>JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::one_shot_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < size_of_the_result_list) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() < (size_of_the_result_list - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>sorted_current_ranked_solutions = density_estimator_->sort(current_ranked_solutions);
			int remained_capacity = size_of_the_result_list - (int)result_list.size();
			for (int k = 0; k < remained_capacity; k++) {
				result_list.push_back(sorted_current_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			sorted_current_ranked_solutions.clear();
		}
	}
	return result_list;
}
std::string JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution::get_name() {
	return "Join population ranking and density estimator replacement";
}