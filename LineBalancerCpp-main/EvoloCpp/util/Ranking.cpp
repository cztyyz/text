#include "Ranking.h"

Ranking::Ranking(Comparator* comparator) {
	comparator_ = comparator;
}
Ranking::~Ranking() {
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	for (int i = 0; i < ranked_sub_lists_.size(); i++) {
		ranked_sub_lists_[i].clear();
	}
	ranked_sub_lists_.clear();
}
std::vector<Solution*>Ranking::get_nondominated() {
	return ranked_sub_lists_[0];
}
std::vector<Solution*>Ranking::get_sub_front(int rank) {
	return ranked_sub_lists_[rank];
}
int Ranking::get_number_of_subfronts() {
	return (int)ranked_sub_lists_.size();
}


FastNonDominatedRanking::FastNonDominatedRanking(Comparator* comparator) :Ranking(comparator) {
}
FastNonDominatedRanking::~FastNonDominatedRanking() {
}
void FastNonDominatedRanking::compute_ranking(std::vector<Solution*>solutions) {
	/*std::vector<int>dominating_ith(solutions.size());
	std::vector<std::vector<int>>ith_dominated(solutions.size());
	std::vector<std::vector<int>>front(solutions.size() + 1);
	for (int i = 0; i < solutions.size(); i++) {
		dominating_ith[i] = 0;
	}
	for (int p = 0; p < (solutions.size() - 1); p++) {
		for (int q = p + 1; q < solutions.size(); q++) {
			int dominance_test_result = comparator_->compare(solutions[p], solutions[q]);
			number_of_comparisons_ += 1;
			if (dominance_test_result == -1) {
				ith_dominated[p].push_back(q);
				dominating_ith[q] += 1;
			}
			else if (dominance_test_result == 1) {
				ith_dominated[q].push_back(p);
				dominating_ith[p] += 1;
			}
		}
	}
	for (int i = 0; i < solutions.size(); i++) {
		if (dominating_ith[i] == 0) {
			front[0].push_back(i);
			solutions[i]->dominance_ranking_ = 0;
		}
	}
	int rank = 0;
	std::vector<int>::iterator it1, it2;
	while (front[rank].size() != 0) {
		rank += 1;
		for (it1 = front[rank - 1].begin(); it1 < front[rank - 1].end(); it1++) {
			for (it2 = ith_dominated[*it1].begin(); it2 < ith_dominated[*it1].end(); it2++) {
				dominating_ith[*it2] -= 1;
				if (dominating_ith[*it2] == 0) {
					front[rank].push_back(*it2);
					solutions[*it2]->dominance_ranking_ = rank;
				}
			}
		}
	}
	for (int i = 0; i < ranked_sub_lists_.size(); i++) {
		ranked_sub_lists_[i].clear();
	}
	ranked_sub_lists_.clear();
	ranked_sub_lists_.resize(rank);
	for (int j = 0; j < rank; j++) {
		for (it1 = front[j].begin(); it1 < front[j].end(); it1++) {
			ranked_sub_lists_[j].push_back(solutions[*it1]);
		}
	}
	dominating_ith.clear();
	ith_dominated.clear();
	front.clear();*/

	std::vector<int>dominating_ith(solutions.size());
	std::vector<std::vector<int>>ith_dominated(solutions.size());
	std::vector<std::vector<int>>front(solutions.size() + 1);
	for (int i = 0; i < solutions.size(); i++) {
		dominating_ith[i] = 0;
	}
	for (int p = 0; p < solutions.size() - 1; p++) {
		for (int q = p + 1; q < solutions.size(); q++) {
			int dominance_test_result = comparator_->compare(solutions[p], solutions[q]);
			number_of_comparisons_ += 1;
			if (dominance_test_result == -1) {
				ith_dominated[p].push_back(q);
				dominating_ith[q] += 1;
			}
			else if (dominance_test_result == 1) {
				ith_dominated[q].push_back(p);
				dominating_ith[p] += 1;
			}
		}
	}
	for (int i = 0; i < solutions.size(); i++) {
		if (dominating_ith[i] == 0) {
			dominating_ith[i] -= 1;
			front[0].push_back(i);
			solutions[i]->dominance_ranking_ = 0;
		}
	}
	int rank = 0;
	std::vector<int>::iterator it1, it2;
	while (front[rank].size() != 0) {
		rank += 1;
		for (it1 = front[rank - 1].begin(); it1 < front[rank - 1].end(); it1++) {
			for (it2 = ith_dominated[*it1].begin(); it2 < ith_dominated[*it1].end(); it2++) {
				dominating_ith[*it2] -= 1;
				if (dominating_ith[*it2] == 0) {
					dominating_ith[*it2] -= 1;
					front[rank].push_back(*it2);
					solutions[*it2]->dominance_ranking_ = rank;
				}
			}
		}
		if (front[rank].size() == 0) {
			for (int i = 0; i < solutions.size(); i++) {
				if (dominating_ith[i] > 0) {
					dominating_ith[i] -= 1;
				}
				if (dominating_ith[i] == 0) {
					dominating_ith[i] -= 1;
					front[rank].push_back(i);
					solutions[i]->dominance_ranking_ = rank;
				}
			}
		}
		if (front[rank].size() == 0) {
			for (int i = 0; i < solutions.size(); i++) {
				if (dominating_ith[i] > 0) {
					dominating_ith[i] -= 1;
				}
				if (dominating_ith[i] == 0) {
					dominating_ith[i] -= 1;
					front[rank].push_back(i);
					solutions[i]->dominance_ranking_ = rank;
				}
			}
		}
		if (front[rank].size() == 0) {
			for (int i = 0; i < solutions.size(); i++) {
				if (dominating_ith[i] > 0) {
					dominating_ith[i] -= 1;
				}
				if (dominating_ith[i] == 0) {
					dominating_ith[i] -= 1;
					front[rank].push_back(i);
					solutions[i]->dominance_ranking_ = rank;
				}
			}
		}
	}
	for (int i = 0; i < ranked_sub_lists_.size(); i++) {
		ranked_sub_lists_[i].clear();
	}
	ranked_sub_lists_.clear();
	ranked_sub_lists_.resize(rank);
	for (int j = 0; j < rank; j++) {
		for (it1 = front[j].begin(); it1 < front[j].end(); it1++) {
			ranked_sub_lists_[j].push_back(solutions[*it1]);
		}
	}
	dominating_ith.clear();
	ith_dominated.clear();
	front.clear();
}
Comparator* FastNonDominatedRanking::get_comparator() {
	return new SolutionAttributeComparator("dominance_ranking");
}
