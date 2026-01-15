#include "Selection.h"

RandomSolutionSelection::RandomSolutionSelection() : Selection() {
}
RandomSolutionSelection::~RandomSolutionSelection() {
}
std::vector<Solution*>RandomSolutionSelection::execute(std::vector<Solution*>front) {
	std::vector<Solution*>parents;
	int idx = PseudoRandom::rand_int(0, (int)front.size() - 1);
	parents.push_back(front[idx]);
	return parents;
}
std::string RandomSolutionSelection::get_name() {
	return "Random solution selection";
}


NaryRandomSolutionSelection::NaryRandomSolutionSelection(int number_of_returned_solutions) : Selection() {
	number_of_returned_solutions_ = number_of_returned_solutions;
}
NaryRandomSolutionSelection::~NaryRandomSolutionSelection() {
}
std::vector<Solution*>NaryRandomSolutionSelection::execute(std::vector<Solution*>front) {
	int* idx_list = new int[number_of_returned_solutions_];
	for (int j = 0; j < number_of_returned_solutions_; j++) {
		idx_list[j] = PseudoRandom::rand_int(0, (int)front.size() - 1);
	}
	for (int j = 0; j < number_of_returned_solutions_ - 1; j++) {
		for (int k = j + 1; k < number_of_returned_solutions_; k++) {
			while ((idx_list[j] == idx_list[k]) && (front.size() > 1)) {
				idx_list[k] = PseudoRandom::rand_int(0, (int)front.size() - 1);
			}
		}
	}
	std::vector<Solution*>parents;
	for (int j = 0; j < number_of_returned_solutions_; j++) {
		parents.push_back(front[idx_list[j]]);
	}
	delete[] idx_list;
	return parents;
}
std::string NaryRandomSolutionSelection::get_name() {
	return "Random solution selection";
}


BestSolutionSelection::BestSolutionSelection(Comparator* comparator) :Selection() {
	comparator_ = comparator;
}
BestSolutionSelection::~BestSolutionSelection() {
}
std::vector<Solution*>BestSolutionSelection::execute(std::vector<Solution*>front) {
	std::vector<Solution*>parents;
	if (front.size() == 0) {
		return parents;
	}
	int best_solution_index = 0;
	for (int j = 1; j < front.size(); j++) {
		if (comparator_->compare(front[j], front[best_solution_index]) < 0) {
			best_solution_index = j;
		}
	}
	parents.push_back(front[best_solution_index]);
	return parents;
}
int BestSolutionSelection::return_index(std::vector<Solution*>front) {
	if (front.size() == 0) {
		return NULL;
	}
	int best_solution_index = 0;
	for (int j = 1; j < front.size(); j++) {
		if (comparator_->compare(front[j], front[best_solution_index]) < 0) {
			best_solution_index = j;
		}
	}
	return best_solution_index;
}
std::string BestSolutionSelection::get_name() {
	return "Best solution selection";
}


WorstSolutionSelection::WorstSolutionSelection(Comparator* comparator) :Selection() {
	comparator_ = comparator;
}
WorstSolutionSelection::~WorstSolutionSelection() {
}
std::vector<Solution*>WorstSolutionSelection::execute(std::vector<Solution*>front) {
	std::vector<Solution*>parents;
	if (front.size() == 0) {
		return parents;
	}
	int worst_solution_index = 0;
	for (int i = 1; i < front.size(); i++) {
		if (comparator_->compare(front[i], front[worst_solution_index]) > 0) {
			worst_solution_index = i;
		}
	}
	parents.push_back(front[worst_solution_index]);
	return parents;
}
int WorstSolutionSelection::return_index(std::vector<Solution*>front) {
	if (front.size() == 0) {
		return NULL;
	}
	int worst_solution_index = 0;
	for (int i = 1; i < front.size(); i++) {
		if (comparator_->compare(front[i], front[worst_solution_index]) > 0) {
			worst_solution_index = i;
		}
	}
	return worst_solution_index;
}
std::string WorstSolutionSelection::get_name() {
	return "Worst solution selection";
}


const double RouletteWheelSelection::__EPS = 1.0e-14;
RouletteWheelSelection::RouletteWheelSelection(int objective_index) : Selection() {
	objective_index_ = objective_index;
}
RouletteWheelSelection::~RouletteWheelSelection() {
}
std::vector<Solution*>RouletteWheelSelection::execute(std::vector<Solution*>front) {
	double* score_list = new double[front.size()];
	for (int i = 0; i < front.size(); i++) {
		score_list[i] = front[i]->objectives_[objective_index_];
	}
	double score_min = std::numeric_limits<double>::max();
	double score_max = -std::numeric_limits<double>::max();
	for (int i = 0; i < front.size(); i++) {
		score_min = std::min(score_list[i], score_min);
		score_max = std::max(score_list[i], score_max);
	}
	double score_ptp = score_max - score_min;
	double* probability_list = new double[front.size()];
	for (int i = 0; i < front.size(); i++) {
		probability_list[i] = (score_list[i] - score_min) / (score_ptp + __EPS);
	}
	for (int i = 0; i < front.size(); i++) {
		probability_list[i] = 1.0 - probability_list[i];
	}
	double maximum = 0.0;
	for (int i = 0; i < front.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = PseudoRandom::rand_double(0.0, maximum);
	double value = 0.0;
	std::vector<Solution*>parents;
	for (int idx = 0; idx < front.size(); idx++) {
		value += probability_list[idx];
		if (value >= rand_num) {
			parents.push_back(front[idx]);
			delete score_list;
			delete probability_list;
			return parents;
		}
	}
	delete score_list;
	delete probability_list;
	parents.push_back(front[0]);
	return parents;
}
int RouletteWheelSelection::return_index(std::vector<Solution*>front) {
	double* score_list = new double[front.size()];
	for (int i = 0; i < front.size(); i++) {
		score_list[i] = front[i]->objectives_[objective_index_];
	}
	double score_min = std::numeric_limits<double>::max();
	double score_max = -std::numeric_limits<double>::max();
	for (int i = 0; i < front.size(); i++) {
		score_min = std::min(score_list[i], score_min);
		score_max = std::max(score_list[i], score_max);
	}
	double score_ptp = score_max - score_min;
	double* probability_list = new double[front.size()];
	for (int i = 0; i < front.size(); i++) {
		probability_list[i] = (score_list[i] - score_min) / (score_ptp + __EPS);
	}
	for (int i = 0; i < front.size(); i++) {
		probability_list[i] = 1.0 - probability_list[i];
	}
	double maximum = 0.0;
	for (int i = 0; i < front.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = PseudoRandom::rand_double(0.0, maximum);
	double value = 0.0;
	for (int idx = 0; idx < front.size(); idx++) {
		value += probability_list[idx];
		if (value >= rand_num) {
			delete score_list;
			delete probability_list;
			return idx;
		}
	}
	delete score_list;
	delete probability_list;
	return 0;
}
int RouletteWheelSelection::return_index_from_scores(int size, double* score_list) {
	double score_min = std::numeric_limits<double>::max();
	double score_max = -std::numeric_limits<double>::max();
	for (int i = 0; i < size; i++) {
		score_min = std::min(score_list[i], score_min);
		score_max = std::max(score_list[i], score_max);
	}
	double score_ptp = score_max - score_min;
	double* probability_list = new double[size];
	for (int i = 0; i < size; i++) {
		probability_list[i] = (score_list[i] - score_min) / (score_ptp + __EPS);
	}
	for (int i = 0; i < size; i++) {
		probability_list[i] = 1.0 - probability_list[i];
	}
	double maximum = 0.0;
	for (int i = 0; i < size; i++) {
		maximum += probability_list[i];
	}
	double rand_num = PseudoRandom::rand_double(0.0, maximum);
	double value = 0.0;
	for (int idx = 0; idx < size; idx++) {
		value += probability_list[idx];
		if (value >= rand_num) {
			delete probability_list;
			return idx;
		}
	}
	delete probability_list;
	return 0;
}
int RouletteWheelSelection::return_index_from_scores(std::vector<double>score_list) {
	double score_min = std::numeric_limits<double>::max();
	double score_max = -std::numeric_limits<double>::max();
	for (int i = 0; i < score_list.size(); i++) {
		score_min = std::min(score_list[i], score_min);
		score_max = std::max(score_list[i], score_max);
	}
	double score_ptp = score_max - score_min;
	double* probability_list = new double[score_list.size()];
	for (int i = 0; i < score_list.size(); i++) {
		probability_list[i] = (score_list[i] - score_min) / (score_ptp + __EPS);
	}
	for (int i = 0; i < score_list.size(); i++) {
		probability_list[i] = 1.0 - probability_list[i];
	}
	double maximum = 0.0;
	for (int i = 0; i < score_list.size(); i++) {
		maximum += probability_list[i];
	}
	double rand_num = PseudoRandom::rand_double(0.0, maximum);
	double value = 0.0;
	for (int idx = 0; idx < score_list.size(); idx++) {
		value += probability_list[idx];
		if (value >= rand_num) {
			score_list.clear();
			delete probability_list;
			return idx;
		}
	}
	score_list.clear();
	delete probability_list;
	return 0;
}
int RouletteWheelSelection::return_element_from_probabilities(std::vector<double>probability, std::vector<int>element_set) {
	std::vector<double>cumulative_probability;
	cumulative_probability.push_back(probability[0]);
	for (int i = 1; i < (int)probability.size(); i++) {
		cumulative_probability.push_back(cumulative_probability[i - 1] + probability[i]);
	}
	double pick = PseudoRandom::rand_double(0.0, 1.0) * cumulative_probability[probability.size() - 1];
	for (int i = 0; i < (int)probability.size(); i++) {
		if (pick < cumulative_probability[i]) {
			cumulative_probability.clear();
			return element_set[i];
		}
	}
	return element_set[0];
}
std::string RouletteWheelSelection::get_name() {
	return "Roulette wheel selection";
}


BinaryTournamentSelection::BinaryTournamentSelection(Comparator* comparator) : Selection() {
	comparator_ = comparator;
}
BinaryTournamentSelection::~BinaryTournamentSelection() {
}
std::vector<Solution*>BinaryTournamentSelection::execute(std::vector<Solution*>front) {
	int idx1 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	int idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	if (front.size() >= 2) {
		while (idx1 == idx2) {
			idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		}
	}
	Solution* solution1 = front[idx1];
	Solution* solution2 = front[idx2];
	int flag = comparator_->compare(solution1, solution2);
	std::vector<Solution*>parents;
	if (flag == -1) {
		parents.push_back(solution1);
		return parents;
	}
	else if (flag == 1) {
		parents.push_back(solution2);
		return parents;
	}
	else {
		if (PseudoRandom::rand_double() < 0.5) {
			parents.push_back(solution1);
			return parents;
		}
		else {
			parents.push_back(solution2);
			return parents;
		}
	}
}
int BinaryTournamentSelection::return_index(std::vector<Solution*>front) {
	int idx1 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	int idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	if (front.size() >= 2) {
		while (idx1 == idx2) {
			idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		}
	}
	Solution* solution1 = front[idx1];
	Solution* solution2 = front[idx2];
	int flag = comparator_->compare(solution1, solution2);
	if (flag == -1) {
		return idx1;
	}
	else if (flag == 1) {
		return idx2;
	}
	else {
		if (PseudoRandom::rand_double() < 0.5) {
			return idx1;
		}
		else {
			return idx2;
		}
	}
}
std::string BinaryTournamentSelection::get_name() {
	return "Binary tournament selection";
}


BinaryTournament2Selection::BinaryTournament2Selection(std::vector<Comparator*>comparator_list) : Selection() {
	for (int index = 0; index < comparator_list.size(); index++) {
		comparator_list_.push_back(comparator_list[index]);
	}
}
BinaryTournament2Selection::~BinaryTournament2Selection() {
	for (int index = 0; index < comparator_list_.size(); index++) {
		delete comparator_list_[index];
	}
	comparator_list_.clear();
}
std::vector<Solution*>BinaryTournament2Selection::execute(std::vector<Solution*>front) {
	std::vector<Solution*>parents;
	if (front.size() == 1) {
		parents.push_back(front[0]);
		return parents;
	}
	else {
		int idx1 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		int idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		if (front.size() >= 2) {
			while (idx1 == idx2) {
				idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
			}
		}
		Solution* solution1 = front[idx1];
		Solution* solution2 = front[idx2];
		int flag = 0;
		for (int index = 0; index < comparator_list_.size(); index++) {
			flag = comparator_list_[index]->compare(solution1, solution2);
			if (flag == -1) {
				parents.push_back(solution1);
				return parents;
			}
			else if (flag == 1) {
				parents.push_back(solution2);
				return parents;
			}
		}
		if (PseudoRandom::rand_double() < 0.5) {
			parents.push_back(solution1);
			return parents;
		}
		else {
			parents.push_back(solution2);
			return parents;
		}
	}

}
int BinaryTournament2Selection::return_index(std::vector<Solution*>front) {
	if (front.size() == 1) {
		return 0;
	}
	else {
		int idx1 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		int idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
		if (front.size() >= 2) {
			while (idx1 == idx2) {
				idx2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
			}
		}
		Solution* solution1 = front[idx1];
		Solution* solution2 = front[idx2];
		int flag = 0;
		for (int index = 0; index < comparator_list_.size(); index++) {
			flag = comparator_list_[index]->compare(solution1, solution2);
			if (flag == -1) {
				return idx1;
			}
			else if (flag == 1) {
				return idx2;
			}
		}
		if (PseudoRandom::rand_double() < 0.5) {
			return idx1;
		}
		else {
			return idx2;
		}
	}

}
std::string BinaryTournament2Selection::get_name() {
	return "Binary tournament selection (experimental)";
}


KwayTournamentSelection::KwayTournamentSelection(Comparator* comparator, double percentage, int number_of_returned_solutions) {
	comparator_ = comparator;
	percentage_ = percentage;
	number_of_returned_solutions_ = number_of_returned_solutions;
};
KwayTournamentSelection::~KwayTournamentSelection() {
};
std::vector<Solution*>KwayTournamentSelection::execute(std::vector<Solution*>front) {
	int number = int(percentage_ * front.size());
	int* idx_list = new int[number];
	idx_list[0] = PseudoRandom::rand_int(0, (int)front.size() - 1);
	for (int j = 1; j < number; j++) {
		bool idx_already_selected = false;
		int idx;
		do {
			idx = PseudoRandom::rand_int(0, (int)front.size() - 1);
			for (int k = 0; k < j; k++) {
				if (idx == idx_list[k]) {
					idx_already_selected = true;
					break;
				}
			}
		} while (idx_already_selected);
		idx_list[j] = idx;
	}
	std::vector<Solution*>parents;
	for (int j = 0; j < number; j++) {
		parents.push_back(front[idx_list[j]]);
	}
	for (int j = 0; j < parents.size() - 1; j++) {
		for (int k = j + 1; k < parents.size(); k++) {
			if (comparator_->compare(parents[j], parents[k]) == 1) {
				std::swap(parents[j], parents[k]);
			}
		}
	}
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < number_of_returned_solutions_; j++) {
		selected_solutions.push_back(parents[j]);
	}
	parents.clear();
	delete[] idx_list;
	return selected_solutions;
}
std::string KwayTournamentSelection::get_name() {
	return "Kway tournament selection";
}


DifferentialEvolutionSelection::DifferentialEvolutionSelection() : Selection() {
	index_to_exclude_ = -1;
}
DifferentialEvolutionSelection::~DifferentialEvolutionSelection() {
}
std::vector<Solution*>DifferentialEvolutionSelection::execute(std::vector<Solution*>front) {
	if (get_parameter("index_to_exclude") != NULL) {
		index_to_exclude_ = *(int*)get_parameter("index_to_exclude");
	}
	std::vector<Solution*>parents;
	int r1, r2, r3;
	if (front.size() < 4) {
		std::cerr << "DifferentialEvolutionSelection: the solution_set has less than four solutions" << std::endl;
		exit(-1);
	}
	do {
		r1 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	} while (r1 == index_to_exclude_);
	do {
		r2 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	} while (r2 == index_to_exclude_ || r2 == r1);
	do {
		r3 = PseudoRandom::rand_int(0, (int)front.size() - 1);
	} while (r3 == index_to_exclude_ || r3 == r1 || r3 == r2);
	parents.push_back(front[r1]);
	parents.push_back(front[r2]);
	parents.push_back(front[r3]);
	return parents;
}
std::string DifferentialEvolutionSelection::get_name() {
	return "Differential evolution selection";
}


RankingAndCrowdingDistanceSelection::RankingAndCrowdingDistanceSelection(int max_population_size, Comparator* dominance_comparator) : Selection() {
	max_population_size_ = max_population_size;
	dominance_comparator_ = dominance_comparator;
	ranking_ = new FastNonDominatedRanking(dominance_comparator_->__copy__());
	density_estimator_ = new CrowdingDistance();
}
RankingAndCrowdingDistanceSelection::~RankingAndCrowdingDistanceSelection() {
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
	if (ranking_ != NULL) {
		delete ranking_;
		ranking_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
}
std::vector<Solution*>RankingAndCrowdingDistanceSelection::execute(std::vector<Solution*>front) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < max_population_size_) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (ranking_->get_sub_front(ranking_id).size() < (max_population_size_ - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>sorted_current_ranked_solutions = SortPopulation(new SolutionAttributeComparator("crowding_distance", false)).execute(current_ranked_solutions);
			int remained_capacity = max_population_size_ - (int)result_list.size();
			for (int k = 0; k < remained_capacity; k++) {
				result_list.push_back(sorted_current_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			sorted_current_ranked_solutions.clear();
		}
	}

	return result_list;
}
std::string RankingAndCrowdingDistanceSelection::get_name() {
	return "Ranking and crowding distance selection";
}


RankingAndDensityEstimatorSelection::RankingAndDensityEstimatorSelection(int max_population_size, Ranking* ranking, DensityEstimator* density_estimator) : Selection() {
	max_population_size_ = max_population_size;
	ranking_ = ranking;
	density_estimator_ = density_estimator;
}
RankingAndDensityEstimatorSelection::~RankingAndDensityEstimatorSelection() {
	if (ranking_ != NULL) {
		delete ranking_;
		ranking_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
}
std::vector<Solution*>RankingAndDensityEstimatorSelection::execute(std::vector<Solution*>front) {
	ranking_->compute_ranking(front);
	int ranking_id = 0;
	std::vector<Solution*>result_list;
	while (result_list.size() < max_population_size_) {
		std::vector<Solution*>current_ranked_solutions = ranking_->get_sub_front(ranking_id);
		density_estimator_->compute_density_estimator(current_ranked_solutions);
		if (current_ranked_solutions.size() < (max_population_size_ - result_list.size())) {
			for (int k = 0; k < current_ranked_solutions.size(); k++) {
				result_list.push_back(current_ranked_solutions[k]);
			}
			ranking_id += 1;
			current_ranked_solutions.clear();
		}
		else {
			std::vector<Solution*>sorted_current_ranked_solutions = density_estimator_->sort(current_ranked_solutions);
			int remained_capacity = max_population_size_ - (int)result_list.size();
			for (int k = 0; k < remained_capacity; k++) {
				result_list.push_back(sorted_current_ranked_solutions[k]);
			}
			current_ranked_solutions.clear();
			sorted_current_ranked_solutions.clear();
		}
	}
	return result_list;
}
std::string RankingAndDensityEstimatorSelection::get_name() {
	return "Ranking and density estimator selection";
}
