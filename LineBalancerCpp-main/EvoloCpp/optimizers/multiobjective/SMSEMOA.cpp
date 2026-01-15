#include "SMSEMOA.h"

SMSEMOAFast::SMSEMOAFast(Problem* problem, int population_size, Selection* selection, Crossover* crossover, Mutation* mutation, double offset, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "SMSEMOAFast";
	selection_operator_ = selection;
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	fast_hyper_volume_ = new FastHyperVolume(offset);
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	offspring_population_size_ = 1;
}
SMSEMOAFast::~SMSEMOAFast() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (fast_hyper_volume_ != NULL) {
		delete fast_hyper_volume_;
		fast_hyper_volume_ = NULL;
	}
}
std::vector<Solution*>SMSEMOAFast::selection(std::vector<Solution*>population) {
	return selection_operator_->execute(population);
}
std::vector<Solution*>SMSEMOAFast::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	std::vector<Solution*>new_solutions = crossover_operator_->execute(population);
	Solution* new_solution = mutation_operator_->execute(new_solutions[0]);
	offsprings.push_back(new_solution);
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	return offsprings;
}
std::vector<Solution*>SMSEMOAFast::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	std::vector<Solution*>join_population = PointerOperator::join(population, offsprings);
	FastNonDominatedRanking* ranking = new FastNonDominatedRanking();
	ranking->compute_ranking(join_population);
	for (int j = 0; j < join_population.size(); j++) {
		join_population[j]->hv_contribution_ = 0.0;
	}
	std::vector<Solution*>last_front = ranking->get_sub_front(ranking->get_number_of_subfronts() - 1);
	fast_hyper_volume_->compute_hv_contributions(last_front);
	sort_population_->comparator_ = new SolutionAttributeComparator("hv_contribution", false);
	last_front = sort_population_->execute(last_front);
	std::vector<Solution*>new_solutions;
	std::vector<Solution*>front;
	for (int i = 0; i < ranking->get_number_of_subfronts() - 1; i++) {
		front = ranking->get_sub_front(i);
		for (int j = 0; j < front.size(); j++) {
			new_solutions.push_back(front[j]->__copy__());
		}
	}
	for (int i = 0; i < last_front.size() - 1; i++) {
		new_solutions.push_back(last_front[i]->__copy__());
	}
	delete ranking;
	PointerOperator::clear(join_population);
	join_population.clear();
	return new_solutions;
}
void SMSEMOAFast::after_initialization() {
	// Optional: Implementation if needed
}
void SMSEMOAFast::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>SMSEMOAFast::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}


SMSEMOA::SMSEMOA(Problem* problem, int population_size, Selection* selection, Crossover* crossover, Mutation* mutation, double offset, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "SMSEMOA";
	selection_operator_ = selection;
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	offset_ = offset;
	termination_criterion_ = termination_criterion;
	quality_indicator_ = new QualityIndicator();
	std::vector<std::vector<double>>reference_front_;
	hyper_volume_ = new HyperVolume(reference_front_);
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	offspring_population_size_ = 1;
}
SMSEMOA::~SMSEMOA() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (quality_indicator_ != NULL) {
		delete quality_indicator_;
		quality_indicator_ = NULL;
	}
	if (hyper_volume_ != NULL) {
		delete hyper_volume_;
		hyper_volume_ = NULL;
	}
}
std::vector<Solution*>SMSEMOA::selection(std::vector<Solution*>population) {
	return selection_operator_->execute(population);
}
std::vector<Solution*>SMSEMOA::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	std::vector<Solution*>new_solutions = crossover_operator_->execute(population);
	Solution* new_solution = mutation_operator_->execute(new_solutions[0]);
	offsprings.push_back(new_solution);
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	return offsprings;
}
std::vector<Solution*>SMSEMOA::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	std::vector<Solution*>join_population = PointerOperator::join(population, offsprings);
	FastNonDominatedRanking* ranking = new FastNonDominatedRanking();
	ranking->compute_ranking(join_population);
	for (int j = 0; j < join_population.size(); j++) {
		join_population[j]->hv_contribution_ = 0.0;
	}
	std::vector<Solution*>last_front = ranking->get_sub_front(ranking->get_number_of_subfronts() - 1);
	if (last_front.size() > 1) {
		std::vector<std::vector<double>>front_values = write_objectives_to_matrix(last_front);
		int number_of_objectives = problem_->number_of_objectives_;
		// Step 1. Obtain the maximum and minimum values of the Pareto front
		std::vector<double>maximum_values = quality_indicator_->get_maximum_values(write_objectives_to_matrix(join_population), number_of_objectives);
		std::vector<double>minimum_values = quality_indicator_->get_minimum_values(write_objectives_to_matrix(join_population), number_of_objectives);
		// Step 2. Get the normalized front
		std::vector<std::vector<double>>normalized_front = quality_indicator_->get_normalized_front(front_values, maximum_values, minimum_values);
		// compute offsets for reference point in normalized space
		std::vector<double>offsets;
		for (int i = 0; i < maximum_values.size(); i++) {
			offsets.push_back(offset_ / (maximum_values[i] - minimum_values[i]));
		}
		// Step 3. Inverse the pareto front. This is needed because the original
		// metric by Zitzler is for maximization problems
		std::vector<std::vector<double>>inverted_front = quality_indicator_->get_inverted_front(normalized_front);
		// shift away from origin, so that boundary points also get a contribution > 0
		for (int i = 0; i < inverted_front.size(); i++) {
			for (int j = 0; j < inverted_front[i].size(); j++) {
				inverted_front[i][j] = inverted_front[i][j] + offsets[j];
			}
		}
		std::vector<double>contributions = hv_contributions(inverted_front);
		for (int i = 0; i < contributions.size(); i++) {
			last_front[i]->hv_contribution_ = contributions[i];
		}
		sort_population_->comparator_ = new SolutionAttributeComparator("hv_contribution", false);
		last_front = sort_population_->execute(last_front);
	}
	std::vector<Solution*>new_solutions;
	std::vector<Solution*>front;
	for (int i = 0; i < ranking->get_number_of_subfronts() - 1; i++) {
		front = ranking->get_sub_front(i);
		for (int j = 0; j < front.size(); j++)
			new_solutions.push_back(front[j]->__copy__());
	}
	for (int i = 0; i < last_front.size() - 1; i++)
		new_solutions.push_back(last_front[i]->__copy__());
	delete ranking;
	PointerOperator::clear(join_population);
	join_population.clear();
	return new_solutions;
}
std::vector<double>SMSEMOA::hv_contributions(std::vector<std::vector<double>>front) {
	int number_of_objectives = problem_->number_of_objectives_;
	std::vector<double>contributions;
	double hv;
	double** front_sub_set;
	std::vector<std::vector<double>>front_copy;
	double** total_front = new double* [front.size()];
	for (int i = 0; i < front.size(); i++) {
		front_copy.push_back(std::vector<double>());
		total_front[i] = new double[front[i].size()];
		for (int j = 0; j < front[i].size(); j++) {
			front_copy[i].push_back(front[i][j]);
			total_front[i][j] = front[i][j];
		}
	}
	double total_volume = hyper_volume_->calculate_hypervolume(total_front, (int)front.size(), number_of_objectives);
	for (int i = 0; i < front.size(); i++) {
		std::vector<double>evaluated_point;
		for (int j = 0; j < front_copy[i].size(); j++) {
			evaluated_point.push_back(front_copy[i][j]);
		}
		front_copy.erase(front_copy.begin() + i);
		/*Makes a copy in pointer of pointer format*/
		front_sub_set = new double* [front_copy.size()];
		for (int f = 0; f < front_copy.size(); f++) {
			front_sub_set[f] = new double[front_copy[f].size()];
			for (int c = 0; c < front_copy[f].size(); c++) {
				front_sub_set[f][c] = front_copy[f][c];
			}
		}
		// Step4. The hypervolume
		hv = hyper_volume_->calculate_hypervolume(front_sub_set, (int)front_copy.size(), number_of_objectives);
		contributions.push_back(total_volume - hv);
		// put point back position i
		front_copy.insert(front_copy.begin() + i, evaluated_point);
		for (int y = 0; y < front_copy.size() - 1; y++) {
			delete[] front_sub_set[y];
		}
		delete[] front_sub_set;
	}
	for (int y = 0; y < front.size(); y++) {
		delete[] total_front[y];
	}
	delete[] total_front;
	return contributions;
}
void SMSEMOA::after_initialization() {
	// Optional: Implementation if needed
}
void SMSEMOA::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>SMSEMOA::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
