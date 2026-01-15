#include "MOCHC.h"

MOCHC::MOCHC(Problem* problem, int population_size, Selection* selection, Crossover* crossover,
	Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "MOCHC";
	selection_operator_ = selection;
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	termination_criterion_ = termination_criterion;
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
};
MOCHC::~MOCHC() {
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
}
bool MOCHC::equals_solutions(Solution* solution1, Solution* solution2) {
	for (int i = 0; i < solution1->number_of_variables_; i++) {
		BinaryArray* b1, * b2;
		b1 = (BinaryArray*)solution1->variables_[i];
		b2 = (BinaryArray*)solution2->variables_[i];
		bool found = true;
		for (int bit = 0; bit < b1->get_number_of_bits(); bit++) {
			if (b1->get_ith(bit) != b2->get_ith(bit)) {
				return false;
			}
		}
	}
	return true;
}
bool MOCHC::exist(Solution* solution1, std::vector<Solution*>population2) {
	for (int i = 0; i < population2.size(); i++) {
		if (equals_solutions(solution1, population2[i]))
			return true;
	}
	return false;
}
bool MOCHC::equals(std::vector<Solution*>population1, std::vector<Solution*>population2) {
	if (population1.size() != population2.size())
		return false;
	for (int i = 0; i < population1.size(); i++) {
		if (!exist(population1[i], population2))
			return false;
	}
	return true;
}
int MOCHC::hamming_distance(Solution* solution1, Solution* solution2) {
	int distance = 0;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		BinaryArray* varFrom1, * varFrom2;
		varFrom1 = (BinaryArray*)solution1->variables_[i];
		varFrom2 = (BinaryArray*)solution2->variables_[i];
		distance += varFrom1->hamming_distance(varFrom2);
	}
	return distance;
}
void MOCHC::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	convergence_value = *(int*)get_input_parameter("convergence_value");
	initial_convergence_count = *(double*)get_input_parameter("initial_convergence_count");
	preserved_population = *(double*)get_input_parameter("preserved_population");
	crowding_comparator = new RankingAndCrowdingDistanceComparator();
	Solution* solution = create_solution();
	variable_size = 0;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		BinaryArray* binary_array;
		binary_array = (BinaryArray*)solution->variables_[i];
		variable_size += binary_array->get_number_of_bits();
	}
	delete solution;
	solution = NULL;
	minimum_distance = (int)std::floor(initial_convergence_count * variable_size);
}
std::vector<Solution*>MOCHC::reproduction(std::vector<Solution*>population) {
	offspring_population_size_ = 0;
	std::vector<Solution*>offsprings;
	std::vector<Solution*>parents;
	for (int i = 0; i < population.size() / 2; i++) {
		parents.push_back(selection_operator_->execute(population)[0]);
		parents.push_back(selection_operator_->execute(population)[0]);
		if (hamming_distance(parents[0], parents[1]) >= minimum_distance) {
			std::vector<Solution*>new_solutions = crossover_operator_->execute(parents);
			evaluate(new_solutions);
			offspring_population_size_ += 2;
			offsprings.insert(offsprings.end(), new_solutions.begin(), new_solutions.end());
		}
		parents.clear();
	}
	return offsprings;
}
std::vector<Solution*>MOCHC::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	std::vector<Solution*>new_solutions = PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
	if (equals(population, new_solutions)) {
		minimum_distance -= 1;
	}
	if (minimum_distance <= -convergence_value) {
		minimum_distance = (int)(1.0 / variable_size * (1 - 1.0 / variable_size) * variable_size);
		int preserve = (int)std::floor(preserved_population * population_size_);
		PointerOperator::clear(new_solutions);
		new_solutions.clear();
		sort_population_->comparator_ = new RankingAndCrowdingDistanceComparator();
		population = sort_population_->execute(population);
		for (int i = 0; i < preserve; i++) {
			new_solutions.push_back(population[i]->__copy__());
		}
		for (int i = preserve; i < population_size_; i++) {
			Solution* new_solution = mutation_operator_->execute(population[i]);
			evaluate_solution(new_solution);
			new_solutions.push_back(new_solution);
		}
	}
	return new_solutions;
}
void MOCHC::evolve() {
	std::vector<Solution*>offsprings = reproduction(solutions_);
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	offsprings.clear();
	new_solutions.clear();
}
void MOCHC::after_initialization() {
	// Optional: Implementation if needed
}
void MOCHC::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOCHC::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
