#include "MOABC.h"

MOABC::MOABC(Problem* problem, int population_size, Selection* selection, Mutation* mutation, TerminationCriterion* termination_criterion) : ABCBase(problem, population_size, selection, mutation, termination_criterion) {
	algorithm_name_ = "Multi-objective artificial bee colony";
	scout_time_ = 200;

	employed_bee_replacement_operator_ = new GreedyPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	onlooker_replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOABC::~MOABC() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (employed_bee_replacement_operator_ != NULL) {
		delete employed_bee_replacement_operator_;
		employed_bee_replacement_operator_ = NULL;
	}
	if (onlooker_replacement_operator_ != NULL) {
		delete onlooker_replacement_operator_;
		onlooker_replacement_operator_ = NULL;
	}
}
std::vector<Solution*>MOABC::employed_bee_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(employed_bee_replacement_operator_->replace(population, offsprings));
}
std::vector<Solution*>MOABC::onlooker_selection(std::vector<Solution*>population) {
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < population_size_; j++) {
		selected_solutions.push_back(selection_operator_->execute(population)[0]);
	}
	return selected_solutions;
}
std::vector<Solution*>MOABC::onlooker_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		Solution* new_solution = mutation_operator_->execute(population[j]);
		if (identical_solutions_comparator_->compare(population[j], new_solution) != 0) {
			new_solution->survive_time_ = 0;
		}
		else {
			new_solution->survive_time_ = population[j]->survive_time_;
		}
		offsprings.push_back(new_solution);
	}
	return offsprings;
}
std::vector<Solution*>MOABC::onlooker_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(onlooker_replacement_operator_->replace(population, offsprings));
}
void MOABC::evolve() {
	offspring_population_size_ = 2 * population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}

	std::vector<Solution*>selected_solutions = employed_bee_selection(solutions_);
	std::vector<Solution*>offsprings = employed_bee_reproduction(selected_solutions);
	evaluate(offsprings);
	std::vector<Solution*>new_solutions = employed_bee_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	offsprings.clear();
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	selected_solutions.clear();

	selected_solutions = onlooker_selection(solutions_);
	offsprings = onlooker_reproduction(selected_solutions);
	evaluate(offsprings);
	new_solutions = onlooker_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	offsprings.clear();
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	selected_solutions.clear();

	scout_phase();
}
void MOABC::after_initialization() {
	// Optional: Implementation if needed
}
void MOABC::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOABC::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}


IMOABC::IMOABC(Problem* problem, int population_size, Selection* selection, Crossover* crossover, Mutation* mutation, TerminationCriterion* termination_criterion) : MOABC(problem, population_size, selection, mutation, termination_criterion) {
	algorithm_name_ = "Improved multi-objective artificial bee colony";
	crossover_operator_ = crossover;
	leaders_archive_ = new NonDominatedSolutionsArchive();

	scout_time_ = 200;
}
IMOABC::~IMOABC() {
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
	if (employed_bee_replacement_operator_ != NULL) {
		delete employed_bee_replacement_operator_;
		employed_bee_replacement_operator_ = NULL;
	}
	if (onlooker_replacement_operator_ != NULL) {
		delete onlooker_replacement_operator_;
		onlooker_replacement_operator_ = NULL;
	}
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
}
void IMOABC::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	for (int j = 0; j < population_size_; j++) {
		leaders_archive_->add(solutions_[j]);
	}
}
std::vector<Solution*>IMOABC::employed_bee_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j += 1) {
		std::vector<Solution*>parents;
		parents.push_back(population[j]);
		parents.push_back(selection_operator_->execute(population)[0]);
		std::vector<Solution*>new_solutions = crossover_operator_->execute(parents);
		Solution* new_solution = new_solutions[0]->__copy__();
		if (identical_solutions_comparator_->compare(population[j], new_solution) != 0) {
			new_solution->survive_time_ = 0;
		}
		else {
			new_solution->survive_time_ = population[j]->survive_time_;
		}
		offsprings.push_back(new_solution);
		PointerOperator::clear(new_solutions);
		new_solutions.clear();
		parents.clear();
	}
	return offsprings;
}
void IMOABC::scout_phase() {
	int worst_solution_index = 0;
	for (int j = 0; j < population_size_; j++) {
		if (solutions_[worst_solution_index]->survive_time_ < solutions_[j]->survive_time_) {
			worst_solution_index = j;
		}
	}
	for (int j = 0; j < population_size_; j++) {
		if ((j == worst_solution_index) && (solutions_[j]->survive_time_ >= scout_time_)) {
			offspring_population_size_ += 1;
			int idx = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
			delete solutions_[j];
			solutions_[j] = leaders_archive_->solution_list_[idx]->__copy__();
			solutions_[j]->survive_time_ = 0;
		}
	}
}
void IMOABC::evolve() {
	offspring_population_size_ = 2 * population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
	std::vector<Solution*>selected_solutions = employed_bee_selection(solutions_);
	std::vector<Solution*>offsprings = employed_bee_reproduction(selected_solutions);
	evaluate(offsprings);
	for (int j = 0; j < population_size_; j++) {
		leaders_archive_->add(offsprings[j]);
	}
	std::vector<Solution*>new_solutions = employed_bee_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	offsprings.clear();
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	selected_solutions.clear();

	selected_solutions = onlooker_selection(solutions_);
	offsprings = onlooker_reproduction(selected_solutions);
	evaluate(offsprings);
	for (int j = 0; j < population_size_; j++) {
		leaders_archive_->add(offsprings[j]);
	}
	new_solutions = onlooker_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	offsprings.clear();
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	selected_solutions.clear();

	scout_phase();
}