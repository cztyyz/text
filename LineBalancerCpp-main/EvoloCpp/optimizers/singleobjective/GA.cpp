#include "GA.h"

GABase::GABase(Problem* problem, int population_size, int offspring_population_size, Selection* selection, Crossover* crossover,
	Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Genetic algorithm";
	offspring_population_size_ = offspring_population_size;
	selection_operator_ = selection;
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationSelectionReplacement(comparator_->__copy__());
	termination_criterion_ = termination_criterion;
	mating_pool_size_ = (offspring_population_size_ * crossover_operator_->get_number_of_parents()) / crossover_operator_->get_number_of_children();
	if (mating_pool_size_ < crossover_operator_->get_number_of_children()) {
		mating_pool_size_ = crossover_operator_->get_number_of_children();
	}
}
GABase::~GABase() {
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
std::vector<Solution*>GABase::selection(std::vector<Solution*>population) {
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < mating_pool_size_; j++) {
		selected_solutions.push_back(selection_operator_->execute(population)[0]);
	}
	return selected_solutions;
}
std::vector<Solution*>GABase::reproduction(std::vector<Solution*>population) {
	int number_of_parents = crossover_operator_->get_number_of_parents();
	int number_of_children = crossover_operator_->get_number_of_children();
	std::vector<Solution*>offsprings;
	for (int j = 0; j < offspring_population_size_; j += number_of_parents) {
		std::vector<Solution*>parents;
		for (int k = 0; k < number_of_parents; k++) {
			parents.push_back(population[j + k]);
		}
		std::vector<Solution*>new_solutions = crossover_operator_->execute(parents);
		for (int k = 0; k < number_of_children; k++) {
			Solution* new_solution = mutation_operator_->execute(new_solutions[k]);
			offsprings.push_back(new_solution);
			if (offsprings.size() >= offspring_population_size_) {
				break;
			}
		}
		PointerOperator::clear(new_solutions);
		new_solutions.clear();
		parents.clear();
	}
	return offsprings;
}
std::vector<Solution*>GABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}


GAElite::GAElite(Problem* problem, int population_size, int offspring_population_size, Selection* selection,
	Crossover* crossover, Mutation* mutation, TerminationCriterion* termination_criterion) : GABase(problem, population_size, offspring_population_size, selection, crossover, mutation, termination_criterion) {
	algorithm_name_ = "Elite genetic algorithm";
}
GAElite::~GAElite() {
}
std::vector<Solution*>GAElite::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	population = sort_population_->execute(population);
	std::vector<Solution*>new_solutions;
	for (int j = 0; j < population_size_ - offspring_population_size_; j++) {
		new_solutions.push_back(population[j]);
	}
	for (int j = 0; j < offspring_population_size_; j++) {
		new_solutions.push_back(offsprings[j]);
	}
	return PointerOperator::deep_copy(new_solutions);
}


IGA::IGA(Problem* problem, int population_size, int offspring_population_size, Selection* selection,
	Crossover* crossover, Mutation* mutation, TerminationCriterion* termination_criterion) : GABase(problem, population_size, offspring_population_size, selection, crossover, mutation, termination_criterion) {
	algorithm_name_ = "Improved genetic algorithm";
	scout_time_ = 10;
	neighbour_size_ = 10;
	local_search_probability_ = 0.1;
}
IGA::~IGA() {
}
void IGA::scout_phase() {
	for (int j = 0; j < population_size_; j++) {
		if (solutions_[j]->survive_time_ >= scout_time_) {
			std::vector<Solution*>neighbors;
			for (int i = 0; i < neighbour_size_; i++) {
				neighbors.push_back(mutation_operator_->execute(solutions_[j]));
			}
			evaluate(neighbors);
			neighbors = sort_population_->execute(neighbors);
			for (int i = 0; i < neighbour_size_; i++) {
				if (identical_solutions_comparator_->compare(neighbors[i], solutions_[j]) != 0) {
					delete solutions_[j];
					solutions_[j] = neighbors[i]->__copy__();
					break;
				}
			}
			PointerOperator::clear(neighbors);
			neighbors.clear();
			offspring_population_size_ += neighbour_size_;
		}
	}
}
void IGA::local_search() {
	for (int j = 0; j < population_size_; j++) {
		if (random_->rand_double(0.0, 1.0) < local_search_probability_) {
			for (int i = 0; i < problem_->number_of_variables_; i++) {
				Solution* new_solution = mutation_operator_->execute(solutions_[j]);
				if (identical_solutions_comparator_->compare(solutions_[j], new_solution) != 0) {
					new_solution->survive_time_ = 0;
				}
				else {
					new_solution->survive_time_ = solutions_[j]->survive_time_;
				}
				evaluate_solution(new_solution);
				offspring_population_size_ += 1;
				if (comparator_->compare(new_solution, solutions_[j]) == -1) {
					delete solutions_[j];
					solutions_[j] = new_solution->__copy__();
				}
				delete new_solution;
				new_solution = NULL;
			}
		}
	}
}
void IGA::evolve() {
	offspring_population_size_ = population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}

	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = reproduction(selected_solutions);
	evaluate(offsprings);
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();

	scout_phase();
	local_search();
}
void IGA::after_evolve() {
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__();
		problem_->g_best_ = g_best_;
	}

	std::vector<Solution*>new_solutions = restart_operator_->execute(solutions_);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(new_solutions);
}
