#include "MA.h"

MABase::MABase(Problem* problem, int population_size, int offspring_population_size, Selection* selection, Crossover* crossover,
	Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Memetic algorithm";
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
	neighbour_size_ = 10;
}
MABase::~MABase() {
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
std::vector<Solution*>MABase::selection(std::vector<Solution*>population) {
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < mating_pool_size_; j++) {
		selected_solutions.push_back(selection_operator_->execute(population)[0]);
	}
	return selected_solutions;
}
std::vector<Solution*>MABase::reproduction(std::vector<Solution*>population) {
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
std::vector<Solution*>MABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void MABase::local_search() {
	for (int j = 0; j < population_size_; j++) {
		std::vector<Solution*>neighbors;
		for (int k = 0; k < neighbour_size_; k++) {
			neighbors.push_back(mutation_operator_->execute(solutions_[j]));
		}
		evaluate(neighbors);
		neighbors = sort_population_->execute(neighbors);
		offspring_population_size_ = offspring_population_size_ + neighbour_size_;
		if (comparator_->compare(neighbors[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = neighbors[0]->__copy__();
		}
		PointerOperator::clear(neighbors);
		neighbors.clear();
	}
}
void MABase::evolve() {
	offspring_population_size_ = population_size_;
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
	local_search();
}