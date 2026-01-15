#include "DE.h"

DEBase::DEBase(Problem* problem, int population_size, Selection* selection, Crossover* crossover, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Differential evolution";
	selection_operator_ = selection;
	crossover_operator_ = crossover;
	termination_criterion_ = termination_criterion;
}
DEBase::~DEBase() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
}
std::vector<Solution*>DEBase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	std::vector<Solution*>parents;
	for (int j = 0; j < population_size_; j++) {
		selection_operator_->set_parameter("index_to_exclude", &j);
		parents = selection_operator_->execute(population);
		Solution* new_solution = crossover_operator_->execute(population[j], parents);
		offsprings.push_back(new_solution);
		parents.clear();
	}
	return offsprings;
}
std::vector<Solution*>DEBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void DEBase::evolve() {
	std::vector<Solution*>offsprings = reproduction(solutions_);
	evaluate(offsprings);
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	offsprings.clear();
	new_solutions.clear();
}