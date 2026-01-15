#include "ES.h"

ESBase::ESBase(Problem* problem, int population_size, int offspring_population_size, Mutation* mutation, bool elitist, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Elitist evolution Strategy";
	offspring_population_size_ = offspring_population_size;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	elitist_ = elitist;
}
ESBase::~ESBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
std::vector<Solution*>ESBase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>ESBase::reproduction(std::vector<Solution*>population) {
	population = sort_population_->execute(population);
	std::vector<Solution*>offsprings;
	for (int k = 0; k < std::max(1, int(offspring_population_size_ / (population_size_ * 1.0))); k++) {
		for (int j = 0; j < population.size(); j++) {
			Solution* new_solution = mutation_operator_->execute(population[j]);
			offsprings.push_back(new_solution);
			if (offsprings.size() >= offspring_population_size_) {
				break;
			}
		}
		if (offsprings.size() >= offspring_population_size_) {
			break;
		}
	}
	return offsprings;
}
std::vector<Solution*>ESBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	if (elitist_) {
		std::vector<Solution*>join_population(population);
		join_population.insert(join_population.end(), offsprings.begin(), offsprings.end());
		join_population = sort_population_->execute(join_population);
		std::vector<Solution*>new_solutions;
		for (int j = 0; j < population_size_; j++) {
			new_solutions.push_back(join_population[j]);
		}
		join_population.clear();
		return PointerOperator::deep_copy(new_solutions);
	}
	else {
		offsprings = sort_population_->execute(offsprings);
		std::vector<Solution*>new_solutions;
		for (int j = 0; j < offsprings.size(); j++) {
			new_solutions.push_back(offsprings[j]);
			if (new_solutions.size() >= population_size_) {
				break;
			}
		}
		if (new_solutions.size() < population_size_) {
			population = sort_population_->execute(population);
			for (int j = 0; j < population.size(); j++) {
				new_solutions.push_back(population[j]);
				if (new_solutions.size() >= population_size_) {
					break;
				}
			}
		}
		return PointerOperator::deep_copy(new_solutions);
	}
}
