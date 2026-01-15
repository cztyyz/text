#include "SSO.h"

SSOBase::SSOBase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Salp swarm optimization";
	termination_criterion_ = termination_criterion;
}
SSOBase::~SSOBase() {
}
std::vector<Solution*>SSOBase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>SSOBase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double c1 = 2 * exp(-pow(4 * (iterations_ + 1) / max_iterations_, 2));
	for (int j = 0; j < population_size_; j++) {
		if (j < population_size_ / 2) {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				double c2 = PseudoRandom::rand_double(0.0, 1.0);
				double c3 = PseudoRandom::rand_double(0.0, 1.0);
				if (PseudoRandom::rand_double(0.0, 1.0) < 0.5) {
					double value = g_best_->get_value(i) + c1 * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * c2 + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
				else {
					double value = g_best_->get_value(i) - c1 * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * c2 + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				double value = (population[j]->get_value(i) + population[j - 1]->get_value(i)) / 2.0;
				offsprings[j]->set_value(i, value);
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>SSOBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(offsprings);
}
void SSOBase::evolve() {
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
}


