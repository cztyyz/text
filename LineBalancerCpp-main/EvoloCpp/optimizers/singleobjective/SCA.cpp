#include "SCA.h"
#define _USE_MATH_DEFINES
#include <math.h>

SCABase::SCABase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Sine cosine algorithm";
	termination_criterion_ = termination_criterion;
}
SCABase::~SCABase() {
}
std::vector<Solution*>SCABase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>SCABase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double a = 2.0;
	double r1 = a - (iterations_ + 1) * a / double(max_iterations_);
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			double r2 = 2 * M_PI * PseudoRandom::rand_double(0.0, 1.0);
			double r3 = 2 * PseudoRandom::rand_double(0.0, 1.0);
			double r4 = PseudoRandom::rand_double(0.0, 1.0);
			if (r4 < 0.5) {
				double value = population[j]->get_value(i) + r1 * sin(r2) * fabs(r3 * g_best_->get_value(i) - population[j]->get_value(i));
				offsprings[j]->set_value(i, value);
			}
			else {
				double value = population[j]->get_value(i) + r1 * cos(r2) * fabs(r3 * g_best_->get_value(i) - population[j]->get_value(i));
				offsprings[j]->set_value(i, value);
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>SCABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(offsprings);
}
void SCABase::evolve() {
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


