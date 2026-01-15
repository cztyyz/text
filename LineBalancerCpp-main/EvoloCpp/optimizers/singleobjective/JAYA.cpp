#include "JAYA.h"

JAYABase::JAYABase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Jaya algorithm";
	termination_criterion_ = termination_criterion;
}
JAYABase::~JAYABase() {
	if (p_worst_ != NULL) {
		delete p_worst_;
		p_worst_ = NULL;
	}
}
std::vector<Solution*>JAYABase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>JAYABase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double r2 = random_->rand_double(0.0, 1.0);
			double value = population[j]->get_value(i) + r1 * (g_best_->get_value(i) - fabs(population[j]->get_value(i))) - r2 * (p_worst_->get_value(i) - fabs(population[j]->get_value(i)));
			offsprings[j]->set_value(i, value);
		}
	}
	return offsprings;
}
std::vector<Solution*>JAYABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void JAYABase::after_initialization() {
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	g_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__(); 
	problem_->g_best_ = g_best_;
	p_worst_ = worst_solution_selection_->execute(solutions_)[0]->__copy__();
}
void JAYABase::after_evolve() {
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
	delete p_worst_;
	p_worst_ = worst_solution_selection_->execute(solutions_)[0]->__copy__();
}
