#include "TLBO.h"

TLBOBase::TLBOBase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Teaching¨Clearning-based optimization";
	termination_criterion_ = termination_criterion;
	offspring_population_size_ = 2 * population_size_;
}
TLBOBase::~TLBOBase() {
}
std::vector<Solution*>TLBOBase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>TLBOBase::teacher_phase_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double* mean_position = new double[problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		mean_position[i] = 0.0;
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			mean_position[i] += population[j]->get_value(i) / (population_size_ * 1.0);
		}
	}
	for (int j = 0; j < population_size_; j++) {
		int TF = random_->rand_int(1, 2);
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double value = population[j]->get_value(i) + r1 * (g_best_->get_value(i) - TF * mean_position[i]);
			offsprings[j]->set_value(i, value);
		}
	}
	delete[] mean_position;
	return offsprings;
}
std::vector<Solution*>TLBOBase::learner_phase_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		int idx = random_->rand_int(0, (int)solutions_.size() - 1);
		do {
			idx = random_->rand_int(0, (int)solutions_.size() - 1);
		} while (idx == j);
		if (comparator_->compare(population[j], population[idx]) == 1) {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double r1 = random_->rand_double(0.0, 1.0);
				double value = population[j]->get_value(i) + r1 * (population[idx]->get_value(i) - population[j]->get_value(i));
				offsprings[j]->set_value(i, value);
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double r1 = random_->rand_double(0.0, 1.0);
				double value = population[j]->get_value(i) + r1 * (population[j]->get_value(i) - population[idx]->get_value(i));
				offsprings[j]->set_value(i, value);
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>TLBOBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void TLBOBase::evolve() {
	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = teacher_phase_reproduction(selected_solutions);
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
	selected_solutions = selection(solutions_);
	offsprings = learner_phase_reproduction(selected_solutions);
	evaluate(offsprings);
	new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();
}
