#include "NMRA.h"

NMRABase::NMRABase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Naked mole-rat algorithm";
	termination_criterion_ = termination_criterion;
	breeder_size_ = int(population_size_ / 5);
	pb_ = 0.5;
}
NMRABase::~NMRABase() {
}
std::vector<Solution*>NMRABase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>NMRABase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < breeder_size_; j++) {
		if (random_->rand_double(0.0, 1.0) > pb_) {
			double alpha = random_->rand_double(0.0, 1.0);
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double value = (1 - alpha) * population[j]->get_value(i) + alpha * (g_best_->get_value(i) - population[j]->get_value(i));
				offsprings[j]->set_value(i, value);
			}
		}
	}
	for (int j = breeder_size_; j < population_size_; j++) {
		int idx1 = random_->rand_int(breeder_size_, population_size_ - 1);
		int idx2 = random_->rand_int(breeder_size_, population_size_ - 1);
		while (idx1 == idx2) {
			idx1 = random_->rand_int(breeder_size_, population_size_ - 1);
			idx2 = random_->rand_int(breeder_size_, population_size_ - 1);
		}
		double alpha = random_->rand_double(0.0, 1.0);
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double value = population[j]->get_value(i) + alpha * (population[idx1]->get_value(i) - population[idx2]->get_value(i));
			offsprings[j]->set_value(i, value);
		}
	}
	return offsprings;
}
std::vector<Solution*>NMRABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void NMRABase::evolve() {
	solutions_ = sort_population_->execute(solutions_);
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


