#include "AOA.h"

AOABase::AOABase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Arithmetic optimization algorithm";
	termination_criterion_ = termination_criterion;
	alpha_ = 5;
	miu_ = 0.5;
	moa_min_ = 0.2;
	moa_max_ = 0.9;
	__EPS_ = 1.0e-14;
}
AOABase::~AOABase() {
}
std::vector<Solution*>AOABase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>AOABase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double moa = moa_min_ + (iterations_ + 1) * ((moa_max_ - moa_min_) / double(max_iterations_));
	double mop = 1 - pow((iterations_ + 1), 1.0 / double(alpha_)) / pow(max_iterations_, 1.0 / double(alpha_));
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double r2 = random_->rand_double(0.0, 1.0);
			double r3 = random_->rand_double(0.0, 1.0);
			if (r1 >moa) {
				if (r2 < 0.5) {
					double value = g_best_->get_value(i) / (mop + __EPS_) * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
				else {
					double value = g_best_->get_value(i) * mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
			}
			else {
				if (r3 < 0.5) {
					double value = g_best_->get_value(i) - mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
				else {
					double value = g_best_->get_value(i) + mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>AOABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
