#include "MFO.h"
#define _USE_MATH_DEFINES
#include <math.h>

MFOBase::MFOBase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Moth-flame optimization";
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationSelectionReplacement(comparator_->__copy__());
	termination_criterion_ = termination_criterion;
}
MFOBase::~MFOBase() {
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
}
void MFOBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	for (int j = 0; j < population_size_; j++) {
		local_best_solutions_.push_back(solutions_[j]->__copy__());
	}
	local_best_solutions_ = sort_population_->execute(local_best_solutions_);
}
std::vector<Solution*>MFOBase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>MFOBase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	int num_flame = (int)round(population_size_ - (iterations_ + 1) * ((double)(population_size_ - 1) / (double)max_iterations_));
	double a = -1.0 + (double)(iterations_ + 1) * (-1.0 / (double)max_iterations_);
	double b = 1.0;
	for (int j = 0; j < population_size_; j++) {
		if (j <= num_flame) {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double distance_to_flame = fabs(local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i));
				double t = (a - 1.0) * random_->rand_double(0.0, 1.0) + 1.0;
				offsprings[j]->set_value(i, distance_to_flame * exp(b * t) * cos(t * 2.0 * M_PI) + local_best_solutions_[j]->get_value(i));
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->size(); i++) {
				double distance_to_flame = fabs(local_best_solutions_[num_flame]->get_value(i) - offsprings[j]->get_value(i));
				double t = (a - 1.0) * random_->rand_double(0.0, 1.0) + 1.0;
				offsprings[j]->set_value(i, distance_to_flame * exp(b * t) * cos(t * 2.0 * M_PI) + local_best_solutions_[num_flame]->get_value(i));
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>MFOBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void MFOBase::evolve() {
	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = reproduction(selected_solutions);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(offsprings);
	std::vector<Solution*>new_best_solutions = replacement(local_best_solutions_, offsprings);
	PointerOperator::clear(local_best_solutions_);
	local_best_solutions_.clear();
	local_best_solutions_ = PointerOperator::deep_copy(new_best_solutions);
	PointerOperator::clear(offsprings);
	offsprings.clear();
	PointerOperator::clear(new_best_solutions);
	new_best_solutions.clear();
	selected_solutions.clear();
}
