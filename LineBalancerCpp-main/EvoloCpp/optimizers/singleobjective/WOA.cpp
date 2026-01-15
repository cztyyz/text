#include "WOA.h"
#define _USE_MATH_DEFINES
#include <math.h>

WOABase::WOABase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Whale optimization algorithm";
	termination_criterion_ = termination_criterion;
}
WOABase::~WOABase() {
}
std::vector<Solution*>WOABase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>WOABase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double alpha = 2.0 - (double)iterations_ * (2.0 / max_iterations_);
	for (int j = 0; j < population_size_; j++) {
		double r1 = PseudoRandom::rand_double(0.0, 1.0);
		double r2 = PseudoRandom::rand_double(0.0, 1.0);
		double a = 2.0 * alpha * r1 - alpha; // Eq. (2.3) in the paper
		double c = 2.0 * r2; // Eq. (2.4) in the paper
		double b = 1.0; // parameters in Eq. (2.5)
		double l = -2.0 * PseudoRandom::rand_double(0.0, 1.0) + 1.0;
		double p = PseudoRandom::rand_double(0.0, 1.0); // p in Eq. (2.6)
		for (int i = 0; i < offsprings[j]->size(); i++) {
			if (p < 0.5) {
				if (fabs(a) < 1.0) {
					double d_leader = fabs(c * g_best_->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, g_best_->get_value(i) - a * d_leader);
				}
				else {
					int idx = PseudoRandom::rand_int(0, population_size_ - 1);
					double d_idx = fabs(c * solutions_[idx]->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, offsprings[idx]->get_value(i) - a * d_idx);
				}
			}
			else {
				double d_leader2 = fabs(g_best_->get_value(i) - offsprings[j]->get_value(i));
				offsprings[j]->set_value(i, d_leader2 * exp(b * l) * cos(l * 2.0 * M_PI) + g_best_->get_value(i));
			}
		}
	}
	return offsprings;
}
std::vector<Solution*>WOABase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}


WOAHI::WOAHI(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : WOABase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Hybrid improved whale optimization algorithm";

	non_improvement_time_limit_ = 20;
	non_improvement_time_ = 0;
	number_of_new_solutions_ = population_size_ / 2;
}
WOAHI::~WOAHI() {
}
std::vector<Solution*>WOAHI::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double alpha = 2.0 + 2.0 * cos(M_PI / 2 * (1 + iterations_ / (max_iterations_ * 1.0)));
	double w = 0.5 + 0.5 * pow(iterations_ / (max_iterations_ * 1.0), 2);
	for (int j = 0; j < population_size_; j++) {
		double r1 = PseudoRandom::rand_double(0.0, 1.0);
		double r2 = PseudoRandom::rand_double(0.0, 1.0);
		double a = 2.0 * alpha * r1 - alpha; // Eq. (2.3) in the paper
		double c = 2.0 * r2; // Eq. (2.4) in the paper
		double b = 1.0; // parameters in Eq. (2.5)
		double l = -2.0 * PseudoRandom::rand_double(0.0, 1.0) + 1.0;
		double p = PseudoRandom::rand_double(0.0, 1.0); // p in Eq. (2.6)
		for (int i = 0; i < offsprings[j]->size(); i++) {
			if (p < 0.5) {
				if (fabs(a) < 1.0) {
					double d_leader = fabs(c * g_best_->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, w * g_best_->get_value(i) - a * d_leader);
				}
				else {
					int idx = PseudoRandom::rand_int(0, population_size_ - 1);
					double d_idx = fabs(c * solutions_[idx]->get_value(i) - solutions_[j]->get_value(i));
					offsprings[j]->set_value(i, offsprings[idx]->get_value(i) - a * d_idx);
				}
			}
			else {
				double d_leader2 = fabs(g_best_->get_value(i) - offsprings[j]->get_value(i));
				offsprings[j]->set_value(i, w * g_best_->get_value(i) + d_leader2 * exp(b * l) * cos(l * 2.0 * M_PI));
			}
		}
	}
	return offsprings;
}
void WOAHI::restart() {
	offspring_population_size_ = population_size_;
	if (non_improvement_time_ >= non_improvement_time_limit_) {
		non_improvement_time_ = 0;
		std::vector<int>idx_list;
		for (int i = 0; i < population_size_; i++) {
			idx_list.push_back(i);
		}
		std::random_shuffle(idx_list.begin(), idx_list.end());
		for (int i = 0; i < number_of_new_solutions_; i++) {
			delete solutions_[idx_list[i]];
			solutions_[idx_list[i]] = create_solution();
			evaluate_solution(solutions_[idx_list[i]]);
		}
		offspring_population_size_ += number_of_new_solutions_;
		idx_list.clear();
	}
}
void WOAHI::evolve() {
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
	restart();
}
void WOAHI::after_evolve() {
	non_improvement_time_ += 1;
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		non_improvement_time_ = 0;
		delete g_best_;
		g_best_ = p_best_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}