#include "GWO.h"

GWOBase::GWOBase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Grey wolf optimizer";
	termination_criterion_ = termination_criterion;
}
GWOBase::~GWOBase() {
	if (alpha_solution_ != NULL) {
		delete alpha_solution_;
		alpha_solution_ = NULL;
	}
	if (beta_solution_ != NULL) {
		delete beta_solution_;
		beta_solution_ = NULL;
	}
	if (delta_solution_ != NULL) {
		delete delta_solution_;
		delta_solution_ = NULL;
	}
}
void GWOBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	solutions_ = sort_population_->execute(solutions_);
	alpha_solution_ = solutions_[0]->__copy__();
	beta_solution_ = solutions_[1]->__copy__();
	delta_solution_ = solutions_[2]->__copy__();
}
void GWOBase::update_leaders() {
	for (int j = 0; j < population_size_; j++) {
		if (comparator_->compare(solutions_[j], alpha_solution_)) {
			delete delta_solution_;
			delta_solution_ = NULL;
			delta_solution_ = beta_solution_->__copy__();
			delete beta_solution_;
			beta_solution_ = NULL;
			beta_solution_ = alpha_solution_->__copy__();
			delete alpha_solution_;
			alpha_solution_ = NULL;
			alpha_solution_ = solutions_[j]->__copy__();
		}
		else if (comparator_->compare(solutions_[j], beta_solution_)) {
			delete delta_solution_;
			delta_solution_ = NULL;
			delta_solution_ = beta_solution_->__copy__();
			delete beta_solution_;
			beta_solution_ = NULL;
			beta_solution_ = solutions_[j]->__copy__();
		}
		else if (comparator_->compare(solutions_[j], delta_solution_)) {
			delete delta_solution_;
			delta_solution_ = NULL;
			delta_solution_ = solutions_[j]->__copy__();
		}
	}
}
std::vector<Solution*>GWOBase::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>GWOBase::reproduction(std::vector<Solution*>population) {
	double a = 2.0 - (double)iterations_ * (2.0 / max_iterations_);
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double r2 = random_->rand_double(0.0, 1.0);
			double a1 = 2.0 * a * r1 - a; // Equation (3.3)
			double c1 = 2.0 * r2; // Equation (3.4)
			double d_alpha = fabs(c1 * alpha_solution_->get_value(i) - population[j]->get_value(i));
			double x1 = alpha_solution_->get_value(i) - a1 * d_alpha; // Equation (3.6)-part 1
			r1 = random_->rand_double(0.0, 1.0);
			r2 = random_->rand_double(0.0, 1.0);
			double a2 = 2.0 * a * r1 - a; // Equation (3.3)
			double c2 = 2.0 * r2; // Equation (3.4)
			double d_beta = fabs(c2 * beta_solution_->get_value(i) - population[j]->get_value(i));
			double x2 = beta_solution_->get_value(i) - a2 * d_beta; // Equation (3.6)-part 2
			r1 = random_->rand_double(0.0, 1.0);
			r2 = random_->rand_double(0.0, 1.0);
			double a3 = 2.0 * a * r1 - a; // Equation (3.3)
			double c3 = 2.0 * r2; // Equation (3.4)
			double d_delta = fabs(c3 * delta_solution_->get_value(i) - population[j]->get_value(i));
			double x3 = delta_solution_->get_value(i) - a3 * d_delta; // Equation (3.5)-part 3
			offsprings[j]->set_value(i, (x1 + x2 + x3) / 3.0); // Equation (3.7)
		}
	}
	return offsprings;
}
std::vector<Solution*>GWOBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(offsprings);
}
void GWOBase::evolve() {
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
	update_leaders();
}


GWORW::GWORW(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : GWOBase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Random walk grey wolf optimizer";
	offspring_population_size_ = population_size_ + 3;
}
GWORW::~GWORW() {
	if (alpha_solution_ != NULL) {
		delete alpha_solution_;
		alpha_solution_ = NULL;
	}
	if (beta_solution_ != NULL) {
		delete beta_solution_;
		beta_solution_ = NULL;
	}
	if (delta_solution_ != NULL) {
		delete delta_solution_;
		delta_solution_ = NULL;
	}
}
std::vector<Solution*>GWORW::random_walk() {
	double a = 2.0 - (double)iterations_ * (2.0 / max_iterations_);
	std::vector<Solution*>offspring_leaders;
	offspring_leaders.push_back(alpha_solution_->__copy__());
	offspring_leaders.push_back(beta_solution_->__copy__());
	offspring_leaders.push_back(delta_solution_->__copy__());
	for (int j = 0; j < offspring_leaders.size(); j++) {
		for (int i = 0; i < offspring_leaders[j]->size(); i++) {
			double value = offspring_leaders[j]->get_value(i) + a * random_->rand_cauchy_distribution();
			offspring_leaders[j]->set_value(i, value);
		}
	}
	return offspring_leaders;
}
std::vector<Solution*>GWORW::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void GWORW::evolve() {
	std::vector<Solution*>leaders;
	leaders.push_back(alpha_solution_->__copy__());
	leaders.push_back(beta_solution_->__copy__());
	leaders.push_back(delta_solution_->__copy__());
	std::vector<Solution*>offspring_leaders_ = random_walk();
	evaluate(offspring_leaders_);
	std::vector<Solution*>new_leaders_ = replacement(leaders, offspring_leaders_);
	delete alpha_solution_;
	delete beta_solution_;
	delete delta_solution_;
	alpha_solution_ = new_leaders_[0]->__copy__();
	beta_solution_ = new_leaders_[1]->__copy__();
	delta_solution_ = new_leaders_[2]->__copy__();
	PointerOperator::clear(leaders);
	PointerOperator::clear(offspring_leaders_);
	PointerOperator::clear(new_leaders_);
	leaders.clear();
	offspring_leaders_.clear();
	new_leaders_.clear();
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
	update_leaders();
}
