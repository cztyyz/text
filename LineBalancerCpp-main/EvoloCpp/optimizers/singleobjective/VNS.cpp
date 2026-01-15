#include "VNS.h"

VNSBase::VNSBase(Problem* problem, std::vector<Mutation*>mutation_operator_list, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Variable neighborhood search";
	mutation_operator_list_ = mutation_operator_list;
	termination_criterion_ = termination_criterion;
	sub_max_iteration_ = 5;
}
VNSBase::~VNSBase() {
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		if (mutation_operator_list_[i] != NULL) {
			delete mutation_operator_list_[i];
			mutation_operator_list_[i] = NULL;
		}
	}
	mutation_operator_list_.clear();
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void VNSBase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void VNSBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void VNSBase::evolve() {
	offspring_population_size_ = 0;
	for (int k = 0; k < mutation_operator_list_.size(); k++) {
		int j = 0;
		while (true) {
			Solution* new_solution_ = mutation_operator_list_[k]->execute(solution_);
			evaluate_solution(new_solution_);
			offspring_population_size_ = offspring_population_size_ + 1;
			if (comparator_->compare(new_solution_, solution_) == -1) {
				j = 0;
				delete solution_;
				solution_ = new_solution_->__copy__();
				if (comparator_->compare(solution_, g_best_) == -1) {
					delete g_best_;
					g_best_ = solution_->__copy__(); 
					problem_->g_best_ = g_best_;
				}
			}
			delete new_solution_;
			j = j + 1;
			if (j >= sub_max_iteration_) {
				break;
			}
		}
	}
}
void VNSBase::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void VNSBase::after_evolve() {
	// Optional: Implementation if needed
}


VNSSA::VNSSA(Problem* problem, std::vector<Mutation*>mutation_operator_list, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Variable neighborhood search with simulated annealing_based acceptance";
	mutation_operator_list_ = mutation_operator_list;
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_ * (int)mutation_operator_list_.size();
}
VNSSA::~VNSSA() {
	for (int i = 0; i < mutation_operator_list_.size(); i++) {
		if (mutation_operator_list_[i] != NULL) {
			delete mutation_operator_list_[i];
			mutation_operator_list_[i] = NULL;
		}
	}
	mutation_operator_list_.clear();
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void VNSSA::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void VNSSA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void VNSSA::evolve() {
	for (int k = 0; k < mutation_operator_list_.size(); k++) {
		for (int j = 0; j < sub_max_iteration_; j++) {
			Solution* new_solution_ = mutation_operator_list_[k]->execute(solution_);
			evaluate_solution(new_solution_);
			double acceptance_probability = compute_acceptance_probability(
				solution_->objectives_[0], new_solution_->objectives_[0], temperature_
			);
			if (comparator_->compare(new_solution_, solution_) == -1) {
				delete solution_;
				solution_ = new_solution_->__copy__();
				if (comparator_->compare(solution_, g_best_) == -1) {
					delete g_best_;
					g_best_ = solution_->__copy__(); 
					problem_->g_best_ = g_best_;
				}
			}
			else if (acceptance_probability > PseudoRandom::rand_double(0.0, 1.0)) {
				delete solution_;
				solution_ = new_solution_->__copy__();
			}
			delete new_solution_;
		}
	}
	temperature_ *= cooling_rate_;
}
double VNSSA::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
	if (new_objective <= current_score) {
		return 1.0;
	}
	else {
		double t;
		if (temperature > minimum_temperature_) {
			t = temperature;
		}
		else {
			t = minimum_temperature_;
		}
		if (current_score == 0.0) {
			current_score += 1.0e-14;
		}
		double value = (new_objective - current_score) / (t * current_score);
		return exp(-1.0 * value);
	}
}
void VNSSA::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
}
void VNSSA::after_evolve() {
	// Optional: Implementation if needed
}
