#include "BA.h"

BABase::BABase(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Bee algorithm";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	num_of_elite_bees_ = 2;
	num_of_selected_bees_ = 9;
	neighbor_size_of_elite_bee_ = 5;
	neighbor_size_of_selected_bee_ = 1;
	offspring_population_size_ = num_of_elite_bees_ * neighbor_size_of_elite_bee_ + (num_of_selected_bees_ - num_of_elite_bees_) * neighbor_size_of_selected_bee_ + population_size_ - num_of_selected_bees_;
}
BABase::~BABase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void BABase::onlooker_phase() {
	solutions_ = sort_population_->execute(solutions_);
	for (int j = 0; j < num_of_elite_bees_; j++) {
		std::vector<Solution*>neighbors;
		for (int k = 0; k < neighbor_size_of_elite_bee_; k++) {
			neighbors.push_back(mutation_operator_->execute(solutions_[j]));
		}
		evaluate(neighbors);
		neighbors = sort_population_->execute(neighbors);
		if (comparator_->compare(neighbors[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = neighbors[0]->__copy__();
		}
		PointerOperator::clear(neighbors);
		neighbors.clear();
	}
	for (int j = num_of_elite_bees_; j < num_of_selected_bees_; j++) {
		std::vector<Solution*>neighbors;
		for (int k = 0; k < neighbor_size_of_selected_bee_; k++) {
			neighbors.push_back(mutation_operator_->execute(solutions_[j]));
		}
		evaluate(neighbors);
		neighbors = sort_population_->execute(neighbors);
		if (comparator_->compare(neighbors[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = neighbors[0]->__copy__();
		}
		PointerOperator::clear(neighbors);
		neighbors.clear();
	}
}
void BABase::scout_phase() {
	for (int j = num_of_selected_bees_; j < population_size_; j++) {
		delete solutions_[j];
		solutions_[j] = problem_->create_solution();
		evaluate_solution(solutions_[j]);
	}
}
void BABase::evolve() {
	onlooker_phase();
	scout_phase();
}


IBA::IBA(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Improved bee algorithm";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	num_of_elite_bees_ = 2;
	num_of_selected_bees_ = 9;
	neighbor_size_of_elite_bee_ = 5;
	neighbor_size_of_selected_bee_ = 1;
	scout_time_ = 10;
	neighbour_size_ = 10;
	offspring_population_size_ = num_of_elite_bees_ * neighbor_size_of_elite_bee_ + (num_of_selected_bees_ - num_of_elite_bees_) * neighbor_size_of_selected_bee_;
}
IBA::~IBA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void IBA::onlooker_phase() {
	solutions_ = sort_population_->execute(solutions_);
	for (int j = 0; j < num_of_elite_bees_; j++) {
		for (int k = 0; k < neighbor_size_of_elite_bee_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) != 0) {
				new_solution->survive_time_ = 0;
			}
			else {
				new_solution->survive_time_ = solutions_[j]->survive_time_;
			}
			if (comparator_->compare(new_solution, solutions_[j]) == -1) {
				delete solutions_[j];
				solutions_[j] = new_solution->__copy__();
			}
			delete new_solution;
			new_solution = NULL;
		}
	}
	for (int j = num_of_elite_bees_; j < num_of_selected_bees_; j++) {
		for (int k = 0; k < neighbor_size_of_selected_bee_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) != 0) {
				new_solution->survive_time_ = 0;
			}
			else {
				new_solution->survive_time_ = solutions_[j]->survive_time_;
			}
			if (comparator_->compare(new_solution, solutions_[j]) == -1) {
				delete solutions_[j];
				solutions_[j] = new_solution->__copy__();
			}
			delete new_solution;
			new_solution = NULL;
		}
	}
}
void IBA::scout_phase() {
	/*
	for (int j = num_of_selected_bees_; j < population_size_; j++) {
		delete solutions_[j];
		solutions_[j] = problem_->create_solution();
		evaluate_solution(solutions_[j]);
	}
	*/

	for (int j = num_of_selected_bees_; j < population_size_; j++) {
		int idx = random_->rand_int(0, num_of_selected_bees_ - 1);
		std::vector<Solution*>neighbors;
		for (int i = 0; i < neighbour_size_; i++) {
			neighbors.push_back(mutation_operator_->execute(solutions_[idx]));
		}
		evaluate(neighbors);
		neighbors = sort_population_->execute(neighbors);
		for (int i = 0; i < neighbour_size_; i++) {
			if (identical_solutions_comparator_->compare(neighbors[i], solutions_[idx]) != 0) {
				delete solutions_[j];
				solutions_[j] = neighbors[i]->__copy__();
				break;
			}
		}
		PointerOperator::clear(neighbors);
		neighbors.clear();
		offspring_population_size_ += neighbour_size_;
	}
	/*
	for (int j = 0; j < num_of_elite_bees_; j++) {
		if (solutions_[j]->survive_time_ >= scout_time_) {
			std::vector<Solution*>neighbors;
			for (int i = 0; i < neighbour_size_; i++) {
				neighbors.push_back(mutation_operator_->execute(solutions_[j]));
			}
			evaluate(neighbors);
			neighbors = sort_population_->execute(neighbors);
			for (int i = 0; i < neighbour_size_; i++) {
				if (identical_solutions_comparator_->compare(neighbors[i], solutions_[j]) != 0) {
					delete solutions_[j];
					solutions_[j] = neighbors[i]->__copy__();
					break;
				}
			}
			PointerOperator::clear(neighbors);
			neighbors.clear();
			offspring_population_size_ += neighbour_size_;
		}
	}
	*/
}
void IBA::evolve() {
	offspring_population_size_ = num_of_elite_bees_ * neighbor_size_of_elite_bee_ + (num_of_selected_bees_ - num_of_elite_bees_) * neighbor_size_of_selected_bee_;
	for (int j = num_of_selected_bees_; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
	onlooker_phase();
	scout_phase();
}
void IBA::after_evolve() {
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__(); 
		problem_->g_best_ = g_best_; 
	}

	std::vector<Solution*>new_solutions = restart_operator_->execute(solutions_);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(new_solutions);
}