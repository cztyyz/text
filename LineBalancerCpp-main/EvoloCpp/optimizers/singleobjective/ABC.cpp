#include "ABC.h"

ABCBase::ABCBase(Problem* problem, int population_size, Selection* selection, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Artificial bee colony";
	selection_operator_ = selection;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	scout_time_ = 120;
	offspring_population_size_ = 2 * population_size_;
}
ABCBase::~ABCBase() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
std::vector<Solution*>ABCBase::employed_bee_selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>ABCBase::employed_bee_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		Solution* new_solution = mutation_operator_->execute(population[j]);
		if (identical_solutions_comparator_->compare(population[j], new_solution) != 0) {
			new_solution->survive_time_ = 0;
		}
		else {
			new_solution->survive_time_ = population[j]->survive_time_;
		}
		offsprings.push_back(new_solution);
	}
	return offsprings;
}
std::vector<Solution*>ABCBase::employed_bee_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
std::vector<Solution*>ABCBase::onlooker_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		int idx = selection_operator_->return_index(offsprings);
		Solution* neighbor = mutation_operator_->execute(offsprings[idx]);
		if (identical_solutions_comparator_->compare(offsprings[idx], neighbor) != 0) {
			neighbor->survive_time_ = 0;
		}
		else {
			neighbor->survive_time_ = offsprings[idx]->survive_time_;
		}
		evaluate_solution(neighbor);
		if (comparator_->compare(neighbor, offsprings[idx]) == -1) {
			delete offsprings[idx];
			offsprings[idx] = neighbor->__copy__();
		}
		delete neighbor;
		neighbor = NULL;
	}
	return offsprings;
}
void ABCBase::scout_phase() {
	int worst_solution_index = 0;
	for (int j = 0; j < population_size_; j++) {
		if (solutions_[worst_solution_index]->survive_time_ < solutions_[j]->survive_time_) {
			worst_solution_index = j;
		}
	}
	for (int j = 0; j < population_size_; j++) {
		if ((j == worst_solution_index) && (solutions_[j]->survive_time_ >= scout_time_)) {
			offspring_population_size_ += 1;
			delete solutions_[j];
			solutions_[j] = create_solution();
			evaluate_solution(solutions_[j]);
		}
	}
}
void ABCBase::evolve() {
	offspring_population_size_ = 2 * population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
	std::vector<Solution*>selected_solutions = employed_bee_selection(solutions_);
	std::vector<Solution*>offsprings = employed_bee_reproduction(selected_solutions);
	evaluate(offsprings);
	std::vector<Solution*>new_solutions = employed_bee_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();
	new_solutions = onlooker_reproduction(solutions_);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(new_solutions);
	new_solutions.clear();
	scout_phase();
}


ABC1::ABC1(Problem* problem, int population_size, Selection* selection, Mutation* mutation, TerminationCriterion* termination_criterion) : ABCBase(problem, population_size, selection, mutation, termination_criterion) {
	algorithm_name_ = "Artificial bee colony1";
	scout_time_ = 200;
}
ABC1::~ABC1() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void ABC1::scout_phase() {
	int worst_solution_index = 0;
	for (int idx = 1; idx < population_size_; idx++) {
		if (comparator_->compare(solutions_[idx], solutions_[worst_solution_index]) > 0) {
			worst_solution_index = idx;
		}
		else if (comparator_->compare(solutions_[idx], solutions_[worst_solution_index]) == 0) {
			if (solutions_[worst_solution_index]->survive_time_ < solutions_[idx]->survive_time_) {
				worst_solution_index = idx;
			}
		}
	}
	int j = (int)random_->rand_int(0, population_size_ - 1);
	Solution* new_solution = mutation_operator_->execute(solutions_[j]);
	delete solutions_[worst_solution_index];
	solutions_[worst_solution_index] = new_solution;
	evaluate_solution(solutions_[worst_solution_index]);
	offspring_population_size_ += 1;
}
void ABC1::after_evolve() {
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


ABC2::ABC2(Problem* problem, int population_size, Selection* selection, Mutation* mutation, TerminationCriterion* termination_criterion) : ABCBase(problem, population_size, selection, mutation, termination_criterion) {
	algorithm_name_ = "Artificial bee colony2";
	scout_time_ = 200;
}
ABC2::~ABC2() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void ABC2::scout_phase() {
	int worst_solution_index = 0;
	for (int idx = 1; idx < population_size_; idx++) {
		if (comparator_->compare(solutions_[idx], solutions_[worst_solution_index]) > 0) {
			worst_solution_index = idx;
		}
		else if (comparator_->compare(solutions_[idx], solutions_[worst_solution_index]) == 0) {
			if (solutions_[worst_solution_index]->survive_time_ < solutions_[idx]->survive_time_) {
				worst_solution_index = idx;
			}
		}
	}
	int j = (int)random_->rand_int(0, population_size_ - 1);
	Solution* new_solution = mutation_operator_->execute(solutions_[j]);
	delete solutions_[worst_solution_index];
	solutions_[worst_solution_index] = new_solution;
	evaluate_solution(solutions_[worst_solution_index]);
	offspring_population_size_ += 1;
}
void ABC2::after_evolve() {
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


IABC::IABC(Problem* problem, int population_size, Selection* selection, Mutation* mutation, TerminationCriterion* termination_criterion) : ABCBase(problem, population_size, selection, mutation, termination_criterion) {
	algorithm_name_ = "Improved artificial bee colony algorithm";
	neighbour_size_ = 10;
	local_search_probability_ = 0.1;
	scout_time_ = 10;
	join_population_selection_replacement_ = new JoinPopulationSelectionReplacement(comparator_->__copy__());
}
IABC::~IABC() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (join_population_selection_replacement_ != NULL) {
		delete join_population_selection_replacement_;
		join_population_selection_replacement_ = NULL;
	}
}
std::vector<Solution*>IABC::onlooker_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		int idx = selection_operator_->return_index(population);
		Solution* new_solution = mutation_operator_->execute(population[idx]);
		if (identical_solutions_comparator_->compare(population[idx], new_solution) != 0) {
			new_solution->survive_time_ = 0;
		}
		else {
			new_solution->survive_time_ = population[idx]->survive_time_;
		}
		offsprings.push_back(new_solution);
	}
	return offsprings;
}
std::vector<Solution*>IABC::onlooker_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(join_population_selection_replacement_->replace(population, offsprings));
}
void IABC::scout_phase() {
	for (int j = 0; j < population_size_; j++) {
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
}
void IABC::local_search() {
	for (int j = 0; j < population_size_; j++) {
		if (random_->rand_double(0.0, 1.0) < local_search_probability_) {
			for (int i = 0; i < problem_->number_of_variables_; i++) {
				Solution* new_solution = mutation_operator_->execute(solutions_[j]);
				if (identical_solutions_comparator_->compare(solutions_[j], new_solution) != 0) {
					new_solution->survive_time_ = 0;
				}
				else {
					new_solution->survive_time_ = solutions_[j]->survive_time_;
				}
				evaluate_solution(new_solution);
				offspring_population_size_ += 1;
				if (comparator_->compare(new_solution, solutions_[j]) == -1) {
					delete solutions_[j];
					solutions_[j] = new_solution->__copy__();
				}
				delete new_solution;
				new_solution = NULL;
			}
		}
	}
}
void IABC::evolve() {
	offspring_population_size_ = 2 * population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}

	std::vector<Solution*>selected_solutions = employed_bee_selection(solutions_);
	std::vector<Solution*>offsprings = employed_bee_reproduction(selected_solutions);
	evaluate(offsprings);
	std::vector<Solution*>new_solutions = employed_bee_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();

	offsprings = employed_bee_reproduction(solutions_);
	evaluate(offsprings);
	new_solutions = employed_bee_replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	offsprings.clear();
	new_solutions.clear();

	scout_phase();
	local_search();
}
void IABC::after_evolve() {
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