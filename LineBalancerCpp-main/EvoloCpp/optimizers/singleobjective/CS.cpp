#include "CS.h"

CSBase::CSBase(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Cuckoo search algorithm";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	abandon_rate_ = 0.2;
}
CSBase::~CSBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
std::vector<Solution*>CSBase::selection(std::vector<Solution*>population) {
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < population_size_; j++) {
		int idx = random_->rand_int(0, population_size_ - 1);
		selected_solutions.push_back(population[idx]);
	}
	return selected_solutions;
}
std::vector<Solution*>CSBase::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		Solution* new_solution = mutation_operator_->execute(population[j]);
		offsprings.push_back(new_solution);
	}
	return offsprings;
}
std::vector<Solution*>CSBase::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	std::vector<Solution*>result_list = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		int idx = random_->rand_int(0, population_size_ - 1);
		if (comparator_->compare(offsprings[j], result_list[idx]) == -1) {
			delete result_list[idx];
			result_list[idx] = offsprings[j]->__copy__();
		}
	}
	return result_list;
}
void CSBase::abandon_phase() {
	solutions_ = sort_population_->execute(solutions_);
	for (int j = population_size_ - int(abandon_rate_ * population_size_ + 1); j < population_size_; j++) {
		delete solutions_[j];
		solutions_[j] = problem_->create_solution();
		evaluate_solution(solutions_[j]);
	}
}
void CSBase::evolve() {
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
	abandon_phase();
}


DCS::DCS(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : CSBase(problem, population_size, mutation, termination_criterion) {
	algorithm_name_ = "Discrete cuckoo search algorithm";
	abandon_rate_ = 0.2;
}
DCS::~DCS() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void DCS::abandon_phase() {
	solutions_ = sort_population_->execute(solutions_);
	for (int j = population_size_ - int(abandon_rate_ * population_size_ + 1); j < population_size_; j++) {
		int idx = random_->rand_int(0, population_size_ - int(abandon_rate_ * population_size_ + 1) - 1);
		delete solutions_[j];
		solutions_[j] = mutation_operator_->execute(solutions_[idx]);
		evaluate_solution(solutions_[j]);
	}
}


ICS::ICS(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : CSBase(problem, population_size, mutation, termination_criterion) {
	algorithm_name_ = "Improved cuckoo search algorithm";
	abandon_rate_ = 0.2;
	neighbour_size_ = 10;
	local_search_probability_ = 0.1;
	scout_time_ = 10;
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationSelectionReplacement(comparator_->__copy__());
}
ICS::~ICS() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
std::vector<Solution*>ICS::selection(std::vector<Solution*>population) {
	std::vector<Solution*>selected_solutions;
	for (int j = 0; j < population_size_; j++) {
		int idx = random_->rand_int(0, population_size_ - 1);
		selected_solutions.push_back(population[idx]);
	}
	return selected_solutions;
}
std::vector<Solution*>ICS::reproduction(std::vector<Solution*>population) {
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
std::vector<Solution*>ICS::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void ICS::abandon_phase() {
	solutions_ = sort_population_->execute(solutions_);
	for (int j = population_size_ - int(abandon_rate_ * population_size_ + 1); j < population_size_; j++) {
		int idx = random_->rand_int(0, population_size_ - int(abandon_rate_ * population_size_ + 1) - 1);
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

	for (int j = 0; j < population_size_ - int(abandon_rate_ * population_size_ + 1); j++) {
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
void ICS::local_search() {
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
void ICS::evolve() {
	offspring_population_size_ = population_size_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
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
	abandon_phase();
	local_search();
}
void ICS::after_evolve() {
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

