#include "MBO.h"

MBOBase::MBOBase(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Migrating birds optimization";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	para_k_ = 3;
	para_x_ = 1;
	para_m_ = 20;
}
MBOBase::~MBOBase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void MBOBase::leader_improvement() {
	for (int k = 0; k < para_k_; k++) {
		Solution* new_solution = mutation_operator_->execute(solutions_[0]);
		evaluate_solution(new_solution);
		leader_neighbors_.push_back(new_solution);
	}
	leader_neighbors_ = sort_population_->execute(leader_neighbors_);
	if (comparator_->compare(leader_neighbors_[0], solutions_[0]) == -1) {
		delete solutions_[0];
		solutions_[0] = leader_neighbors_[0]->__copy__();
	}
}
void MBOBase::population_improvement() {
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 1]->__copy__());
	}
	for (int j = 1; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			individual_neighbors_.push_back(new_solution);
		}
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}

	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 2]->__copy__());
	}
	for (int j = 2; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			individual_neighbors_.push_back(new_solution);
		}
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}
	PointerOperator::clear(leader_neighbors_);
	leader_neighbors_.clear();
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
}
void MBOBase::move_leader() {
	std::vector<Solution*>old_solutions = PointerOperator::deep_copy(solutions_);
	if (random_->rand_double(0.0, 1.0) < 0.5) {
		delete solutions_[0];
		solutions_[0] = old_solutions[1]->__copy__();
		for (int j = 3; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 2];
		solutions_[population_size_ - 2] = old_solutions[0]->__copy__();
	}
	else {
		delete solutions_[0];
		solutions_[0] = old_solutions[2]->__copy__();
		for (int j = 4; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 1];
		solutions_[population_size_ - 1] = old_solutions[0]->__copy__();
	}
	PointerOperator::clear(old_solutions);
	old_solutions.clear();
}
void MBOBase::evolve() {
	offspring_population_size_ = 0;
	for (int i = 0; i < para_m_; i++) {
		offspring_population_size_ += para_k_ + (para_k_ - para_x_) * (population_size_ - 1);
		leader_improvement();
		population_improvement();
	}
	move_leader();
}


IMBO::IMBO(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Improved migrating birds optimization";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	para_k_ = 11;
	para_x_ = 5;
	para_m_ = 20;
	scout_time_ = 100;
	neighbour_size_ = 10;
}
IMBO::~IMBO() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void IMBO::leader_improvement() {
	Solution* neighbor = solutions_[0]->__copy__();
	for (int k = 0; k < para_k_; k++) {
		Solution* new_solution = mutation_operator_->execute(neighbor);
		evaluate_solution(new_solution);
		if (comparator_->compare(new_solution, neighbor) <= 0) {
			delete neighbor;
			neighbor = new_solution->__copy__();
		}
		if (identical_solutions_comparator_->compare(new_solution, solutions_[0]) == 0) {
			for (int i = 0; i < problem_->number_of_objectives_; i++) {
				new_solution->objectives_[i] = std::numeric_limits<double>::max();
			}
		}
		else {
			new_solution->survive_time_ = 0;
		}
		leader_neighbors_.push_back(new_solution);
	}
	delete neighbor;
	neighbor = NULL;
	leader_neighbors_ = sort_population_->execute(leader_neighbors_);
	if (comparator_->compare(leader_neighbors_[0], solutions_[0]) == -1) {
		delete solutions_[0];
		solutions_[0] = leader_neighbors_[0]->__copy__();
	}
}
void IMBO::population_improvement() {
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 1]->__copy__());
	}
	for (int j = 1; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			else {
				new_solution->survive_time_ = 0;
			}
			individual_neighbors_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}

	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 2]->__copy__());
	}
	for (int j = 2; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			else {
				new_solution->survive_time_ = 0;
			}
			individual_neighbors_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}
	PointerOperator::clear(leader_neighbors_);
	leader_neighbors_.clear();
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
}
void IMBO::move_leader() {
	std::vector<Solution*>old_solutions = PointerOperator::deep_copy(solutions_);
	if (random_->rand_double(0.0, 1.0) < 0.5) {
		delete solutions_[0];
		solutions_[0] = old_solutions[1]->__copy__();
		for (int j = 3; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 2];
		solutions_[population_size_ - 2] = old_solutions[0]->__copy__();
	}
	else {
		delete solutions_[0];
		solutions_[0] = old_solutions[2]->__copy__();
		for (int j = 4; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 1];
		solutions_[population_size_ - 1] = old_solutions[0]->__copy__();
	}
	PointerOperator::clear(old_solutions);
	old_solutions.clear();
}
void IMBO::scout_phase() {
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
void IMBO::evolve() {
	offspring_population_size_ = 0;
	for (int i = 0; i < para_m_; i++) {
		offspring_population_size_ += para_k_ + (para_k_ - para_x_) * (population_size_ - 1);
		for (int j = 0; j < population_size_; j++) {
			solutions_[j]->survive_time_ += 1;
		}
		leader_improvement();
		population_improvement();
		scout_phase();
	}
	move_leader();
}


MBOSA::MBOSA(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Migrating birds optimization with simulated annealing-based acceptance";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	para_k_ = 11;
	para_x_ = 5;
	para_m_ = 20;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
}
MBOSA::~MBOSA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void MBOSA::leader_improvement() {
	Solution* neighbor = solutions_[0]->__copy__();
	for (int k = 0; k < para_k_; k++) {
		Solution* new_solution = mutation_operator_->execute(neighbor);
		evaluate_solution(new_solution);
		if (comparator_->compare(new_solution, neighbor) <= 0) {
			delete neighbor;
			neighbor = new_solution->__copy__();
		}
		if (identical_solutions_comparator_->compare(new_solution, solutions_[0]) == 0) {
			for (int i = 0; i < problem_->number_of_objectives_; i++) {
				new_solution->objectives_[i] = std::numeric_limits<double>::max();
			}
		}
		leader_neighbors_.push_back(new_solution);
	}
	delete neighbor;
	neighbor = NULL;
	leader_neighbors_ = sort_population_->execute(leader_neighbors_);
	double acceptance_probability = compute_acceptance_probability(
		solutions_[0]->objectives_[0], leader_neighbors_[0]->objectives_[0], temperature_
	);
	if (comparator_->compare(leader_neighbors_[0], solutions_[0]) == -1) {
		delete solutions_[0];
		solutions_[0] = leader_neighbors_[0]->__copy__();
	}
	else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
		delete solutions_[0];
		solutions_[0] = leader_neighbors_[0]->__copy__();
	}
}
void MBOSA::population_improvement() {
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 1]->__copy__());
	}
	for (int j = 1; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			individual_neighbors_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		double acceptance_probability = compute_acceptance_probability(
			solutions_[j]->objectives_[0], individual_neighbors_[0]->objectives_[0], temperature_
		);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}

	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
	for (int k = 0; k < para_x_; k++) {
		previous_neighbors_.push_back(leader_neighbors_[2 * k + 2]->__copy__());
	}
	for (int j = 2; j < population_size_; j += 2) {
		for (int k = 0; k < para_x_; k++) {
			individual_neighbors_.push_back(previous_neighbors_[k]->__copy__());
		}
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			individual_neighbors_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
		individual_neighbors_ = sort_population_->execute(individual_neighbors_);
		double acceptance_probability = compute_acceptance_probability(
			solutions_[j]->objectives_[0], individual_neighbors_[0]->objectives_[0], temperature_
		);
		if (comparator_->compare(individual_neighbors_[0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			delete solutions_[j];
			solutions_[j] = individual_neighbors_[0]->__copy__();
		}
		PointerOperator::clear(previous_neighbors_);
		previous_neighbors_.clear();
		for (int k = 1; k < 1 + para_x_; k++) {
			previous_neighbors_.push_back(individual_neighbors_[k]->__copy__());
		}
		PointerOperator::clear(individual_neighbors_);
		individual_neighbors_.clear();
	}
	PointerOperator::clear(leader_neighbors_);
	leader_neighbors_.clear();
	PointerOperator::clear(previous_neighbors_);
	previous_neighbors_.clear();
}
void MBOSA::move_leader() {
	std::vector<Solution*>old_solutions = PointerOperator::deep_copy(solutions_);
	if (random_->rand_double(0.0, 1.0) < 0.5) {
		delete solutions_[0];
		solutions_[0] = old_solutions[1]->__copy__();
		for (int j = 3; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 2];
		solutions_[population_size_ - 2] = old_solutions[0]->__copy__();
	}
	else {
		delete solutions_[0];
		solutions_[0] = old_solutions[2]->__copy__();
		for (int j = 4; j < population_size_; j += 2) {
			delete solutions_[j - 2];
			solutions_[j - 2] = old_solutions[j]->__copy__();
		}
		delete solutions_[population_size_ - 1];
		solutions_[population_size_ - 1] = old_solutions[0]->__copy__();
	}
	PointerOperator::clear(old_solutions);
	old_solutions.clear();
}
double MBOSA::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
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
void MBOSA::evolve() {
	offspring_population_size_ = 0;
	for (int i = 0; i < para_m_; i++) {
		offspring_population_size_ += para_k_ + (para_k_ - para_x_) * (population_size_ - 1);
		leader_improvement();
		population_improvement();
		temperature_ *= cooling_rate_;
	}
	move_leader();
}