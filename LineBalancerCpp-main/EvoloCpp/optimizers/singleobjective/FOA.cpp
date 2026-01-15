#include "FOA.h"

FOABase::FOABase(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Friuit fly optimization";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	para_k_ = 5;
	offspring_population_size_ = population_size_ * para_k_;
}
FOABase::~FOABase() {
	leader_neighbors_.clear();
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void FOABase::olfactory_phase() {
	leader_neighbors_.resize(population_size_);
	for (int j = 0; j < population_size_; j++) {
		for (int k = 0; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			leader_neighbors_[j].push_back(new_solution);
		}
	}
}
void FOABase::visual_phase() {
	for (int j = 0; j < population_size_; j++) {
		leader_neighbors_[j] = sort_population_->execute(leader_neighbors_[j]);
		if (comparator_->compare(leader_neighbors_[j][0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = leader_neighbors_[j][0]->__copy__();
		}
		PointerOperator::clear(leader_neighbors_[j]);
		leader_neighbors_[j].clear();
	}
}
void FOABase::evolve() {
	olfactory_phase();
	visual_phase();
}


IFOA::IFOA(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Improved friuit fly optimization";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	para_k_ = 5;
	scout_time_ = 10;
	neighbour_size_ = 10;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = population_size_ * para_k_;
}
IFOA::~IFOA() {
	leader_neighbors_.clear();
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void IFOA::olfactory_phase() {
	leader_neighbors_.resize(population_size_);
	for (int j = 0; j < population_size_; j++) {
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = 0; k < para_k_; k++) {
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
			leader_neighbors_[j].push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
	}
}
void IFOA::visual_phase() {
	for (int j = 0; j < population_size_; j++) {
		leader_neighbors_[j] = sort_population_->execute(leader_neighbors_[j]);
		double acceptance_probability = compute_acceptance_probability(
			solutions_[j]->objectives_[0], leader_neighbors_[j][0]->objectives_[0], temperature_
		);
		if (comparator_->compare(leader_neighbors_[j][0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = leader_neighbors_[j][0]->__copy__();
		}
		else {
			if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
				delete solutions_[j];
				solutions_[j] = leader_neighbors_[j][0]->__copy__();
			}
		}
		PointerOperator::clear(leader_neighbors_[j]);
		leader_neighbors_[j].clear();
	}
}
double IFOA::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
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
void IFOA::scout_phase() {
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
void IFOA::evolve() {
	offspring_population_size_ = population_size_ * para_k_;
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
	olfactory_phase();
	visual_phase();
	scout_phase();
	temperature_ *= cooling_rate_;
}


QLearningFOA::QLearningFOA(Problem* problem, int population_size, std::vector<std::vector<Mutation*>>mutation_matrix, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Friuit fly optimization with Qlearning";
	mutation_operator_matrix_ = mutation_matrix;
	mutation_operator_ = new CompositeMutation({ new NullMutation(),new NullMutation() });
	termination_criterion_ = termination_criterion;
	para_k_ = 10;
	offspring_population_size_ = population_size_ * para_k_;
}
QLearningFOA::~QLearningFOA() {
	leader_neighbors_.clear();
	for (int i = 0; i < mutation_operator_matrix_.size(); i++) {
		for (int j = 0; j < mutation_operator_matrix_[i].size(); j++) {
			if (mutation_operator_matrix_[i][j] != NULL) {
				delete mutation_operator_matrix_[i][j];
				mutation_operator_matrix_[i][j] = NULL;
			}
		}
	}
	mutation_operator_matrix_.clear();
	mutation_operator_ = NULL;
}
void QLearningFOA::olfactory_phase() {
	delete p_best_;
	p_best_ = NULL;

	leader_neighbors_.resize(population_size_);
	for (int j = 0; j < population_size_; j++) {
		for (int k = 0; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(solutions_[j]);
			evaluate_solution(new_solution);
			leader_neighbors_[j].push_back(new_solution);

			if ((j == 0) && (k == 0)) {
				p_best_ = new_solution->__copy__();
			}
			else if (comparator_->compare(new_solution, p_best_) == -1) {
				delete p_best_;
				p_best_ = new_solution->__copy__();
			}

		}
	}
}
void QLearningFOA::visual_phase() {
	for (int j = 0; j < population_size_; j++) {
		leader_neighbors_[j] = sort_population_->execute(leader_neighbors_[j]);
		if (comparator_->compare(leader_neighbors_[j][0], solutions_[j]) == -1) {
			delete solutions_[j];
			solutions_[j] = leader_neighbors_[j][0]->__copy__();
		}
		PointerOperator::clear(leader_neighbors_[j]);
		leader_neighbors_[j].clear();
	}
}
void QLearningFOA::evolve() {
	olfactory_phase();
	visual_phase();
}
double QLearningFOA::obtain_dispersion_degree(std::vector<Solution*> solution_list) {
	double average_objective = 0.0, dispersion_degree = 0.0;
	for (int i = 0; i < solution_list.size(); i++) {
		average_objective = average_objective + solution_list[i]->objectives_[0];
	}
	average_objective = average_objective / solution_list.size();
	for (int i = 0; i < solution_list.size(); i++) {
		dispersion_degree = dispersion_degree + pow(average_objective - solution_list[i]->objectives_[0], 2);
	}
	return sqrt(dispersion_degree / solution_list.size()) / average_objective;
}
void QLearningFOA::after_initialization() {
	g_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	problem_->g_best_ = g_best_;
}
void QLearningFOA::after_evolve() {
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__();
		problem_->g_best_ = g_best_;
	}
}
void QLearningFOA::run() {
	initialization();
	after_initialization();
	init_progress();
	std::cout << "Running main loop until termination criteria is met" << std::endl;

	std::vector<Solution*>p_best_list = { g_best_->__copy__() };
	std::vector<double>dispersion_degree_list = { obtain_dispersion_degree(solutions_) };
	std::vector<std::vector<double>>state_set{
		{1,1},
		{1,0},
		{1,-1},
		{0,1},
		{0,0},
		{0,-1},
		{-1,1},
		{-1,0},
		{-1,-1},
	};
	std::vector<std::vector<double>>action_set{
		{0},
		{1},
		{2},
		{3},
	};
	QLearning qlearning(action_set, state_set);
	int current_state_index = 0, selected_action_index, next_state_index = 0;

	while (!stopping_condition_is_met()) {
		current_state_index = next_state_index;
		selected_action_index = qlearning.select_action_and_return_index(current_state_index);
		std::vector<double>selected_action = action_set[selected_action_index];
		switch ((int)selected_action[0]) {
		case 0:
			mutation_operator_->mutation_operator_list_[0] = mutation_operator_matrix_[0][1];
			mutation_operator_->mutation_operator_list_[1] = mutation_operator_matrix_[1][0];
			break;
		case 1:
			mutation_operator_->mutation_operator_list_[0] = mutation_operator_matrix_[0][2];
			mutation_operator_->mutation_operator_list_[1] = mutation_operator_matrix_[1][0];
			break;
		case 2:
			mutation_operator_->mutation_operator_list_[0] = mutation_operator_matrix_[0][0];
			mutation_operator_->mutation_operator_list_[1] = mutation_operator_matrix_[1][1];
			break;
		case 3:
			mutation_operator_->mutation_operator_list_[0] = mutation_operator_matrix_[0][0];
			mutation_operator_->mutation_operator_list_[1] = mutation_operator_matrix_[1][2];
			break;
		}


		evolve();
		after_evolve();
		update_progress();

		p_best_list.push_back(p_best_->__copy__());
		dispersion_degree_list.push_back(obtain_dispersion_degree(solutions_));
		double p_best_updated = 1, dispersion_degree_updated = 1;
		if (comparator_->compare(p_best_list[p_best_list.size() - 1], p_best_list[p_best_list.size() - 2]) == -1) {
			p_best_updated = 1;
		}
		else if (comparator_->compare(p_best_list[p_best_list.size() - 1], p_best_list[p_best_list.size() - 2]) == 0) {
			p_best_updated = 0;
		}
		else {
			p_best_updated = -1;
		}
		if (dispersion_degree_list[dispersion_degree_list.size() - 1] < dispersion_degree_list[dispersion_degree_list.size() - 2]) {
			dispersion_degree_updated = -1;
		}
		else if (dispersion_degree_list[dispersion_degree_list.size() - 1] == dispersion_degree_list[dispersion_degree_list.size() - 2]) {
			dispersion_degree_updated = 0;
		}
		else {
			dispersion_degree_updated = 1;
		}
		for (int i = 0; i < state_set.size(); i++) {
			if (p_best_updated == state_set[i][0]) {
				if (dispersion_degree_updated == state_set[i][1]) {
					next_state_index = i;
				}
			}
		}
		double reward_value = current_state_index - next_state_index;
		qlearning.update_q_table(selected_action_index, current_state_index, next_state_index, reward_value);
	}

	PointerOperator::clear(p_best_list);
	p_best_list.clear();
	dispersion_degree_list.clear();
	std::cout << "Finished!" << std::endl;
	total_computing_time_ = (double)(clock() - start_computing_time_) / CLOCKS_PER_SEC;
}
