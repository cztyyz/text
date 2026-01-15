#include "SA.h"

SABase::SABase(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Simulated annealing";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;
}
SABase::~SABase() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void SABase::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void SABase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void SABase::evolve() {
	for (int j = 0; j < sub_max_iteration_; j++) {
		Solution* new_solution_ = mutation_operator_->execute(solution_);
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
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			delete solution_;
			solution_ = new_solution_->__copy__();
		}
		delete new_solution_;
	}
	temperature_ *= cooling_rate_;
}
double SABase::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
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
void SABase::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
}
void SABase::after_evolve() {
	// Optional: Implementation if needed
}


RSA::RSA(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SABase(problem, mutation, termination_criterion) {
	algorithm_name_ = "Restarted simulated annealing";
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.98;
	temperature_restart_ = 0.001;
	non_improvement_time_limit_ = 100;
	non_improvement_time_ = 0;
	offspring_population_size_ = sub_max_iteration_;
}
RSA::~RSA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void RSA::evolve() {
	for (int j = 0; j < sub_max_iteration_; j++) {
		Solution* new_solution_ = mutation_operator_->execute(solution_);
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
				non_improvement_time_ = 0;
			}
		}
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			delete solution_;
			solution_ = new_solution_->__copy__();
		}
		delete new_solution_;
	}
	temperature_ *= cooling_rate_;
}
double RSA::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
	if (new_objective <= current_score) {
		return 1.0;
	}
	else {
		double t = temperature;
		if (current_score == 0.0) {
			current_score += 1.0e-14;
		}
		double value = (new_objective - current_score) / (t * current_score);
		return exp(-1.0 * value);
	}
}
void RSA::after_evolve() {
	non_improvement_time_ += 1;
	if (non_improvement_time_ >= non_improvement_time_limit_) {
		non_improvement_time_ = 0;
		if (temperature_ < temperature_restart_) {
			temperature_ = temperature_restart_;
		}
	}
}


SAPopulation::SAPopulation(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Population simulated annealing";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 1;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	neighbor_num_ = 2;
	offspring_population_size_ = sub_max_iteration_ * population_size_ * neighbor_num_;
}
SAPopulation::~SAPopulation() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
std::vector<Solution*>SAPopulation::selection(std::vector<Solution*>population) {
	return population;
}
std::vector<Solution*>SAPopulation::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		for (int k = 0; k < neighbor_num_; k++) {
			Solution* new_solution = mutation_operator_->execute(population[j]);
			offsprings.push_back(new_solution->__copy__());
			delete new_solution;
		}
	}
	return offsprings;
}
std::vector<Solution*>SAPopulation::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	offsprings = sort_population_->execute(offsprings);
	std::vector<Solution*>new_solutions;
	for (int j = 0; j < population_size_; j++) {
		double acceptance_probability = compute_acceptance_probability(
			population[j]->objectives_[0], offsprings[j]->objectives_[0], temperature_);
		if (comparator_->compare(offsprings[j], population[j]) == -1) {
			new_solutions.push_back(offsprings[j]);
		}
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			new_solutions.push_back(offsprings[j]);
		}
		else {
			new_solutions.push_back(population[j]);
		}
	}
	return PointerOperator::deep_copy(new_solutions);
}
void SAPopulation::evolve() {
	offspring_population_size_ = sub_max_iteration_ * population_size_ * neighbor_num_;
	for (int j = 0; j < sub_max_iteration_; j++) {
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
		solutions_ = sort_population_->execute(solutions_);
		for (int j = 0; j < population_size_ - 1; j++) {
			for (int k = j + 1; k < population_size_; k++) {
				if (comparator_->compare(solutions_[j], solutions_[k]) == 0) {
					delete solutions_[k];
					solutions_[k] = problem_->create_solution();
					problem_->evaluate_solution(solutions_[k]);
					offspring_population_size_ += 1;
				}
			}
		}
	}
	temperature_ *= cooling_rate_;
}
double SAPopulation::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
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


QLearningSA::QLearningSA(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Simulated annealing with Qlearning";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;

	std::vector<std::vector<double>>state_set{
		{0.0,9.0},
		{10.0,19.0,},
		{20.0,39.0,},
		{40.0,80.0,},
		{81.0,100000.0,},
	};
	std::vector<std::vector<double>>action_set{
		{0.000001,0.95},
		{0.000001,0.98},
		{0.000001,0.99},
		{0.00001,0.95},
		{0.00001,0.98},
		{0.00001,0.99},
		{0.0001,0.95},
		{0.0001,0.98},
		{0.0001,0.99},
		{0.001,0.95},
		{0.001,0.98},
		{0.001,0.99},
	};
	qlearning_ = new QLearning(action_set, state_set);
}
QLearningSA::~QLearningSA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}

	delete qlearning_;
	qlearning_ = NULL;
	PointerOperator::clear(g_best_list_);
	g_best_list_.clear();
}
void QLearningSA::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void QLearningSA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void QLearningSA::evolve() {
	qlearning_->current_state_index = qlearning_->next_state_index;
	qlearning_->selected_action_index = qlearning_->select_action_and_return_index(qlearning_->current_state_index);
	std::vector<double>selected_action = qlearning_->action_set_[qlearning_->selected_action_index];
	temperature_ = std::max(temperature_, selected_action[0]);
	cooling_rate_ = selected_action[1];

	for (int j = 0; j < sub_max_iteration_; j++) {
		Solution* new_solution_ = mutation_operator_->execute(solution_);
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
		else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
			delete solution_;
			solution_ = new_solution_->__copy__();
		}
		delete new_solution_;
	}
	temperature_ *= cooling_rate_;

	g_best_list_.push_back(g_best_->__copy__());
	qlearning_->reward_value = 0;
	if (comparator_->compare(g_best_list_[g_best_list_.size() - 1], g_best_list_[g_best_list_.size() - 2]) == -1) {
		non_improvement_time_ = 0;
		qlearning_->reward_value = 10;
	}
	else {
		non_improvement_time_ += 1;
		qlearning_->reward_value = -1;
	}
	for (int i = 0; i < qlearning_->state_set_.size(); i++) {
		if (non_improvement_time_ >= qlearning_->state_set_[i][0] && non_improvement_time_ <= qlearning_->state_set_[i][1]) {
			qlearning_->next_state_index = i;
		}
	}
	qlearning_->update_q_table(qlearning_->selected_action_index, qlearning_->current_state_index, qlearning_->next_state_index, qlearning_->reward_value);
}
float QLearningSA::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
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
void QLearningSA::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;

	non_improvement_time_ = 0;
	g_best_list_ = { g_best_->__copy__() };
}
void QLearningSA::after_evolve() {
	// Optional: Implementation if needed
}
