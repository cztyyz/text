#include "Algorithm.h"

Algorithm::Algorithm(Problem* problem) {
	problem_ = problem;
	algorithm_name_ = "Algorithm";
	random_ = new PseudoRandom();
}
Algorithm::~Algorithm() {
	if (problem_ != NULL) {
		delete problem_;
		problem_ = NULL;
	}
	observable_data_.clear();
	for (int j = 0; j < solutions_.size(); j++) {
		if (solutions_[j] != NULL) {
			delete solutions_[j];
			solutions_[j] = NULL;
		}
	}
	solutions_.clear();
	for (int k = 0; k < sub_solutions_.size(); k++) {
		for (int j = 0; j < sub_solutions_[k].size(); j++) {
			if (sub_solutions_[k][j] != NULL) {
				delete sub_solutions_[k][j];
				sub_solutions_[k][j] = NULL;
			}
		}
	}
	sub_solutions_.clear();
	delete random_;
	random_ = NULL;
}
void Algorithm::add_operator(std::string name, Operator* one_operator) {
	operators_[name] = one_operator;
}
Operator* Algorithm::get_operator(std::string name) {
	return operators_[name];
}
void Algorithm::set_input_parameter(std::string name, void* value) {
	input_parameters_[name] = value;
}
void* Algorithm::get_input_parameter(std::string name) {
	return input_parameters_[name];
}
void* Algorithm::get_input_parameter(std::string name, void* defaultValue) {
	if (input_parameters_.find(name) == input_parameters_.end()) {
		input_parameters_[name] = defaultValue;
	}
	return input_parameters_[name];
}
std::string Algorithm::get_name() {
	return algorithm_name_;
}


SwarmRoot::SwarmRoot(Problem* problem, int population_size) : Algorithm(problem) {
	problem_ = problem;
	population_size_ = population_size;
	offspring_population_size_ = population_size_;
	max_evaluations_ = 1000;
	max_iterations_ = 1000;
	comparator_ = new ObjectiveComparator(0);
	identical_solutions_comparator_ = new IdenticalSolutionsComparator();
	best_solution_selection_ = new BestSolutionSelection(comparator_->__copy__());
	worst_solution_selection_ = new WorstSolutionSelection(comparator_->__copy__());
	sort_population_ = new SortPopulation(comparator_->__copy__());
	replacement_operator_ = new GreedyPopulationReplacement(comparator_->__copy__());
	restart_operator_ = new SimpleReplaceDuplicatedSolution();
	termination_criterion_ = NULL;
	p_best_ = NULL;
	g_best_ = NULL;
	result_archive_ = NULL;
}
SwarmRoot::~SwarmRoot() {
	if (p_best_ != NULL) {
		delete p_best_;
		p_best_ = NULL;
	}
	if (g_best_ != NULL) {
		delete g_best_;
		g_best_ = NULL;
	}
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	if (identical_solutions_comparator_ != NULL) {
		delete identical_solutions_comparator_;
		identical_solutions_comparator_ = NULL;
	}
	if (best_solution_selection_ != NULL) {
		delete best_solution_selection_;
		best_solution_selection_ = NULL;
	}
	if (worst_solution_selection_ != NULL) {
		delete worst_solution_selection_;
		worst_solution_selection_ = NULL;
	}
	if (sort_population_ != NULL) {
		delete sort_population_;
		sort_population_ = NULL;
	}
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	if (restart_operator_ != NULL) {
		delete restart_operator_;
		restart_operator_ = NULL;
	}
	if (termination_criterion_ != NULL) {
		delete termination_criterion_;
		termination_criterion_ = NULL;
	}
	if (result_archive_ != NULL) {
		delete result_archive_;
		result_archive_ = NULL;
	}
}
Solution* SwarmRoot::create_solution() {
	Solution* new_solution = problem_->create_solution();
	return new_solution;
}
void SwarmRoot::evaluate_solution(Solution* solution) {
	problem_->remedy_solution(solution);
	problem_->evaluate_solution(solution);
	problem_->evaluate_constraints(solution);
	if (result_archive_ != NULL) {
		result_archive_->add(solution);
	}
}
std::vector<Solution*>SwarmRoot::create_initial_solutions(int population_size) {
	std::vector<Solution*>offsprings;
	if (population_size == 0) {
		for (int j = 0; j < population_size_; j++) {
			Solution* new_solution = create_solution();
			offsprings.push_back(new_solution);
		}
	}
	else {
		for (int j = 0; j < population_size; j++) {
			Solution* new_solution = create_solution();
			offsprings.push_back(new_solution);
		}
	}
	return offsprings;
}
void SwarmRoot::evaluate(std::vector<Solution*>solution_list) {
	for (int j = 0; j < solution_list.size(); j++) {
		evaluate_solution(solution_list[j]);
	}
}
std::vector<Solution*>SwarmRoot::selection(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = population;
	return offsprings;
}
std::vector<Solution*>SwarmRoot::reproduction(std::vector<Solution*>solution_set) {
	std::cout << "Error in reproduction" << std::endl;
	return solution_set;
}
std::vector<Solution*>SwarmRoot::replacement(std::vector<Solution*>solution_set, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(solution_set, offsprings));
}
void SwarmRoot::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solutions_ = create_initial_solutions();
	evaluate(solutions_);
}
void SwarmRoot::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	if (termination_criterion_->name() == "StoppingByIterations") {
		StoppingByIterations* stopping_by_iterations = (StoppingByIterations*)termination_criterion_;
		max_iterations_ = stopping_by_iterations->max_iterations_;
	}
	if (termination_criterion_->name() == "StoppingByEvaluations") {
		StoppingByEvaluations* stopping_by_evaluations = (StoppingByEvaluations*)termination_criterion_;
		max_evaluations_ = stopping_by_evaluations->max_evaluations_;
		max_iterations_ = int(max_evaluations_ / offspring_population_size_);
	}
	if (termination_criterion_->name() == "StoppingByTime") {
		StoppingByTime* stopping_by_time = (StoppingByTime*)termination_criterion_;
		max_evaluations_ = int(stopping_by_time->max_seconds_ / (total_computing_time_ / evaluations_));
		max_iterations_ = int(max_evaluations_ / offspring_population_size_);
	}
}
void SwarmRoot::evolve() {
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
}
void SwarmRoot::update_progress() {
	evaluations_ += offspring_population_size_;
	iterations_ += 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / CLOCKS_PER_SEC;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	if (termination_criterion_->name() == "StoppingByTime") {
		StoppingByTime* stopping_by_time = (StoppingByTime*)termination_criterion_;
		max_evaluations_ = int(stopping_by_time->max_seconds_ / (total_computing_time_ / evaluations_));
		max_iterations_ = int(max_evaluations_ / offspring_population_size_);
	}
	//std::cout << "Evaluations number = " << evaluations_ << std::endl;
}
bool SwarmRoot::stopping_condition_is_met() {
	if (problem_->optimality_found) {
		return true;
	}
	termination_criterion_->update(observable_data_);
	return termination_criterion_->is_met();
}
void SwarmRoot::run() {
	initialization();
	after_initialization();
	init_progress();
	std::cout << "Running main loop until termination criteria is met" << std::endl;
	while (!stopping_condition_is_met()) {
		evolve();
		after_evolve();
		update_progress();
	}
	std::cout << "Finished!" << std::endl;
	total_computing_time_ = (double)(clock() - start_computing_time_) / CLOCKS_PER_SEC;
}
void SwarmRoot::after_initialization() {
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	g_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	problem_->g_best_ = g_best_;
}
void SwarmRoot::after_evolve() {
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__();
		problem_->g_best_ = g_best_;
	}

	/*
	std::vector<Solution*>new_solutions = restart_operator_->execute(solutions_);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(new_solutions);
	*/
}
std::vector<Solution*>SwarmRoot::get_result() {
	return { g_best_ };
}


QLearning::QLearning(std::vector<std::vector<double>>action_set, std::vector<std::vector<double>>state_set) {
	action_set_ = action_set;
	state_set_ = state_set;

	e_greedy_ = 0.95;
	learning_rate_ = 0.8;
	reward_decay_ = 0.8;
	current_state_index = 0;
	next_state_index = 0;
	selected_action_index = 0;
	reward_value = 0.0;
	current_state = state_set[0];
	q_table_.resize(state_set.size());
	for (int i = 0; i < q_table_.size(); i++) {
		q_table_[i].resize(action_set.size());
		for (int j = 0; j < q_table_[i].size(); j++) {
			q_table_[i][j] = 0.0;
		}
	}
	random_ = new PseudoRandom();
}
QLearning::~QLearning() {
	delete random_;
	random_ = NULL;
}
int QLearning::select_action_and_return_index(int state_index) {
	int selected_action_index;
	if (random_->rand_double(0.0, 1.0) < e_greedy_) {
		double max_q_value = -1.0e30;
		for (int j = 0; j < q_table_[state_index].size(); j++) {
			if (q_table_[state_index][j] >= max_q_value) {
				max_q_value = q_table_[state_index][j];
				selected_action_index = j;
			}
		}
	}
	else {
		selected_action_index = random_->rand_int(0, (int)action_set_.size() - 1);
	}
	return selected_action_index;
}
void QLearning::update_q_table(int selected_action_index, int current_state_index, int next_state_index, double reward_value) {
	double q_predict = q_table_[current_state_index][selected_action_index];
	double max_q_value = -1.0e30;
	for (int j = 0; j < q_table_[next_state_index].size(); j++) {
		if (q_table_[next_state_index][j] > max_q_value) {
			max_q_value = q_table_[next_state_index][j];
		}
	}
	double q_target = reward_value + reward_decay_ * max_q_value;
	q_table_[current_state_index][selected_action_index] += learning_rate_ * (q_target - q_predict);
}
