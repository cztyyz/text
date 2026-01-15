#define Big_Int 2147483647
#include "SALBPI_bbr_heuristic.h"

SALBPIHoffmanHeuristic::SALBPIHoffmanHeuristic(Problem* problem, int max_n_full_loads) {
	problem_ = (SALBProblemI*)problem;
	lower_bounding_ = new SALBPILowerBounding(problem);
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	dominates = problem_->dominates;
	descending_order = problem_->descending_order;
	sorted_task_times = problem_->sorted_task_times;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	max_n_full_loads_ = max_n_full_loads;

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
	alpha_obj = 1.0;
	beta_obj = 1.0;
	gamma_obj = 0.001;

	ns_ub_ = n_tasks;
	int max_successor_num = 0, max_predecessor_num = 0;
	double min_probability, max_probability;
	task_probability.resize(n_tasks);
	rev_task_probability.resize(n_tasks);
	normalized_task_probability.resize(n_tasks);
	rev_normalized_task_probability.resize(n_tasks);
	max_successor_num = *max_element(n_successors.begin(), n_successors.end());
	max_predecessor_num = *max_element(n_predecessors.begin(), n_predecessors.end());
	for (int i = 0; i < n_tasks; i++) {
		task_probability[i] = t[i] / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 0; i < n_tasks; i++) {
		rev_task_probability[i] = t[i] / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
	}
	min_probability = *min_element(task_probability.begin(), task_probability.end());
	max_probability = *max_element(task_probability.begin(), task_probability.end());
	for (int i = 0; i < n_tasks; i++) {
		normalized_task_probability[i] = (task_probability[i] - min_probability + 1) / max_probability;
	}
	min_probability = *min_element(rev_task_probability.begin(), rev_task_probability.end());
	max_probability = *max_element(rev_task_probability.begin(), rev_task_probability.end());
	for (int i = 0; i < n_tasks; i++) {
		rev_normalized_task_probability[i] = (rev_task_probability[i] - min_probability + 1) / max_probability;
	}
}
SALBPIHoffmanHeuristic::~SALBPIHoffmanHeuristic() {
	degrees.clear();
	previous_degrees.clear();
	assigned_tasks.clear();
	eligible_task_set.clear();
	list_of_items.clear();
	first_task_prob.clear();
	task_task_prob.clear();
	task_permutation.clear();
	task_select_set.clear();
	task_select_probability.clear();
	delete roulette_wheel_selection_;
	delete lower_bounding_;
}
Solution* SALBPIHoffmanHeuristic::hoffman() {
	degrees = problem_->root_degrees;
	int n_assigned = 0;
	task_permutation.clear();
	std::vector<short>task_station(n_tasks, -1);
	std::vector<short>best_assigned_tasks;
	n_stations = -1;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		eligible_task_set.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				eligible_task_set.push_back(i);
			}
		}
		assigned_tasks.clear();
		n_full_loads = 0;
		best_state_.state_score = Big_Int;
		obtain_reduced_loads_without_bounds_with_number_limit(ct, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state_.assigned_tasks.begin(), best_state_.assigned_tasks.end());
		best_assigned_tasks = best_state_.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state_.degrees;
		best_assigned_tasks.clear();
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 1;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations + 1;
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
Solution* SALBPIHoffmanHeuristic::hoffman_with_lower_bounds() {
	degrees = problem_->root_degrees;
	int n_assigned = 0;
	task_permutation.clear();
	std::vector<short>task_station(n_tasks, -1);
	std::vector<short>best_assigned_tasks;
	n_stations = -1;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		eligible_task_set.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				eligible_task_set.push_back(i);
			}
		}
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				list_of_items.push_back(i);
			}
		}
		short ns_lb = n_stations + lower_bounding_->calculate_lb1_lb2_lb3(list_of_items);
		list_of_items.clear();
		if (ns_lb >= ns_ub_) {
			int number_of_variables_ = n_tasks;
			int number_of_objectives_ = 1;
			int number_of_constraints_ = 0;
			Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
			Variable** variables = new Variable * [number_of_variables_];
			for (int i = 0; i < number_of_variables_; i++) {
				variables[i] = new Int(0, number_of_variables_ - 1);
			}
			new_solution->variables_ = variables;
			new_solution->survive_time_ = 0;
			new_solution->objectives_[0] = n_tasks + 1;
			for (int i = 0; i < number_of_variables_; i++) {
				new_solution->set_value(i, task_station[i]);
			}
			return new_solution;
		}
		assigned_tasks.clear();
		n_full_loads = 0;
		best_state_.state_score = Big_Int;
		obtain_reduced_loads_without_bounds_with_number_limit(ct, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state_.assigned_tasks.begin(), best_state_.assigned_tasks.end());
		best_assigned_tasks = best_state_.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state_.degrees;
		best_assigned_tasks.clear();
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 1;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations + 1;
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
Solution* SALBPIHoffmanHeuristic::modified_hoffman() {
	ns_ub_ = n_tasks;
	Solution* local_best = NULL;
	int n_stations;
	for (alpha_obj = 0.000; alpha_obj <= 0.02; alpha_obj += 0.005) {
		for (beta_obj = 0.000; beta_obj <= 0.02; beta_obj += 0.005) {
			for (gamma_obj = 0; gamma_obj <= 0.03; gamma_obj += 0.01) {
				if (ns_ub_ == problem_->root_ns_lb) {
					break;
				}
				Solution* new_solution = hoffman_with_lower_bounds();
				n_stations = (int)new_solution->objectives_[0];
				if (n_stations < ns_ub_) {
					ns_ub_ = n_stations;
					if (local_best == NULL) {
						delete local_best;
					}
					local_best = new_solution->__copy__();
				}
				delete new_solution;
			}
		}
	}
	return local_best;
}
void SALBPIHoffmanHeuristic::obtain_reduced_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1, ii, sub_remaining_time;
	for (ii = start_index; ii < end_index; ii++) {
		int i = eligible_task_set[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if (degrees[j] == 0) {
					eligible_task_set.push_back(j);
				}
			}
			sub_remaining_time = remaining_time - t[i];
			obtain_reduced_loads_without_bounds_with_number_limit(sub_remaining_time, ii + 1, (int)eligible_task_set.size());
			assigned_tasks.pop_back();
			eligible_task_set.erase(eligible_task_set.begin() + end_index, eligible_task_set.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
		if (n_full_loads >= max_n_full_loads_) { return; }
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if ((int)assigned_tasks.size() == 0) { return; }
		double state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state_.state_score > state_score) {
			best_state_.state_score = state_score;
			best_state_.n_stations = n_stations;
			best_state_.degrees = degrees;
			best_state_.assigned_tasks = assigned_tasks;
		}
	}
}
void SALBPIHoffmanHeuristic::obtain_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int full_load = 1, ii, sub_remaining_time;
	for (ii = start_index; ii < end_index; ii++) {
		int i = eligible_task_set[ii];
		if (t[i] <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 0; j < n_tasks; j++) {
				if (degrees[j] == 0) { eligible_task_set.push_back(j); }
			}
			sub_remaining_time = remaining_time - t[i];
			obtain_loads_without_bounds_with_number_limit(sub_remaining_time, end_index, (int)eligible_task_set.size());
			assigned_tasks.pop_back();
			eligible_task_set.erase(eligible_task_set.begin() + end_index, eligible_task_set.end());
			degrees[i] += 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
		}
		if (n_full_loads >= max_n_full_loads_) { return; }
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if ((int)assigned_tasks.size() == 0) { return; }
		double state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state_.state_score > state_score) {
			best_state_.state_score = state_score;
			best_state_.n_stations = n_stations;
			best_state_.degrees = degrees;
			best_state_.assigned_tasks = assigned_tasks;
		}
	}
}
Solution* SALBPIHoffmanHeuristic::hoffman_heuristic() {
	max_n_full_loads_ = 1000;
	degrees = problem_->root_degrees;
	int n_assigned = 0;
	task_permutation.clear();
	std::vector<short>task_station(n_tasks, -1);
	std::vector<short>best_assigned_tasks;
	n_stations = -1;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		eligible_task_set.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				eligible_task_set.push_back(i);
			}
		}
		assigned_tasks.clear();
		n_full_loads = 0;
		best_state_.state_score = Big_Int;
		obtain_heuristic_loads_without_bounds_with_number_limit(ct, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state_.assigned_tasks.begin(), best_state_.assigned_tasks.end());
		best_assigned_tasks = best_state_.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state_.degrees;
		best_assigned_tasks.clear();
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 1;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations + 1;
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
Solution* SALBPIHoffmanHeuristic::hoffman_heuristic_with_lower_bounds() {
	max_n_full_loads_ = 1000;
	degrees = problem_->root_degrees;
	int n_assigned = 0;
	task_permutation.clear();
	std::vector<short>task_station(n_tasks, -1);
	std::vector<short>best_assigned_tasks;
	n_stations = -1;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		eligible_task_set.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				eligible_task_set.push_back(i);
			}
		}
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] >= 0) {
				list_of_items.push_back(i);
			}
		}
		short ns_lb = n_stations + lower_bounding_->calculate_lb1_lb2_lb3(list_of_items);
		list_of_items.clear();
		if (ns_lb >= ns_ub_) {
			int number_of_variables_ = n_tasks;
			int number_of_objectives_ = 1;
			int number_of_constraints_ = 0;
			Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
			Variable** variables = new Variable * [number_of_variables_];
			for (int i = 0; i < number_of_variables_; i++) {
				variables[i] = new Int(0, number_of_variables_ - 1);
			}
			new_solution->variables_ = variables;
			new_solution->survive_time_ = 0;
			new_solution->objectives_[0] = n_tasks + 1;
			for (int i = 0; i < number_of_variables_; i++) {
				new_solution->set_value(i, task_station[i]);
			}
			return new_solution;
		}
		assigned_tasks.clear();
		n_full_loads = 0;
		best_state_.state_score = Big_Int;
		obtain_heuristic_loads_without_bounds_with_number_limit(ct, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state_.assigned_tasks.begin(), best_state_.assigned_tasks.end());
		best_assigned_tasks = best_state_.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state_.degrees;
		best_assigned_tasks.clear();
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 1;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations + 1;
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
void SALBPIHoffmanHeuristic::obtain_heuristic_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int selected_task, sub_remaining_time;
	std::vector<short>sub_degrees;
	std::vector<short>eligible_task_set, elite_task_set;
	while (n_full_loads < max_n_full_loads_) {
		sub_remaining_time = remaining_time;
		sub_degrees = degrees;
		assigned_tasks.clear();
		while (1) {
			for (int i = 0; i < n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (t[i] <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if ((n_tasks > 70) && (t[i] == sub_remaining_time)) {
						elite_task_set.push_back(i);
					}
				}
			}
			if ((int)eligible_task_set.size() == 0) {
				break;
			}
			else if ((int)elite_task_set.size() > 0) {
				eligible_task_set = elite_task_set;
			}
			if (PseudoRandom::rand_double(0.0, 1.0) < 0.5) {
				selected_task = eligible_task_set[0];
				for (int task_index = 1; task_index < (int)eligible_task_set.size(); task_index++) {
					int j = eligible_task_set[task_index];
					if (normalized_task_probability[selected_task] < normalized_task_probability[j]) {
						selected_task = j;
					}
				}
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int j = eligible_task_set[task_index];
					task_select_probability.push_back(normalized_task_probability[j]);
					task_select_set.push_back(j);
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			eligible_task_set.clear();
			elite_task_set.clear();
			sub_remaining_time = sub_remaining_time - t[selected_task];
			assigned_tasks.push_back(selected_task);
			sub_degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				sub_degrees[j] -= 1;
			}
		}
		n_full_loads += 1;
		if ((int)assigned_tasks.size() == 0) {
			continue;
		}
		double state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state_.state_score > state_score) {
			best_state_.state_score = state_score;
			best_state_.n_stations = n_stations;
			best_state_.degrees = sub_degrees;
			best_state_.assigned_tasks = assigned_tasks;
		}
	}
}
Solution* SALBPIHoffmanHeuristic::hoffman_heuristic_ACO(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	alpha_obj = 1.0;
	beta_obj = 1.0;
	gamma_obj = 0.001;
	first_task_prob = first_task_prob_copy;
	task_task_prob = task_task_prob_copy;
	max_n_full_loads_ = 100;
	degrees = problem_->root_degrees;
	int n_assigned = 0;
	task_permutation.clear();
	std::vector<short>task_station(n_tasks, -1);
	std::vector<short>best_assigned_tasks;
	n_stations = -1;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		eligible_task_set.clear();
		for (int i = 0; i < n_tasks; i++) {
			if (degrees[i] == 0) {
				eligible_task_set.push_back(i);
			}
		}
		assigned_tasks.clear();
		n_full_loads = 0;
		best_state_.state_score = Big_Int;
		obtain_heuristic_ACO_loads_without_bounds_with_number_limit(ct, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state_.assigned_tasks.begin(), best_state_.assigned_tasks.end());
		best_assigned_tasks = best_state_.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state_.degrees;
		best_assigned_tasks.clear();
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 1;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations + 1;
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
void SALBPIHoffmanHeuristic::obtain_heuristic_ACO_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index) {
	int selected_task, sub_remaining_time;
	std::vector<short>sub_degrees;
	double state_score, uniform_num, best_task_select_probability;
	std::vector<short>eligible_task_set, elite_task_set, task_sequence_copy;
	while (n_full_loads < max_n_full_loads_) {
		sub_remaining_time = remaining_time;
		sub_degrees = degrees;
		task_sequence_copy = task_permutation;
		assigned_tasks.clear();
		while (1) {
			for (int i = 0; i < n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (t[i] <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if ((n_tasks > 70) && (t[i] == sub_remaining_time)) {
						elite_task_set.push_back(i);
					}
				}
			}
			if ((int)eligible_task_set.size() == 0) {
				break;
			}
			else if ((int)elite_task_set.size() > 0) {
				eligible_task_set = elite_task_set;
			}
			if (task_sequence_copy.size() == 0) {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int i = eligible_task_set[task_index];
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(first_task_prob[i], alpha) * pow(task_probability[i], beta));
				}
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int i = eligible_task_set[task_index];
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(task_task_prob[task_sequence_copy.back()][i], alpha) * pow(task_probability[i], beta));
				}
			}
			uniform_num = PseudoRandom::rand_double(0.0, 1.0);
			if (uniform_num < 0.6) {
				selected_task = task_select_set[0];
				best_task_select_probability = task_select_probability[0];
				for (int i = 1; i < (int)task_select_probability.size(); i++) {
					if (best_task_select_probability < task_select_probability[i]) {
						best_task_select_probability = task_select_probability[i];
						selected_task = task_select_set[i];
					}
				}
			}
			else if (uniform_num < 0.9) {
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
			}
			else {
				for (int i = 0; i < (int)task_select_probability.size(); i++) { task_select_probability[i] = 1.0; }
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
			}
			task_select_set.clear();
			task_select_probability.clear();
			eligible_task_set.clear();
			elite_task_set.clear();
			sub_remaining_time = sub_remaining_time - t[selected_task];
			assigned_tasks.push_back(selected_task);
			task_sequence_copy.push_back(selected_task);
			sub_degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				sub_degrees[j] -= 1;
			}
		}
		n_full_loads += 1;
		if ((int)assigned_tasks.size() == 0) {
			continue;
		}
		state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] / (ct * 1.0) - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state_.state_score > state_score) {
			best_state_.state_score = state_score;
			best_state_.n_stations = n_stations;
			best_state_.degrees = sub_degrees;
			best_state_.assigned_tasks = assigned_tasks;
		}
	}
}