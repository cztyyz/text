#include "StochasticALBPI_heuristic.h"

StochasticALBPISimpleHeuristic::StochasticALBPISimpleHeuristic(Problem* problem) {
	problem_ = (StochasticALBProblemI*)problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	root_degrees = problem_->root_degrees;
	rev_root_degrees = problem_->rev_root_degrees;
	lb2_values = problem_->lb2_values;
	lb3_values = problem_->lb3_values;
	roulette_wheel_selection_ = new RouletteWheelSelection();

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
	int max_successor_num = 0, max_predecessor_num = 0;
	double min_probability, max_probability;
	task_probability.resize(n_tasks);
	rev_task_probability.resize(n_tasks);
	normalized_task_probability.resize(n_tasks);
	rev_normalized_task_probability.resize(n_tasks);
	max_successor_num = *max_element(n_successors.begin(), n_successors.end());
	max_predecessor_num = *max_element(n_predecessors.begin(), n_predecessors.end());
	for (int i = 0; i < n_tasks; i++) {
		task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 0; i < n_tasks; i++) {
		rev_task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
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
StochasticALBPISimpleHeuristic::~StochasticALBPISimpleHeuristic() {
	delete roulette_wheel_selection_;
}
void StochasticALBPISimpleHeuristic::initialize_decoding() {
	degrees = root_degrees;
	rev_degrees = rev_root_degrees;
	task_station.resize(n_tasks, 0);
	for (int i = 0; i < tasks_to_stations.size(); i++) {
		tasks_to_stations[i].clear();
	}
	tasks_to_stations.clear();
	task_permutation.clear();
	station_time.clear();
	objectives.clear();
}
void StochasticALBPISimpleHeuristic::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* StochasticALBPISimpleHeuristic::random_search_heuristic1() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::random_shuffle(task_permutation.begin(), task_permutation.end());
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>assigned_tasks;
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::random_search_heuristic2() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>assigned_tasks;
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int i = eligible_task_set[task_index];
					task_select_set.push_back(i);
					task_select_probability.push_back(1.0);
				}
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				task_select_set.clear();
				task_select_probability.clear();
			}

			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::random_task_priority_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double min_priority, max_priority;
	if (n_tasks < 1000) {
		alpha = 25;
	}
	else {
		alpha = 45;
	}
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>assigned_tasks;
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				min_priority = pow(10, 8); max_priority = 0.0;
				switch (rand() % 4) {
				case 0: {
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						min_priority = min(min_priority, t[i]);
						max_priority = max(max_priority, t[i]);
					}
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (min_priority != max_priority) {
							task_select_probability.push_back(pow(1 + (t[i] - min_priority) / (max_priority - min_priority), alpha));
						}
						else {
							task_select_probability.push_back(1.0);
						}
					}
					break;
				}
				case 1: {
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						min_priority = min(min_priority, n_successors[i]);
						max_priority = max(max_priority, n_successors[i]);
					}
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (min_priority != max_priority) {
							task_select_probability.push_back(pow(1 + (n_successors[i] - min_priority) / (max_priority - min_priority), alpha));
						}
						else {
							task_select_probability.push_back(1.0);
						}
					}
					break;
				}
				case 2: {
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						min_priority = min(min_priority, successors[i].size());
						max_priority = max(max_priority, successors[i].size());
					}
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (min_priority != max_priority) {
							task_select_probability.push_back(pow(1 + (successors[i].size() - min_priority) / (max_priority - min_priority), alpha));
						}
						else {
							task_select_probability.push_back(1.0);
						}
					}
					break;
				}
				case 3: {
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						min_priority = min(min_priority, positional_weight[i]);
						max_priority = max(max_priority, positional_weight[i]);
					}
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (min_priority != max_priority) {
							task_select_probability.push_back(pow(1 + (positional_weight[i] - min_priority) / (max_priority - min_priority), alpha));
						}
						else {
							task_select_probability.push_back(1.0);
						}
					}
					break;
				}
				default:
					break;
				}
				selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				task_select_set.clear();
				task_select_probability.clear();
			}

			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::longest_operation_time_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (t[selected_task] < t[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::shortest_operation_time_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) { break; }
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (t[selected_task] > t[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::maximum_total_number_of_successors_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) { break; }
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (n_successors[selected_task] < n_successors[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::minimum_total_number_of_successors_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) { break; }
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (n_successors[selected_task] > n_successors[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::maximum_total_operation_time_of_successors_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<int>total_operation_time_of_successors(n_tasks, 0);
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				total_operation_time_of_successors[i] += t[j];
			}
		}
	}
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) { unassigned_task_set.push_back(i); }
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (total_operation_time_of_successors[selected_task] < total_operation_time_of_successors[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	total_operation_time_of_successors.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::minimum_total_operation_time_of_successors_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<int>total_operation_time_of_successors(n_tasks, 0);
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				total_operation_time_of_successors[i] += t[j];
			}
		}
	}
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) { break; }
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (total_operation_time_of_successors[selected_task] > total_operation_time_of_successors[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	total_operation_time_of_successors.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::maximum_ranked_positional_weight_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (positional_weight[selected_task] < positional_weight[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::maximum_average_ranked_positional_weight_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<double>average_ranked_positional_weight(n_tasks, 0.0);
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				average_ranked_positional_weight[i] += positional_weight[j];
			}
		}
		average_ranked_positional_weight[i] = average_ranked_positional_weight[i] / ((n_successors[i] + 1) * 1.0);
	}
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) { unassigned_task_set.push_back(i); }
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (average_ranked_positional_weight[selected_task] < average_ranked_positional_weight[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	average_ranked_positional_weight.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* StochasticALBPISimpleHeuristic::maximum_weighted_operation_time_and_successors_heuristic() {
	bool exit_solution = true;
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
		Variable** variables = new Variable * [problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			variables[i] = new Int(0, problem_->number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < problem_->number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

	initialize_decoding();
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set;
	for (int i = 0; i < n_tasks; i++) {
		unassigned_task_set.push_back(i);
	}
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
				int i = eligible_task_set[task_index];
				if (double(t[i] + station_time[n_stations]) == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				selected_task = eligible_task_set[0];
				for (int i = 1; i < (int)eligible_task_set.size(); i++) {
					if (task_probability[selected_task] < task_probability[eligible_task_set[i]]) {
						selected_task = eligible_task_set[i];
					}
				}
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) { sub_hash_value = sub_hash_value % Hash_Size; }
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			degrees[selected_task] = -1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
	elite_task_set.clear();
	obtain_scores();

	Solution* new_solution = new PermutationSolution(problem_->number_of_variables_, problem_->number_of_objectives_, problem_->number_of_constraints_);
	Variable** variables = new Variable * [problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		variables[i] = new Int(0, problem_->number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	for (int i = 0; i < problem_->number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}


StochasticALBPIHoffmanHeuristic::StochasticALBPIHoffmanHeuristic(Problem* problem) :StochasticALBPILowerBounding(problem) {
	problem_ = (StochasticALBProblemI*)problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	root_degrees = problem_->root_degrees;
	rev_root_degrees = problem_->rev_root_degrees;
	root_ns_lb = problem_->root_ns_lb;
	roulette_wheel_selection_ = new RouletteWheelSelection();

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
	alpha_obj = 1.0;
	beta_obj = 1.0;
	gamma_obj = 0.001;
	max_n_full_loads_ = 10000;
	upper_bound = n_tasks;

	int max_successor_num = 0, max_predecessor_num = 0;
	double min_probability, max_probability;
	task_probability.resize(n_tasks);
	rev_task_probability.resize(n_tasks);
	normalized_task_probability.resize(n_tasks);
	rev_normalized_task_probability.resize(n_tasks);
	max_successor_num = *max_element(n_successors.begin(), n_successors.end());
	max_predecessor_num = *max_element(n_predecessors.begin(), n_predecessors.end());
	for (int i = 0; i < n_tasks; i++) {
		task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 0; i < n_tasks; i++) {
		rev_task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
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
StochasticALBPIHoffmanHeuristic::~StochasticALBPIHoffmanHeuristic() {
	delete roulette_wheel_selection_;
}
Solution* StochasticALBPIHoffmanHeuristic::modified_hoffman() {
	upper_bound = n_tasks + 1;
	Solution* local_best = NULL;
	int n_stations;
	for (alpha_obj = 0.000; alpha_obj <= 0.02; alpha_obj += 0.005) {
		for (beta_obj = 0.000; beta_obj <= 0.02; beta_obj += 0.005) {
			for (gamma_obj = 0; gamma_obj <= 0.03; gamma_obj += 0.01) {
				if (upper_bound == root_ns_lb) {
					break;
				}
				Solution* new_solution = hoffman_with_lower_bounds();
				n_stations = (int)new_solution->objectives_[0];
				if (n_stations < upper_bound) {
					upper_bound = n_stations;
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
Solution* StochasticALBPIHoffmanHeuristic::hoffman() {
	max_n_full_loads_ = 10000;
	degrees = root_degrees;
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
		best_state.state_score = Big_Int;
		obtain_reduced_loads_without_bounds_with_number_limit(ct, 0.0, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state.assigned_tasks.begin(), best_state.assigned_tasks.end());
		best_assigned_tasks = best_state.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state.degrees;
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
Solution* StochasticALBPIHoffmanHeuristic::hoffman_with_lower_bounds() {
	max_n_full_loads_ = 10000;
	degrees = root_degrees;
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
		short ns_lb = n_stations + calculate_lb1_lb2_lb3(list_of_items);
		list_of_items.clear();
		if (ns_lb >= upper_bound) {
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
		//previous_degrees.clear();
		best_state.state_score = Big_Int;
		obtain_reduced_loads_without_bounds_with_number_limit(ct, 0.0, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state.assigned_tasks.begin(), best_state.assigned_tasks.end());
		best_assigned_tasks = best_state.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state.degrees;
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
void StochasticALBPIHoffmanHeuristic::obtain_reduced_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index) {
	int full_load = 1, ii, sub_remaining_time;
	double sub_total_var, state_score;
	for (ii = start_index; ii < end_index; ii++) {
		int i = eligible_task_set[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			full_load = 0;
			assigned_tasks.push_back(i);
			//previous_degrees.push_back(degrees);
			degrees[i] -= 1;
			for (int task_index = 0; task_index < (int)successors[i].size(); task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if (degrees[j] == 0) {
					eligible_task_set.push_back(j);
				}
			}
			sub_remaining_time = remaining_time - t[i];
			sub_total_var = total_var + variance[i];
			obtain_reduced_loads_without_bounds_with_number_limit(sub_remaining_time, sub_total_var, ii + 1, (int)eligible_task_set.size());
			assigned_tasks.pop_back();
			eligible_task_set.erase(eligible_task_set.begin() + end_index, eligible_task_set.end());
			//degrees = previous_degrees.back();
			//previous_degrees.pop_back();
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
		state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state.state_score > state_score) {
			best_state.state_score = state_score;
			best_state.n_stations = n_stations;
			best_state.degrees = degrees;
			best_state.assigned_tasks = assigned_tasks;
		}
	}
}
void StochasticALBPIHoffmanHeuristic::obtain_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index) {
	int full_load = 1, ii, sub_remaining_time;
	double sub_total_var, state_score;
	for (ii = start_index; ii < end_index; ii++) {
		int i = eligible_task_set[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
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
			sub_total_var = total_var + variance[i];
			obtain_loads_without_bounds_with_number_limit(sub_remaining_time, sub_total_var, end_index, (int)eligible_task_set.size());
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
		state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state.state_score > state_score) {
			best_state.state_score = state_score;
			best_state.n_stations = n_stations;
			best_state.degrees = degrees;
			best_state.assigned_tasks = assigned_tasks;
		}
	}
}
Solution* StochasticALBPIHoffmanHeuristic::hoffman_heuristic() {
	max_n_full_loads_ = 1000;
	degrees = root_degrees;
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
		best_state.state_score = Big_Int;
		obtain_heuristic_loads_without_bounds_with_number_limit(ct, 0.0, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state.assigned_tasks.begin(), best_state.assigned_tasks.end());
		best_assigned_tasks = best_state.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state.degrees;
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
Solution* StochasticALBPIHoffmanHeuristic::hoffman_heuristic_with_lower_bounds() {
	max_n_full_loads_ = 1000;
	degrees = root_degrees;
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
		short ns_lb = n_stations + calculate_lb1_lb2_lb3(list_of_items);
		list_of_items.clear();
		if (ns_lb >= upper_bound) {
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
		best_state.state_score = Big_Int;
		obtain_heuristic_loads_without_bounds_with_number_limit(ct, 0.0, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state.assigned_tasks.begin(), best_state.assigned_tasks.end());
		best_assigned_tasks = best_state.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state.degrees;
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
void StochasticALBPIHoffmanHeuristic::obtain_heuristic_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index) {
	int selected_task, sub_remaining_time;
	std::vector<short>sub_degrees;
	double sub_total_var, state_score;
	std::vector<short>eligible_task_set, elite_task_set;
	while (n_full_loads < max_n_full_loads_) {
		sub_remaining_time = remaining_time;
		sub_total_var = total_var;
		sub_degrees = degrees;
		assigned_tasks.clear();
		while (1) {
			for (int i = 0; i < n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (t[i] + z_alpha * sqrt(sub_total_var + variance[i]) <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if ((n_tasks > 70) && (t[i] + z_alpha * sqrt(sub_total_var + variance[i]) >= sub_remaining_time + 1.0)) {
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
			sub_total_var = sub_total_var + variance[selected_task];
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
		state_score = ct;
		for (int task_index = 0; task_index < (int)assigned_tasks.size(); task_index++) {
			int i = assigned_tasks[task_index];
			state_score = state_score - t[i] - alpha_obj * positional_weight[i] - beta_obj * (int)successors[i].size() + gamma_obj;
		}
		if (best_state.state_score > state_score) {
			best_state.state_score = state_score;
			best_state.n_stations = n_stations;
			best_state.degrees = sub_degrees;
			best_state.assigned_tasks = assigned_tasks;
		}
	}
}
Solution* StochasticALBPIHoffmanHeuristic::hoffman_heuristic_ACO(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	alpha_obj = 1.0; beta_obj = 1.0; gamma_obj = 0.001;
	first_task_prob = first_task_prob_copy;
	task_task_prob = task_task_prob_copy;
	max_n_full_loads_ = 100;
	degrees = root_degrees;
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
		best_state.state_score = Big_Int;
		obtain_heuristic_ACO_loads_without_bounds_with_number_limit(ct, 0.0, 0, (int)eligible_task_set.size());
		task_permutation.insert(task_permutation.end(), best_state.assigned_tasks.begin(), best_state.assigned_tasks.end());
		best_assigned_tasks = best_state.assigned_tasks;
		for (int task_index = 0; task_index < (int)best_assigned_tasks.size(); task_index++) {
			int i = best_assigned_tasks[task_index];
			task_station[i] = n_stations;
			n_assigned += 1;
		}
		degrees = best_state.degrees;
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
void StochasticALBPIHoffmanHeuristic::obtain_heuristic_ACO_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index) {
	int selected_task, sub_remaining_time;
	std::vector<short>sub_degrees;
	double sub_total_var, state_score, uniform_num, best_task_select_probability;
	std::vector<short>eligible_task_set, elite_task_set, task_sequence_copy;
	while (n_full_loads < max_n_full_loads_) {
		sub_remaining_time = remaining_time;
		sub_total_var = total_var;
		sub_degrees = degrees;
		task_sequence_copy = task_permutation;
		assigned_tasks.clear();
		while (1) {
			for (int i = 0; i < n_tasks; i++) {
				if ((sub_degrees[i] == 0) && (t[i] + z_alpha * sqrt(sub_total_var + variance[i]) <= sub_remaining_time)) {
					eligible_task_set.push_back(i);
					if ((n_tasks > 70) && (t[i] + z_alpha * sqrt(sub_total_var + variance[i]) >= sub_remaining_time + 1.0)) {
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
			sub_total_var = sub_total_var + variance[selected_task];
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
		if (best_state.state_score > state_score) {
			best_state.state_score = state_score;
			best_state.n_stations = n_stations;
			best_state.degrees = sub_degrees;
			best_state.assigned_tasks = assigned_tasks;
		}
	}
}
