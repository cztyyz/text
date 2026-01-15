#include "SALBPI_heuristic.h"

SALBPISimpleHeuristic::SALBPISimpleHeuristic(Problem* problem) {
	problem_ = (SALBProblemI*)problem;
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
SALBPISimpleHeuristic::~SALBPISimpleHeuristic() {
	delete roulette_wheel_selection_;
}
void SALBPISimpleHeuristic::initialize_decoding() {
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
void SALBPISimpleHeuristic::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* SALBPISimpleHeuristic::random_search_heuristic1() {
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
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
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
Solution* SALBPISimpleHeuristic::random_search_heuristic2() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::random_task_priority_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) { break; }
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
Solution* SALBPISimpleHeuristic::longest_operation_time_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::shortest_operation_time_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::maximum_total_number_of_successors_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::minimum_total_number_of_successors_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::maximum_total_operation_time_of_successors_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::minimum_total_operation_time_of_successors_heuristic() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::maximum_ranked_positional_weight_heuristic() {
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
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::maximum_average_ranked_positional_weight_heuristic() {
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
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
Solution* SALBPISimpleHeuristic::maximum_weighted_operation_time_and_successors_heuristic() {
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
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
