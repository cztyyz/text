#include "SALBPIITS.h"

PointerSALBPIIIntergerTS::PointerSALBPIIIntergerTS(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Tabu search utilizing station-oriented encoding";
	termination_criterion_ = termination_criterion;
	tabu_length = 10;
	PointerPermutationSALBPII* permutation_SALBP_ = (PointerPermutationSALBPII*)problem;
	n_tasks = permutation_SALBP_->n_tasks;
	max_n_stations = permutation_SALBP_->max_n_stations;
	root_ct_lb = permutation_SALBP_->root_ct_lb;
	t = permutation_SALBP_->t;
	imm_precedence_matrix = permutation_SALBP_->imm_precedence_matrix;
	all_precedence_matrix = permutation_SALBP_->all_precedence_matrix;
	predecessors = permutation_SALBP_->predecessors;
	successors = permutation_SALBP_->successors;
	current_task_station = new short[n_tasks + 1];
	new_task_station = new short[n_tasks + 1];
	earliest_task_station = new short[n_tasks + 1];
	latest_task_station = new short[n_tasks + 1];
	tabu_list.resize(n_tasks + 1);
	for (int i = 1; i <= n_tasks; i++) {
		tabu_list[i].resize(n_tasks + 1, 0);
	}
	roulette_wheel_selection_ = new RouletteWheelSelection();
}
PointerSALBPIIIntergerTS::~PointerSALBPIIIntergerTS() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	delete roulette_wheel_selection_;
	delete current_station_time;
	delete new_station_time;
	delete current_task_station;
	delete new_task_station;
	delete earliest_task_station;
	delete latest_task_station;
}
void PointerSALBPIIIntergerTS::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	PointerPermutationSALBPII* permutation_SALBP_ = (PointerPermutationSALBPII*)problem_;
	solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	current_station_time = new int[max_n_stations + 1];
	new_station_time = new int[max_n_stations + 1];
	for (int j = 1; j <= max_n_stations; j++) {
		current_station_time[j] = 0;
		new_station_time[j] = 0;
	}
	for (int i = 0; i < n_tasks; i++) {
		current_station_time[(int)solution_->get_value(i) + 1] = current_station_time[(int)solution_->get_value(i) + 1] + t[i + 1];
	}
	for (int i = 0; i < n_tasks; i++) {
		current_task_station[i + 1] = (int)solution_->get_value(i) + 1;
	}
	current_ct = current_station_time[1];
	for (int j = 2; j <= max_n_stations; j++) {
		current_ct = max(current_ct, current_station_time[j]);
	}
	current_score = 0;
	for (int j = 1; j <= max_n_stations; j++) {
		if (current_station_time[j] > root_ct_lb) {
			current_score += (current_station_time[j] - root_ct_lb) * (current_station_time[j] - root_ct_lb);
		}
	}
}
void PointerSALBPIIIntergerTS::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
int PointerSALBPIIIntergerTS::check_assignment(short* task_station, int n_stations, int max_cycle_time) {
	for (int j = 1; j <= n_stations; j++) {
		new_station_time[j] = 0;
	}
	for (int i = 1; i <= n_tasks; i++) {
		int j = task_station[i];
		new_station_time[j] += t[i];
		for (int k = 1; k <= successors[i][0]; k++) {
			j = successors[i][k];
			if (task_station[j] < task_station[i]) {
				printf("********Successor of %d assigned to an earlier station********\n", i);
				return 0;
			}
		}
	}
	for (int j = 1; j <= n_stations; j++) {
		if (new_station_time[j] > max_cycle_time) {
			printf("cycle time is violated\n");
			return 0;
		}
		if (current_station_time[j] != new_station_time[j]) {
			printf("********current_station_time are incorrect********\n");
			return 0;
		}
	}
	return 1;
}
void PointerSALBPIIIntergerTS::evolve() {
	offspring_population_size_ = 0;
	std::vector<int>station_select_set;
	std::vector<double>station_select_probability;
	int selected_station_;
	if (random_->rand_double(0.0, 1.0) < 0.9) {
		for (int j = 1; j <= max_n_stations; j++) {
			if (current_station_time[j] > root_ct_lb) {
				station_select_probability.push_back((current_station_time[j] - root_ct_lb) * (current_station_time[j] - root_ct_lb));
				station_select_set.push_back(j);
			}
		}
		if (station_select_probability.size() > 0) {
			selected_station_ = roulette_wheel_selection_->return_element_from_probabilities(station_select_probability, station_select_set);
		}
		else {
			selected_station_ = random_->rand_int(1, max_n_stations);
		}
		station_select_probability.clear();
		station_select_set.clear();
	}
	else {
		selected_station_ = random_->rand_int(1, max_n_stations);
	}
	int best_insert_ct = (int)1.0e30, best_insert_score = (int)1.0e30;
	int best_swap_ct = (int)1.0e30, best_swap_score =(int) 1.0e30;
	int best_insert[3], best_swap[4];
	for (int i = 1; i <= n_tasks; i++) {
		new_task_station[i] = current_task_station[i];
	}
	for (int j = 1; j <= max_n_stations; j++) {
		new_station_time[j] = current_station_time[j];
	}
	for (int task1 = 1; task1 <= n_tasks; task1++) {
		if (current_task_station[task1] == selected_station_) {
			earliest_task_station[task1] = 1;
			for (int k = 1; k <= predecessors[task1][0]; k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_task_station[task1]) {
					earliest_task_station[task1] = current_task_station[j];
				}
			}
			latest_task_station[task1] = max_n_stations;
			for (int k = 1; k <= successors[task1][0]; k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_task_station[task1]) {
					latest_task_station[task1] = current_task_station[j];
				}
			}
			if (earliest_task_station[task1] != latest_task_station[task1]) {
				for (int station2 = earliest_task_station[task1]; station2 <= latest_task_station[task1]; station2++) {
					int station1 = new_task_station[task1];
					if (station2 == station1) {
						continue;
					}
					new_station_time[station1] -= t[task1];
					new_station_time[station2] += t[task1];
					new_task_station[task1] = station2;
					int new_ct = new_station_time[1];
					for (int j = 2; j <= max_n_stations; j++) {
						new_ct = max(new_ct, new_station_time[j]);
					}
					int new_score = 0;
					for (int j = 1; j <= max_n_stations; j++) {
						if (new_station_time[j] > root_ct_lb) {
							new_score += (new_station_time[j] - root_ct_lb) * (new_station_time[j] - root_ct_lb);
						}
					}
					if ((tabu_list[task1][station2] == 0) || (new_ct < solution_->objectives_[0])) {
						if (new_score < best_insert_score) {
							best_insert[0] = task1;
							best_insert[1] = station1;
							best_insert[2] = station2;
							best_insert_ct = new_ct;
							best_insert_score = new_score;
						}
					}
					new_station_time[station1] += t[task1];
					new_station_time[station2] -= t[task1];
					new_task_station[task1] = station1;
					offspring_population_size_ += 1;
				}
			}
			for (int task2 = 1; task2 <= n_tasks; task2++) {
				if ((all_precedence_matrix[task2][task1] == 0) && (all_precedence_matrix[task1][task2] == 0) && (task2 != task1)) {
					if ((earliest_task_station[task1] <= current_task_station[task2]) && (current_task_station[task2] <= latest_task_station[task1]) && (current_task_station[task2] != current_task_station[task1])) {
						earliest_task_station[task2] = 1;
						for (int k = 1; k <= predecessors[task2][0]; k++) {
							int j = predecessors[task2][k];
							if (current_task_station[j] > earliest_task_station[task2]) {
								earliest_task_station[task2] = current_task_station[j];
							}
						}
						latest_task_station[task2] = max_n_stations;
						for (int k = 1; k <= successors[task2][0]; k++) {
							int j = successors[task2][k];
							if (current_task_station[j] < latest_task_station[task2]) {
								latest_task_station[task2] = current_task_station[j];
							}
						}
						if ((earliest_task_station[task2] <= current_task_station[task1]) && (current_task_station[task1] <= latest_task_station[task2])) {
							int station1 = new_task_station[task1];
							int station2 = new_task_station[task2];
							if (station2 == station1) {
								continue;
							}
							new_station_time[station1] += t[task2] - t[task1];
							new_station_time[station2] += t[task1] - t[task2];
							new_task_station[task1] = station2;
							new_task_station[task2] = station1;
							int new_ct = new_station_time[1];
							for (int j = 2; j <= max_n_stations; j++) {
								new_ct = max(new_ct, new_station_time[j]);
							}
							int new_score = 0;
							for (int j = 1; j <= max_n_stations; j++) {
								if (new_station_time[j] > root_ct_lb) {
									new_score += (new_station_time[j] - root_ct_lb) * (new_station_time[j] - root_ct_lb);
								}
							}
							if (((tabu_list[task1][station2] == 0) && (tabu_list[task2][station1] == 0)) || (new_ct < solution_->objectives_[0])) {
								if (new_score < best_swap_score) {
									best_swap[0] = task1;
									best_swap[1] = station1;
									best_swap[2] = task2;
									best_swap[3] = station2;
									best_swap_ct = new_ct;
									best_swap_score = new_score;
								}
							}
							new_station_time[station1] += t[task1] - t[task2];
							new_station_time[station2] += t[task2] - t[task1];
							new_task_station[task1] = station1;
							new_task_station[task2] = station2;
							offspring_population_size_ += 1;
						}
					}
				}
			}
		}
	}
	if ((best_insert_score < (int)1.0e30) || (best_swap_score < (int)1.0e30)) {
		if (best_insert_score <= best_swap_score) {
			int task1 = best_insert[0];
			int station1 = best_insert[1];
			int station2 = best_insert[2];
			current_ct = best_insert_ct;
			current_score = best_insert_score;
			current_station_time[station1] -= t[task1];
			current_station_time[station2] += t[task1];
			current_task_station[task1] = station2;
			tabu_list[task1][station1] = tabu_length;
		}
		else {
			int task1 = best_swap[0];
			int station1 = best_swap[1];
			int task2 = best_swap[2];
			int station2 = best_swap[3];
			current_ct = best_swap_ct;
			current_score = best_swap_score;
			current_station_time[station1] += t[task2] - t[task1];
			current_station_time[station2] += t[task1] - t[task2];
			current_task_station[task1] = station2;
			current_task_station[task2] = station1;
			tabu_list[task1][station1] = tabu_length;
			tabu_list[task2][station2] = tabu_length;
		}
	}
	for (int i = 1; i <= n_tasks; i++) {
		for (int j = 1; j <= n_tasks; j++) {
			if (tabu_list[i][j] >= 1) {
				tabu_list[i][j] -= 1;
			}
		}
	}
	if (current_ct < solution_->objectives_[0]) {
		solution_->objectives_[0] = current_ct;
		for (int i = 0; i < n_tasks; i++) {
			solution_->set_value(i, current_task_station[i + 1] - 1);
		}
		if (comparator_->compare(solution_, g_best_) == -1) {
			delete g_best_;
			g_best_ = solution_->__copy__();
			problem_->g_best_ = g_best_;
		}		
	}
	if (offspring_population_size_ == 0) {
		offspring_population_size_ = 1;
	}
}
void PointerSALBPIIIntergerTS::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
}
void PointerSALBPIIIntergerTS::after_evolve() {
	// Optional: Implementation if needed
	if (solution_->objectives_[0] == root_ct_lb) {
		problem_->optimality_found = 1;
	}
}


SALBPIIIntergerTS::SALBPIIIntergerTS(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Tabu search utilizing station-oriented encoding";
	termination_criterion_ = termination_criterion;
	tabu_length = 10;
	PermutationSALBPII* permutation_SALBP_ = (PermutationSALBPII*)problem;
	n_tasks = permutation_SALBP_->n_tasks;
	max_n_stations = permutation_SALBP_->max_n_stations;
	root_ct_lb = permutation_SALBP_->root_ct_lb;
	t = permutation_SALBP_->t;
	imm_precedence_matrix = permutation_SALBP_->imm_precedence_matrix;
	all_precedence_matrix = permutation_SALBP_->all_precedence_matrix;
	predecessors = permutation_SALBP_->predecessors;
	successors = permutation_SALBP_->successors;
	current_task_station.resize(n_tasks);
	new_task_station.resize(n_tasks);
	earliest_task_station.resize(n_tasks);
	latest_task_station.resize(n_tasks);
	tabu_list.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		tabu_list[i].resize(n_tasks, 0);
	}
	roulette_wheel_selection_ = new RouletteWheelSelection();
}
SALBPIIIntergerTS::~SALBPIIIntergerTS() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	delete roulette_wheel_selection_;
}
void SALBPIIIntergerTS::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	PermutationSALBPII* permutation_SALBP_ = (PermutationSALBPII*)problem_;
	solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	current_station_time.resize(max_n_stations, 0);
	new_station_time.resize(max_n_stations, 0);
	for (int i = 0; i < n_tasks; i++) {
		current_station_time[(int)solution_->get_value(i)] = current_station_time[(int)solution_->get_value(i)] + t[i];
	}
	current_task_station.clear();
	for (int i = 0; i < solution_->number_of_variables_; i++) {
		current_task_station.push_back((int)solution_->get_value(i));
	}
	current_ct = *max_element(current_station_time.begin(), current_station_time.end());
	current_score = 0;
	for (int j = 0; j < max_n_stations; j++) {
		if (current_station_time[j] > root_ct_lb) {
			current_score += (current_station_time[j] - root_ct_lb) * (current_station_time[j] - root_ct_lb);
		}
	}
}
void SALBPIIIntergerTS::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
int SALBPIIIntergerTS::check_assignment(std::vector<short>task_station, int n_stations, int max_cycle_time) {
	new_station_time.clear();
	new_station_time.resize(n_stations, 0);
	for (int i = 0; i < n_tasks; i++) {
		int j = task_station[i];
		new_station_time[j] += t[i];
		for (int k = 0; k < (int)successors[i].size(); k++) {
			j = successors[i][k];
			if (task_station[j] < task_station[i]) {
				printf("********Successor of %d assigned to an earlier station********\n", i);
				return 0;
			}
		}
	}
	for (int j = 0; j < n_stations; j++) {
		if (new_station_time[j] > max_cycle_time) {
			printf("cycle time is violated\n");
			return 0;
		}
		if (current_station_time[j] != new_station_time[j]) {
			printf("********current_station_time are incorrect********\n");
			return 0;
		}
	}
	return 1;
}
void SALBPIIIntergerTS::evolve() {
	offspring_population_size_ = 0;
	std::vector<int>station_select_set;
	std::vector<double>station_select_probability;
	int selected_station_;
	if (random_->rand_double(0.0, 1.0) < 0.9) {
		for (int j = 0; j < max_n_stations; j++) {
			if (current_station_time[j] > root_ct_lb) {
				station_select_probability.push_back((current_station_time[j] - root_ct_lb) * (current_station_time[j] - root_ct_lb));
				station_select_set.push_back(j);
			}
		}
		if (station_select_probability.size() > 0) {
			selected_station_ = roulette_wheel_selection_->return_element_from_probabilities(station_select_probability, station_select_set);
		}
		else {
			selected_station_ = random_->rand_int(0, max_n_stations - 1);
		}
		station_select_probability.clear();
		station_select_set.clear();
	}
	else {
		selected_station_ = random_->rand_int(0, max_n_stations - 1);
	}
	int best_insert_ct = (int)1.0e30, best_insert_score = (int)1.0e30;
	int best_swap_ct = (int)1.0e30, best_swap_score =(int) 1.0e30;
	int best_insert[3], best_swap[4];
	new_task_station = current_task_station;
	new_station_time = current_station_time;
	for (int task1 = 0; task1 < n_tasks; task1++) {
		if (current_task_station[task1] == selected_station_) {
			earliest_task_station[task1] = 0;
			for (int k = 0; k < (int)predecessors[task1].size(); k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_task_station[task1]) {
					earliest_task_station[task1] = current_task_station[j];
				}
			}
			latest_task_station[task1] = max_n_stations - 1;
			for (int k = 0; k < (int)successors[task1].size(); k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_task_station[task1]) {
					latest_task_station[task1] = current_task_station[j];
				}
			}
			if (earliest_task_station[task1] != latest_task_station[task1]) {
				for (int station2 = earliest_task_station[task1]; station2 <= latest_task_station[task1]; station2++) {
					int station1 = new_task_station[task1];
					if (station2 == station1) {
						continue;
					}
					new_station_time[station1] -= t[task1];
					new_station_time[station2] += t[task1];
					new_task_station[task1] = station2;
					int new_ct = *max_element(new_station_time.begin(), new_station_time.end());
					int new_score = 0;
					for (int j = 0; j < max_n_stations; j++) {
						if (new_station_time[j] > root_ct_lb) {
							new_score += (new_station_time[j] - root_ct_lb) * (new_station_time[j] - root_ct_lb);
						}
					}
					if ((tabu_list[task1][station2] == 0) || (new_ct < solution_->objectives_[0])) {
						if (new_score < best_insert_score) {
							best_insert[0] = task1;
							best_insert[1] = station1;
							best_insert[2] = station2;
							best_insert_ct = new_ct;
							best_insert_score = new_score;
						}
					}
					new_station_time[station1] += t[task1];
					new_station_time[station2] -= t[task1];
					new_task_station[task1] = station1;
					offspring_population_size_ += 1;
				}
			}
			for (int task2 = 0; task2 < n_tasks; task2++) {
				if ((all_precedence_matrix[task2][task1] == 0) && (all_precedence_matrix[task1][task2] == 0) && (task2 != task1)) {
					if ((earliest_task_station[task1] <= current_task_station[task2]) && (current_task_station[task2] <= latest_task_station[task1]) && (current_task_station[task2] != current_task_station[task1])) {
						earliest_task_station[task2] = 0;
						for (int k = 0; k < (int)predecessors[task2].size(); k++) {
							int j = predecessors[task2][k];
							if (current_task_station[j] > earliest_task_station[task2]) {
								earliest_task_station[task2] = current_task_station[j];
							}
						}
						latest_task_station[task2] = max_n_stations - 1;
						for (int k = 0; k < (int)successors[task2].size(); k++) {
							int j = successors[task2][k];
							if (current_task_station[j] < latest_task_station[task2]) {
								latest_task_station[task2] = current_task_station[j];
							}
						}
						if ((earliest_task_station[task2] <= current_task_station[task1]) && (current_task_station[task1] <= latest_task_station[task2])) {
							int station1 = new_task_station[task1];
							int station2 = new_task_station[task2];
							if (station2 == station1) {
								continue;
							}
							new_station_time[station1] += t[task2] - t[task1];
							new_station_time[station2] += t[task1] - t[task2];
							new_task_station[task1] = station2;
							new_task_station[task2] = station1;
							int new_ct = *max_element(new_station_time.begin(), new_station_time.end());
							int new_score = 0;
							for (int j = 0; j < max_n_stations; j++) {
								if (new_station_time[j] > root_ct_lb) {
									new_score += (new_station_time[j] - root_ct_lb) * (new_station_time[j] - root_ct_lb);
								}
							}
							if (((tabu_list[task1][station2] == 0) && (tabu_list[task2][station1] == 0)) || (new_ct < solution_->objectives_[0])) {
								if (new_score < best_swap_score) {
									best_swap[0] = task1;
									best_swap[1] = station1;
									best_swap[2] = task2;
									best_swap[3] = station2;
									best_swap_ct = new_ct;
									best_swap_score = new_score;
								}
							}
							new_station_time[station1] += t[task1] - t[task2];
							new_station_time[station2] += t[task2] - t[task1];
							new_task_station[task1] = station1;
							new_task_station[task2] = station2;
							offspring_population_size_ += 1;
						}
					}
				}
			}
		}
	}
	if ((best_insert_score < (int)1.0e30) || (best_swap_score < (int)1.0e30)) {
		if (best_insert_score <= best_swap_score) {
			int task1 = best_insert[0];
			int station1 = best_insert[1];
			int station2 = best_insert[2];
			current_ct = best_insert_ct;
			current_score = best_insert_score;
			current_station_time[station1] -= t[task1];
			current_station_time[station2] += t[task1];
			current_task_station[task1] = station2;
			tabu_list[task1][station1] = tabu_length;
		}
		else {
			int task1 = best_swap[0];
			int station1 = best_swap[1];
			int task2 = best_swap[2];
			int station2 = best_swap[3];
			current_ct = best_swap_ct; current_score = best_swap_score;
			current_station_time[station1] += t[task2] - t[task1];
			current_station_time[station2] += t[task1] - t[task2];
			current_task_station[task1] = station2;
			current_task_station[task2] = station1;
			tabu_list[task1][station1] = tabu_length;
			tabu_list[task2][station2] = tabu_length;
		}
	}
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (tabu_list[i][j] >= 1) {
				tabu_list[i][j] -= 1;
			}
		}
	}
	if (current_ct < solution_->objectives_[0]) {
		solution_->objectives_[0] = current_ct;
		for (int i = 0; i < current_task_station.size(); i++) {
			solution_->set_value(i, current_task_station[i]);
		}
		if (comparator_->compare(solution_, g_best_) == -1) {
			delete g_best_;
			g_best_ = solution_->__copy__();
			problem_->g_best_ = g_best_;
		}
	}
	if (offspring_population_size_ == 0) {
		offspring_population_size_ = 1;
	}
}
void SALBPIIIntergerTS::after_initialization() {
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
}
void SALBPIIIntergerTS::after_evolve() {	
	// Optional: Implementation if needed
	if (solution_->objectives_[0] == root_ct_lb) {
		problem_->optimality_found = 1;
	}
}