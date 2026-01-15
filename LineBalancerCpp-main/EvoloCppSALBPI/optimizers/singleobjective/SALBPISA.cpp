#include "SALBPISA.h"

SALBPIIntergerSA::SALBPIIntergerSA(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Simulated annealing utilizing station-oriented encoding";
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.98;
	offspring_population_size_ = sub_max_iteration_;
	PermutationSALBPI* permutation_SALBP_ = (PermutationSALBPI*)problem;
	n_tasks = permutation_SALBP_->n_tasks;
	ct = permutation_SALBP_->ct;
	t = permutation_SALBP_->t;
	imm_precedence_matrix = permutation_SALBP_->imm_precedence_matrix;
	all_precedence_matrix = permutation_SALBP_->all_precedence_matrix;
	predecessors = permutation_SALBP_->predecessors;
	successors = permutation_SALBP_->successors;
	current_task_station.resize(n_tasks);
	new_task_station.resize(n_tasks);
	earliest_task_station.resize(n_tasks);
	latest_task_station.resize(n_tasks);
}
SALBPIIntergerSA::~SALBPIIntergerSA() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void SALBPIIntergerSA::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	PermutationSALBPI* permutation_SALBP_ = (PermutationSALBPI*)problem_;
	solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	n_stations = (int)solution_->objectives_[0];
	current_station_time.resize(n_stations, 0);
	new_station_time.resize(n_stations, 0);
	for (int i = 0; i < n_tasks; i++) {
		current_station_time[(int)solution_->get_value(i)] = current_station_time[(int)solution_->get_value(i)] + t[i];
	}
	current_task_station.clear();
	for (int i = 0; i < solution_->number_of_variables_; i++) {
		current_task_station.push_back((int)solution_->get_value(i));
	}
	current_ct = *max_element(current_station_time.begin(), current_station_time.end());
}
void SALBPIIntergerSA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void SALBPIIntergerSA::reduce_station() {
	check_assignment(current_task_station, n_stations, current_ct);
	int selected_station_ = 0;
	for (int j = 1; j < n_stations; j++) {
		if (current_station_time[selected_station_] > current_station_time[j]) {
			selected_station_ = j;
		}
	}
	for (int task1 = 0; task1 < n_tasks; task1++) {
		if (current_task_station[task1] == selected_station_) {
			int earliest_station = 0;
			for (int k = 0; k < (int)predecessors[task1].size(); k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_station) {
					earliest_station = current_task_station[j];
				}
			}
			int latest_station = n_stations - 1;
			for (int k = 0; k < (int)successors[task1].size(); k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_station) {
					latest_station = current_task_station[j];
				}
			}
			if (earliest_station != latest_station) {
				int station1 = current_task_station[task1];
				int station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				current_station_time[station1] -= t[task1];
				current_station_time[station2] += t[task1];
				current_task_station[task1] = station2;
			}
		}
	}
	if (selected_station_ < n_stations - 1) {
		for (int i = 0; i < n_tasks; i++) {
			if (current_task_station[i] > selected_station_) {
				current_task_station[i] -= 1;
			}
		}
	}
	else {
		for (int i = 0; i < n_tasks; i++) {
			if (current_task_station[i] == selected_station_) {
				current_task_station[i] -= 1;
			}
		}
	}
	n_stations -= 1;
	current_station_time.clear();
	current_station_time.resize(n_stations, 0);
	for (int i = 0; i < n_tasks; i++) {
		current_station_time[current_task_station[i]] = current_station_time[current_task_station[i]] + t[i];
	}
	current_ct = *max_element(current_station_time.begin(), current_station_time.end());
}
int SALBPIIntergerSA::check_assignment(std::vector<short>task_station, int n_stations, int max_cycle_time) {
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
void SALBPIIntergerSA::evolve() {
	for (int iter = 0; iter < sub_max_iteration_; iter++) {
		if (current_ct <= ct) {
			reduce_station();
		}
		new_task_station = current_task_station;
		new_station_time = current_station_time;
		if (random_->rand_double(0.0, 1.0) < 0.5) {
			std::vector<int>task_list;
			for (int i = 0; i < n_tasks; i++) {
				if (current_station_time[current_task_station[i]] == current_ct) {
					task_list.push_back(i);
				}
			}
			int task1 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
			int earliest_station = 0;
			for (int k = 0; k < (int)predecessors[task1].size(); k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_station) {
					earliest_station = current_task_station[j];
				}
			}
			int latest_station = n_stations - 1;
			for (int k = 0; k < (int)successors[task1].size(); k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_station) {
					latest_station = current_task_station[j];
				}
			}
			if (earliest_station != latest_station) {
				int station1 = new_task_station[task1];
				int station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				new_station_time[station1] -= t[task1];
				new_station_time[station2] += t[task1];
				new_task_station[task1] = station2;
				int new_ct = *max_element(new_station_time.begin(), new_station_time.end());
				if ((new_ct <= current_ct) || (random_->rand_double(0.0, 1.0)) < exp((current_ct - new_ct) / (temperature_ * current_ct))) {
					current_ct = new_ct;
					current_station_time[station1] -= t[task1];
					current_station_time[station2] += t[task1];
					current_task_station[task1] = station2;
				}
			}
		}
		else {
			std::vector<int>task_list;
			for (int i = 0; i < n_tasks; i++) {
				if (current_station_time[current_task_station[i]] == current_ct) {
					task_list.push_back(i);
				}
			}
			int task1 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
			for (int i = 0; i < n_tasks; i++) {
				earliest_task_station[i] = 0;
				for (int k = 0; k < (int)predecessors[i].size(); k++) {
					int j = predecessors[i][k];
					if (current_task_station[j] > earliest_task_station[i]) {
						earliest_task_station[i] = current_task_station[j];
					}
				}
				latest_task_station[i] = n_stations - 1;
				for (int k = 0; k < (int)successors[i].size(); k++) {
					int j = successors[i][k];
					if (current_task_station[j] < latest_task_station[i]) {
						latest_task_station[i] = current_task_station[j];
					}
				}
			}
			task_list.clear();
			for (int i = 0; i < n_tasks; i++) {
				if ((all_precedence_matrix[i][task1] == 0) && (all_precedence_matrix[task1][i] == 0) && (i != task1)) {
					if ((earliest_task_station[task1] <= current_task_station[i]) && (current_task_station[i] <= latest_task_station[task1])) {
						if ((earliest_task_station[i] <= current_task_station[task1]) && (current_task_station[task1] <= latest_task_station[i])) {
							task_list.push_back(i);
						}
					}
				}
			}
			if ((int)task_list.size() > 0) {
				int task2 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
				int station1 = new_task_station[task1];
				int station2 = new_task_station[task2];
				new_station_time[station1] += t[task2] - t[task1];
				new_station_time[station2] += t[task1] - t[task2];
				new_task_station[task1] = station2;
				new_task_station[task2] = station1;
				int new_ct = *max_element(new_station_time.begin(), new_station_time.end());
				if ((new_ct <= current_ct) || (random_->rand_double(0.0, 1.0) < exp((current_ct - new_ct) / temperature_))) {
					current_ct = new_ct;
					current_station_time[station1] += t[task2] - t[task1];
					current_station_time[station2] += t[task1] - t[task2];
					current_task_station[task1] = station2;
					current_task_station[task2] = station1;
				}
			}
		}
		if ((current_ct <= ct) && (solution_->objectives_[0] > n_stations)) {
			solution_->objectives_[0] = n_stations;
			for (int i = 0; i < current_task_station.size(); i++) {
				solution_->set_value(i, current_task_station[i]);
			}
			if (comparator_->compare(solution_, g_best_) == -1) {
				delete g_best_;
				g_best_ = solution_->__copy__(); 
				problem_->g_best_ = g_best_;
			}
		}
	}
	temperature_ = temperature_ * cooling_rate_;
}
void SALBPIIntergerSA::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void SALBPIIntergerSA::after_evolve() {
	// Optional: Implementation if needed
}


PointerSALBPIIntergerSA::PointerSALBPIIntergerSA(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Simulated annealing utilizing station-oriented encoding";
	termination_criterion_ = termination_criterion;
	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;
	PointerPermutationSALBPI* permutation_SALBP_ = (PointerPermutationSALBPI*)problem;
	n_tasks = permutation_SALBP_->n_tasks;
	ct = permutation_SALBP_->ct;
	t = permutation_SALBP_->t;
	imm_precedence_matrix = permutation_SALBP_->imm_precedence_matrix;
	all_precedence_matrix = permutation_SALBP_->all_precedence_matrix;
	predecessors = permutation_SALBP_->predecessors;
	successors = permutation_SALBP_->successors;
	current_task_station = new short[n_tasks + 1];
	new_task_station = new short[n_tasks + 1];
	earliest_task_station = new short[n_tasks + 1];
	latest_task_station = new short[n_tasks + 1];
}
PointerSALBPIIntergerSA::~PointerSALBPIIntergerSA() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	delete current_station_time;
	delete new_station_time;
	delete current_task_station;
	delete new_task_station;
	delete earliest_task_station;
	delete latest_task_station;
}
void PointerSALBPIIntergerSA::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	PointerPermutationSALBPI* permutation_SALBP_ = (PointerPermutationSALBPI*)problem_;
	solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	n_stations = (int)solution_->objectives_[0];
	current_station_time = new int[n_stations + 1];
	new_station_time = new int[n_stations + 1];
	for (int j = 1; j <= n_stations; j++) {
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
	for (int j = 2; j <= n_stations; j++) {
		current_ct = max(current_ct, current_station_time[j]);
	}
}
void PointerSALBPIIntergerSA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void PointerSALBPIIntergerSA::reduce_station() {
	check_assignment(current_task_station, n_stations, current_ct);
	int selected_station_ = 1;
	for (int j = 2; j <= n_stations; j++) {
		if (current_station_time[selected_station_] > current_station_time[j]) {
			selected_station_ = j;
		}
	}
	for (int task1 = 1; task1 <= n_tasks; task1++) {
		if (current_task_station[task1] == selected_station_) {
			int earliest_station = 1;
			for (int k = 1; k <= predecessors[task1][0]; k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_station) {
					earliest_station = current_task_station[j];
				}
			}
			int latest_station = n_stations;
			for (int k = 1; k <= (int)successors[task1][0]; k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_station) {
					latest_station = current_task_station[j];
				}
			}
			if (earliest_station != latest_station) {
				int station1 = current_task_station[task1];
				int station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				if (station2 == station1) station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				current_station_time[station1] -= t[task1];
				current_station_time[station2] += t[task1];
				current_task_station[task1] = station2;
			}
		}
	}
	if (selected_station_ < n_stations) {
		for (int i = 1; i <= n_tasks; i++) {
			if (current_task_station[i] > selected_station_) {
				current_task_station[i] -= 1;
			}
		}
	}
	else {
		for (int i = 1; i <= n_tasks; i++) {
			if (current_task_station[i] == selected_station_) {
				current_task_station[i] -= 1;
			}
		}
	}
	n_stations -= 1;
	for (int j = 1; j <= n_stations; j++) {
		current_station_time[j] = 0;
	}
	for (int i = 1; i <= n_tasks; i++) {
		current_station_time[current_task_station[i]] += t[i];
	}
	current_ct = current_station_time[1];
	for (int j = 2; j <= n_stations; j++) {
		current_ct = max(current_ct, current_station_time[j]);
	}
}
int PointerSALBPIIntergerSA::check_assignment(short* task_station, int n_stations, int max_cycle_time) {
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
void PointerSALBPIIntergerSA::evolve() {
	for (int iter = 0; iter < sub_max_iteration_; iter++) {
		if (current_ct <= ct) {
			reduce_station();
		}
		for (int i = 1; i <= n_tasks; i++) {
			new_task_station[i] = current_task_station[i];
		}
		for (int j = 1; j <= n_stations; j++) {
			new_station_time[j] = current_station_time[j];
		}
		if (random_->rand_double(0.0, 1.0) < 0.5) {
			std::vector<int>task_list;
			for (int i = 1; i <= n_tasks; i++) {
				if (current_station_time[current_task_station[i]] == current_ct) {
					task_list.push_back(i);
				}
			}
			int task1 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
			int earliest_station = 1;
			for (int k = 1; k <= predecessors[task1][0]; k++) {
				int j = predecessors[task1][k];
				if (current_task_station[j] > earliest_station) {
					earliest_station = current_task_station[j];
				}
			}
			int latest_station = n_stations;
			for (int k = 1; k <= successors[task1][0]; k++) {
				int j = successors[task1][k];
				if (current_task_station[j] < latest_station) {
					latest_station = current_task_station[j];
				}
			}
			if (earliest_station != latest_station) {
				int station1 = new_task_station[task1];
				int station2 = earliest_station + random_->rand_int(0, latest_station - earliest_station);
				new_station_time[station1] -= t[task1];
				new_station_time[station2] += t[task1];
				new_task_station[task1] = station2;
				int new_ct = new_station_time[1];
				for (int j = 2; j <= n_stations; j++) {
					new_ct = max(new_ct, new_station_time[j]);
				}
				if ((new_ct <= current_ct) || (random_->rand_double(0.0, 1.0)) < exp((current_ct - new_ct) / (temperature_ * current_ct))) {
					current_ct = new_ct;
					current_station_time[station1] -= t[task1];
					current_station_time[station2] += t[task1];
					current_task_station[task1] = station2;
				}
			}
		}
		else {
			std::vector<int>task_list;
			for (int i = 1; i <= n_tasks; i++) {
				if (current_station_time[current_task_station[i]] == current_ct) {
					task_list.push_back(i);
				}
			}
			int task1 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
			for (int i = 1; i <= n_tasks; i++) {
				earliest_task_station[i] = 1;
				for (int k = 1; k <= predecessors[i][0]; k++) {
					int j = predecessors[i][k];
					if (current_task_station[j] > earliest_task_station[i]) {
						earliest_task_station[i] = current_task_station[j];
					}
				}
				latest_task_station[i] = n_stations;
				for (int k = 1; k <= successors[i][0]; k++) {
					int j = successors[i][k];
					if (current_task_station[j] < latest_task_station[i]) {
						latest_task_station[i] = current_task_station[j];
					}
				}
			}
			task_list.clear();
			for (int i = 1; i <= n_tasks; i++) {
				if ((all_precedence_matrix[i][task1] == 0) && (all_precedence_matrix[task1][i] == 0) && (i != task1)) {
					if ((earliest_task_station[task1] <= current_task_station[i]) && (current_task_station[i] <= latest_task_station[task1])) {
						if ((earliest_task_station[i] <= current_task_station[task1]) && (current_task_station[task1] <= latest_task_station[i])) {
							task_list.push_back(i);
						}
					}
				}
			}
			if ((int)task_list.size() > 0) {
				int task2 = task_list[random_->rand_int(0, (int)task_list.size() - 1)];
				int station1 = new_task_station[task1];
				int station2 = new_task_station[task2];
				new_station_time[station1] += t[task2] - t[task1];
				new_station_time[station2] += t[task1] - t[task2];
				new_task_station[task1] = station2;
				new_task_station[task2] = station1;
				int new_ct = new_station_time[1];
				for (int j = 2; j <= n_stations; j++) {
					new_ct = max(new_ct, new_station_time[j]);
				}
				if ((new_ct <= current_ct) || (random_->rand_double(0.0, 1.0) < exp((current_ct - new_ct) / temperature_))) {
					current_ct = new_ct;
					current_station_time[station1] += t[task2] - t[task1];
					current_station_time[station2] += t[task1] - t[task2];
					current_task_station[task1] = station2;
					current_task_station[task2] = station1;
				}
			}
		}
		if ((current_ct <= ct) && (solution_->objectives_[0] > n_stations)) {
			solution_->objectives_[0] = n_stations;
			for (int i = 0; i < n_tasks; i++) {
				solution_->set_value(i, current_task_station[i + 1] - 1);
			}
			if (comparator_->compare(solution_, g_best_) == -1) {
				delete g_best_;
				g_best_ = solution_->__copy__(); 
				problem_->g_best_ = g_best_;
			}
		}
	}
	temperature_ = temperature_ * cooling_rate_;
}
void PointerSALBPIIntergerSA::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void PointerSALBPIIntergerSA::after_evolve() {
	// Optional: Implementation if needed
}
