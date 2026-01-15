#include "SALBPII_problems.h"
#include "SALBPI_lower_bounding.h"

PointerALBPIIBase::PointerALBPIIBase() :PointerALBPIBase() {
	problem_name_ = "ALBPIIBase";
}
PointerALBPIIBase::~PointerALBPIIBase() {
}


PointerSALBProblemII::PointerSALBProblemII(std::string file_path, std::string filename) :PointerALBPIIBase() {
	problem_name_ = "SimpleALBPII";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	search_direction = 1;
	reverse_direction = 0;
	seed = 3.1567;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	__read_instance_from_file(file_path, filename);
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;

	degrees = new short[n_tasks + 1];
	rev_degrees = new short[n_tasks + 1];
	task_permutation = new short[n_tasks + 1];
	feasible_task_permutation = new short[n_tasks + 1];
	task_station = new short[n_tasks + 1];
	station_time = new double[n_tasks + 1];
	objectives = new double[number_of_objectives_];
	tasks_to_stations = new short* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		tasks_to_stations[i] = new short[n_tasks + 1];
	}
	int max_successor_num = 0, max_predecessor_num = 0;
	double min_probability, max_probability;
	task_probability = new double[n_tasks + 1];
	rev_task_probability = new double[n_tasks + 1];
	normalized_task_probability = new double[n_tasks + 1];
	rev_normalized_task_probability = new double[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		if (max_successor_num < n_successors[i]) max_successor_num = n_successors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		task_probability[i] = t[i] / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (max_predecessor_num < n_predecessors[i]) max_predecessor_num = n_predecessors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_task_probability[i] = t[i] / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
	}
	min_probability = task_probability[1];
	max_probability = task_probability[1];
	for (int i = 2; i <= n_tasks; i++) {
		min_probability = min(min_probability, task_probability[i]);
		max_probability = min(max_probability, task_probability[i]);
	}
	for (int i = 1; i <= n_tasks; i++) {
		normalized_task_probability[i] = (task_probability[i] - min_probability + 1) / max_probability;
	}
	min_probability = rev_task_probability[1];
	max_probability = rev_task_probability[1];
	for (int i = 2; i <= n_tasks; i++) {
		min_probability = min(min_probability, rev_task_probability[i]);
		max_probability = min(max_probability, rev_task_probability[i]);
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_normalized_task_probability[i] = (rev_task_probability[i] - min_probability + 1) / max_probability;
	}
}
PointerSALBProblemII::~PointerSALBProblemII() {
	for (int i = 1; i <= n_tasks; i++) {
		delete[] imm_precedence_matrix[i];
		delete[] all_precedence_matrix[i];
		delete[] successors[i];
		delete[] predecessors[i];
	}
	delete[] imm_precedence_matrix;
	delete[] all_precedence_matrix;
	delete[] predecessors;
	delete[] successors;
	delete[] t;
	delete[] n_successors;
	delete[] n_predecessors;
	delete[] positional_weight;
	delete[] rev_positional_weight;
	delete[] hash_values;
	delete[] lb2_values;
	delete[] lb3_values;
	delete[] root_degrees;
	delete[] rev_root_degrees;
	delete roulette_wheel_selection_;

	for (int i = 1; i <= n_tasks; i++) {
		delete[] tasks_to_stations[i];
	}
	delete[] tasks_to_stations;
	delete[] degrees;
	delete[] rev_degrees;
	delete[] task_permutation;
	delete[] feasible_task_permutation;
	delete[] task_station;
	delete[] station_time;
	delete[] objectives;
	delete[] task_probability;
	delete[] rev_task_probability;
	delete[] normalized_task_probability;
	delete[] rev_normalized_task_probability;
}
void PointerSALBProblemII::__read_instance_from_file(std::string file_path, std::string filename) {
	file_path_ = file_path;
	filename_ = filename;
	std::string file_path_and_name = file_path_ + filename;
	std::ifstream input(file_path_and_name);
	if (!input) {
		printf("Unable to open for input\n"); exit(1);
	}
	std::string line;
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> n_tasks;
		printf("task number=%d\n", n_tasks);
		break;
	}
	number_of_variables_ = n_tasks;
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> max_n_stations;
		printf("station number=%d\n", max_n_stations);
		break;
	}
	t = new int[n_tasks + 1];
	t[0] = n_tasks;
	for (int i = 1; i <= n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		std::stringstream(line) >> t[i] >> t[i];
	}
	imm_precedence_matrix = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		imm_precedence_matrix[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			imm_precedence_matrix[i][j] = 0;
		}
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream sline(line);
		int i, j;
		sline >> i; sline.ignore(); sline >> j;
		if ((i == j) || (i < 1) || (i > n_tasks) || (j < 1) || (j > n_tasks)) {
			fprintf(stderr, "Error reading predecessors.\n");
			return;
		}
		imm_precedence_matrix[i][j] = 1;
	}
	seed = 3.1567;
	hash_values = new int[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		hash_values[i] = randomize(Hash_Size) - 1;
	}
	close_precedence();
	find_successors();
	compute_positional_weights();
	obtain_low_bound();
}
void PointerSALBProblemII::obtain_low_bound() {
	int t_sum = 0;
	for (int i = 1; i <= n_tasks; i++) {
		t_sum += t[i];
	}
	root_ct_lb = (int)ceil((double)t_sum / (double)max_n_stations);
	for (int i = 1; i <= n_tasks; i++) {
		if (root_ct_lb < t[i]) {
			root_ct_lb = t[i];
		}
	}
	std::cout << "root_ct_lb=" << root_ct_lb << ' ' << std::endl;
}
void PointerSALBProblemII::initialize_decoding() {
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = root_degrees[i];
		rev_degrees[i] = rev_root_degrees[i];
		task_station[i] = 0;
		station_time[i] = 0;
	}
	for (int j = 1; j <= n_tasks; j++) {
		for (int i = 1; i <= n_tasks; i++) {
			tasks_to_stations[j][i] = 0;
		}
	}
}
void PointerSALBProblemII::decoding1() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	while (n_assigned < n_tasks) {
		for (int task_index = 1; task_index <= n_tasks; task_index++) {
			int i = task_permutation[task_index];
			if (degrees[i] == 0) {
				selected_task = i;
				break;
			}
		}
		feasible_task_permutation[++n_assigned] = selected_task;
		degrees[selected_task] -= 1;
		for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
			int j = successors[selected_task][task_index];
			degrees[j] -= 1;
		}
	}
	n_assigned = 0;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (n_assigned < n_tasks) {
			if ((t[feasible_task_permutation[n_assigned + 1]] + station_time[n_stations] <= ct) || (n_stations == max_n_stations)) {
				selected_task = feasible_task_permutation[n_assigned + 1];
				station_time[n_stations] += t[selected_task];
				task_station[selected_task] = n_stations;
				tasks_to_stations[n_stations][++depth] = selected_task;
				sub_hash_value += hash_values[selected_task];
				if (sub_hash_value > Hash_Size) {
					sub_hash_value = sub_hash_value % Hash_Size;
				}
				n_assigned += 1;
			}
			else {
				break;
			}
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::decoding3() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] == ct) {
					elite_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else if (elite_task_set.size() == 0) {
				selected_task = eligible_task_set[0];
			}
			else {
				selected_task = elite_task_set[0];
			}
			station_time[n_stations] += t[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::random_decoding1() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::random_shuffle(task_permutation + 1, task_permutation + n_tasks + 1);
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::random_decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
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
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::heuristic_decoding() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	double min_priority, max_priority;
	if (n_tasks < 1000) {
		alpha = 25;
	}
	else {
		alpha = 45;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				min_priority = pow(10, 8);
				max_priority = 0.0;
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
						min_priority = min(min_priority, successors[i][0]);
						max_priority = max(max_priority, successors[i][0]);
					}
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (min_priority != max_priority) {
							task_select_probability.push_back(pow(1 + (successors[i][0] - min_priority) / (max_priority - min_priority), alpha));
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
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::ranked_positional_weight_heuristic_decoding() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && t[i] + station_time[n_stations] == ct) {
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
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerSALBProblemII::obtain_scores() {
	int cycle_time = (int)station_time[1];
	for (int j = 2; j <= max_n_stations; j++) {
		if (cycle_time < station_time[j]) {
			cycle_time = (int)station_time[j];
		}
	}
	objectives[0] = cycle_time;
	objectives[1] = cycle_time;
}
Solution* PointerSALBProblemII::create_evaluate_random_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		random_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerSALBProblemII::create_evaluate_heuristic_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerSALBProblemII::create_evaluate_ranked_positional_weight_heuristic_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		ranked_positional_weight_heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerSALBProblemII::create_evaluate_random_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		random_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerSALBProblemII::create_evaluate_heuristic_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerSALBProblemII::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		ranked_positional_weight_heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
std::string PointerSALBProblemII::get_name() {
	return problem_name_;
}


PointerFloatSALBPII::PointerFloatSALBPII(std::string file_path, std::string filename) : PointerSALBProblemII(file_path, filename) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
PointerFloatSALBPII::~PointerFloatSALBPII() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerFloatSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* PointerFloatSALBPII::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerFloatSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	initialize_decoding();
	remedy_solution(solution);
	double* task_variables = new double[number_of_variables_ + 1];
	for (int i = 0; i < number_of_variables_; i++) {
		task_variables[i + 1] = solution->get_value(i);
		task_permutation[i + 1] = i + 1;
	}
	for (int i = 1; i < number_of_variables_; i++) {
		for (int j = i + 1; j < number_of_variables_ + 1; j++) {
			if (task_variables[i] < task_variables[j]) {
				double temp_variables;
				int temp_task;
				temp_variables = task_variables[i];
				task_variables[i] = task_variables[j];
				task_variables[j] = temp_variables;
				temp_task = task_permutation[i];
				task_permutation[i] = task_permutation[j];
				task_permutation[j] = temp_task;
			}
		}
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
	delete[] task_variables;
	int ct_start = (int)ceil(root_ct_lb), ct_end = int(solution->objectives_[0]);
	int ct_gap = ct_end - ct_start;
	while (1) {
		if (ct_start + 2 >= ct_end) {
			break;
		}
		ct = ct_end;
		initialize_decoding();
		remedy_solution(solution);
		double* task_variables = new double[number_of_variables_ + 1];
		for (int i = 0; i < number_of_variables_; i++) {
			task_variables[i + 1] = solution->get_value(i);
			task_permutation[i + 1] = i + 1;
		}
		for (int i = 1; i < number_of_variables_; i++) {
			for (int j = i + 1; j < number_of_variables_ + 1; j++) {
				if (task_variables[i] < task_variables[j]) {
					double temp_variables;
					int temp_task;
					temp_variables = task_variables[i];
					task_variables[i] = task_variables[j];
					task_variables[j] = temp_variables;
					temp_task = task_permutation[i];
					task_permutation[i] = task_permutation[j];
					task_permutation[j] = temp_task;
				}
			}
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		delete[] task_variables;
		if (solution->objectives_[0] <= ct) {
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_end -= ct_gap;
		}
		else {
			ct_end += ct_gap;
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_start = ct;
		}
	}
	ct = ct_start;
	while (1) {
		initialize_decoding();
		remedy_solution(solution);
		double* task_variables = new double[number_of_variables_ + 1];
		for (int i = 0; i < number_of_variables_; i++) {
			task_variables[i + 1] = solution->get_value(i);
			task_permutation[i + 1] = i + 1;
		}
		for (int i = 1; i < number_of_variables_; i++) {
			for (int j = i + 1; j < number_of_variables_ + 1; j++) {
				if (task_variables[i] < task_variables[j]) {
					double temp_variables;
					int temp_task;
					temp_variables = task_variables[i];
					task_variables[i] = task_variables[j];
					task_variables[j] = temp_variables;
					temp_task = task_permutation[i];
					task_permutation[i] = task_permutation[j];
					task_permutation[j] = temp_task;
				}
			}
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		delete[] task_variables;
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void PointerFloatSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	remedy_solution(solution);
	double* task_variables = new double[number_of_variables_ + 1];
	for (int i = 0; i < number_of_variables_; i++) {
		task_variables[i + 1] = solution->get_value(i);
		task_permutation[i + 1] = i + 1;
	}
	for (int i = 1; i < number_of_variables_; i++) {
		for (int j = i + 1; j < number_of_variables_ + 1; j++) {
			if (task_variables[i] < task_variables[j]) {
				double temp_variables;
				int temp_task;
				temp_variables = task_variables[i];
				task_variables[i] = task_variables[j];
				task_variables[j] = temp_variables;
				temp_task = task_permutation[i];
				task_permutation[i] = task_permutation[j];
				task_permutation[j] = temp_task;
			}
		}
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
	delete[] task_variables;
}
void PointerFloatSALBPII::remedy_solution(Solution* solution) {
	for (int i = 0; i < solution->size(); i++) {
		double value = solution->get_value(i);
		if (value < lower_bound_[i]) {
			solution->set_value(i, lower_bound_[i]);
		}
		else if (value > upper_bound_[i]) {
			solution->set_value(i, upper_bound_[i]);
		}
	}
}
std::string PointerFloatSALBPII::get_name() {
	return problem_name_;
}


PointerPermutationSALBPII::PointerPermutationSALBPII(std::string file_path, std::string filename) : PointerSALBProblemII(file_path, filename) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PointerPermutationSALBPII::~PointerPermutationSALBPII() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerPermutationSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	double lower_bound = lower_bound_[0], upper_bound = upper_bound_[0];
	std::vector<int>values;
	for (int i = (int)lower_bound; i <= (int)upper_bound; i++) {
		values.push_back(i);
	}
	std::random_shuffle(values.begin(), values.end());
	for (int i = 0; i < number_of_variables_; i++) {
		Variable* variable = new Int(lower_bound_[0], upper_bound_[0]);
		variable->set_value(values[i]);
		variables[i] = variable;
	}
	values.clear();
	return variables;
}
Solution* PointerPermutationSALBPII::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerPermutationSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation[i + 1] = (int)solution->get_value(i) + 1;
	}
	decoding1();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
	int ct_start = (int)ceil(root_ct_lb), ct_end = int(solution->objectives_[0]);
	int ct_gap = ct_end - ct_start;
	while (1) {
		if (ct_start + 2 >= ct_end) {
			break;
		}
		ct = ct_end;
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation[i + 1] = (int)solution->get_value(i) + 1;
		}
		decoding1();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_end -= ct_gap;
		}
		else {
			ct_end += ct_gap;
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_start = ct;
		}
	}
	ct = ct_start;
	while (1) {
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation[i + 1] = (int)solution->get_value(i) + 1;
		}
		decoding1();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void PointerPermutationSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation[i + 1] = (int)solution->get_value(i) + 1;
	}
	decoding1();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
std::string PointerPermutationSALBPII::get_name() {
	return problem_name_;
}


PointerAntSALBPII::PointerAntSALBPII(std::string file_path, std::string filename) : PointerSALBProblemII(file_path, filename) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void PointerAntSALBPII::initialize_decoding() {
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = root_degrees[i];
		rev_degrees[i] = rev_root_degrees[i];
		task_station[i] = 0;
		station_time[i] = 0;
	}
	for (int j = 1; j <= n_tasks; j++) {
		for (int i = 1; i <= n_tasks; i++) {
			tasks_to_stations[j][i] = 0;
		}
	}
}
void PointerAntSALBPII::probability_decoding1() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	double uniform_num, best_task_select_probability;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				if (n_assigned == 0) {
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
						task_select_probability.push_back(pow(task_task_prob[feasible_task_permutation[n_assigned]][i], alpha) * pow(task_probability[i], beta));
					}
				}
				uniform_num = random_->rand_double(0.0, 1.0);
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerAntSALBPII::probability_decoding2() {
	uint64_t sub_hash_value = 0;
	int  n_assigned = 0, selected_task = -1, depth = 0;
	double uniform_num, sum_task_station_prob, best_task_select_probability;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations))) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int i = eligible_task_set[task_index];
					sum_task_station_prob = 0.0;
					for (int j = 1; j <= n_stations; j++) {
						sum_task_station_prob += task_station_prob[i][j];
					}
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
				}
				uniform_num = random_->rand_double(0.0, 1.0);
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerAntSALBPII::obtain_scores() {
	int cycle_time = (int)station_time[1];
	for (int j = 2; j <= max_n_stations; j++) {
		if (cycle_time < station_time[j]) {
			cycle_time = (int)station_time[j];
		}
	}
	objectives[0] = cycle_time;
	objectives[1] = cycle_time;
	std::cout << objectives[0] << ' ' << objectives[1] << ' ' << ' ';
}
Solution* PointerAntSALBPII::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	first_task_prob.resize(number_of_variables_ + 1);
	for (int i = 0; i < number_of_variables_; i++) {
		first_task_prob[i + 1] = first_task_prob_copy[i];
	}
	task_task_prob.resize(number_of_variables_ + 1);
	for (int i = 1; i <= number_of_variables_; i++) {
		task_task_prob[i].resize(number_of_variables_ + 1);
		for (int j = 0; j < number_of_variables_; j++) {
			task_task_prob[i][j + 1] = task_task_prob_copy[i - 1][j];
		}
	}
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		probability_decoding1();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerAntSALBPII::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
	task_station_prob.resize(number_of_variables_ + 1);
	for (int i = 1; i <= number_of_variables_; i++) {
		task_station_prob[i].resize(number_of_variables_ + 1);
		for (int j = 0; j < number_of_variables_; j++) {
			task_station_prob[i][j + 1] = task_station_prob_copy[i - 1][j];
		}
	}
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		probability_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i + 1] - 1);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* PointerAntSALBPII::create_solution1(Solution* g_best, std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	ct = (int)g_best->objectives_[0] - 1;
	first_task_prob.resize(number_of_variables_ + 1);
	for (int i = 0; i < number_of_variables_; i++) {
		first_task_prob[i + 1] = first_task_prob_copy[i];
	}
	task_task_prob.resize(number_of_variables_ + 1);
	for (int i = 1; i <= number_of_variables_; i++) {
		task_task_prob[i].resize(number_of_variables_ + 1);
		for (int j = 0; j < number_of_variables_; j++) {
			task_task_prob[i][j + 1] = task_task_prob_copy[i - 1][j];
		}
	}
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	initialize_decoding();
	probability_decoding1();
	obtain_scores();
	new_solution->survive_time_ = 0;
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i + 1] - 1);
	}
	return new_solution;
}
Solution* PointerAntSALBPII::create_solution2(Solution* g_best, std::vector<std::vector<double>>task_station_prob_copy) {
	ct = (int)g_best->objectives_[0] - 1;
	task_station_prob.resize(number_of_variables_ + 1);
	for (int i = 1; i <= number_of_variables_; i++) {
		task_station_prob[i].resize(number_of_variables_ + 1);
		for (int j = 0; j < number_of_variables_; j++) {
			task_station_prob[i][j + 1] = task_station_prob_copy[i - 1][j];
		}
	}
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	initialize_decoding();
	probability_decoding2();
	obtain_scores();
	new_solution->survive_time_ = 0;
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i + 1] - 1);
	}
	return new_solution;
}
Variable** PointerAntSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	double lower_bound = lower_bound_[0], upper_bound = upper_bound_[0];
	std::vector<int>values;
	for (int i = (int)lower_bound; i <= (int)upper_bound; i++) {
		values.push_back(i);
	}
	std::random_shuffle(values.begin(), values.end());
	for (int i = 0; i < number_of_variables_; i++) {
		Variable* variable = new Int(lower_bound_[0], upper_bound_[0]);
		variable->set_value(values[i]);
		variables[i] = variable;
	}
	values.clear();
	return variables;
}
Solution* PointerAntSALBPII::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerAntSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation[i + 1] = (int)solution->get_value(i) + 1;
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void PointerAntSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation[i + 1] = (int)solution->get_value(i) + 1;
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
std::string PointerAntSALBPII::get_name() {
	return problem_name_;
}


ALBPIIBase::ALBPIIBase() :ALBPIBase() {
	problem_name_ = "ALBPIIBase";
}
ALBPIIBase::~ALBPIIBase() {
}


SALBProblemII::SALBProblemII(std::string file_path, std::string filename) :ALBPIIBase() {
	problem_name_ = "SimpleALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	search_direction = 1;
	reverse_direction = 0;
	seed = 3.1567;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	__read_instance_from_file(file_path, filename);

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
SALBProblemII::~SALBProblemII() {
	delete roulette_wheel_selection_;
}
void SALBProblemII::__read_instance_from_file(std::string file_path, std::string filename) {
	file_path_ = file_path; 
	filename_ = filename;
	std::string file_path_and_name = file_path_ + filename;
	std::ifstream input(file_path_and_name);
	if (!input) {
		printf("Unable to open for input\n"); exit(1);
	}
	std::string line;
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> n_tasks;
		printf("task number=%d\n", n_tasks);
		break;
	}
	number_of_variables_ = n_tasks;
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> max_n_stations;
		printf("station number=%d\n", max_n_stations);
		break;
	}
	t.resize(n_tasks);
	for (int i = 0; i < n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		std::stringstream(line) >> t[i] >> t[i];
	}
	imm_precedence_matrix.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		imm_precedence_matrix[i].resize(n_tasks, 0);
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream sline(line);
		int i, j;
		sline >> i; sline.ignore(); sline >> j;
		if ((i == j) || (i < 1) || (i > n_tasks) || (j < 1) || (j > n_tasks)) {
			fprintf(stderr, "Error reading predecessors.\n");
		}
		imm_precedence_matrix[i - 1][j - 1] = 1;
	}
	seed = 3.1567;
	for (int i = 0; i < n_tasks; i++) {
		hash_values.push_back(randomize(Hash_Size) - 1);
	}
	close_precedence();
	find_successors();
	compute_positional_weights();
	obtain_low_bound();
}
void SALBProblemII::obtain_low_bound(void) {
	int t_sum = 0;
	for (int i = 0; i < n_tasks; i++) {
		t_sum += t[i];
	}
	root_ct_lb = (int)ceil((double)t_sum / (double)max_n_stations);
	for (int i = 0; i < n_tasks; i++) {
		if (root_ct_lb < t[i]) {
			root_ct_lb = t[i];
		}
	}
	std::cout << "root_ct_lb=" << root_ct_lb << ' ' << std::endl;
};
void SALBProblemII::initialize_decoding() {
	degrees = root_degrees;
	rev_degrees = rev_root_degrees;
	task_station.resize(n_tasks, 0);
	for (int i = 0; i < (int)tasks_to_stations.size(); i++) {
		tasks_to_stations[i].clear();
	}
	tasks_to_stations.clear();
	task_permutation.clear();
	station_time.clear();
	objectives.clear();
}
void SALBProblemII::decoding1() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
	while ((int)unassigned_task_set.size() > 0) {
		for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
			int i = unassigned_task_set[task_index];
			if (degrees[i] == 0) {
				selected_task = i;	break;
			}
		}
		unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
		feasible_task_permutation.push_back(selected_task);
		degrees[selected_task] -= 1;
		for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
			int j = successors[selected_task][task_index];
			degrees[j] -= 1;
		}
	}
	unassigned_task_set = feasible_task_permutation;
	std::vector<short>assigned_task_set;
	std::vector<short>assigned_tasks;
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		while ((int)unassigned_task_set.size() > 0) {
			if ((t[unassigned_task_set[0]] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1)) {
				selected_task = unassigned_task_set[0];
				station_time[n_stations] += t[selected_task];
				unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
				assigned_task_set.push_back(selected_task);
				sub_hash_value += hash_values[selected_task];
				if (sub_hash_value > Hash_Size) {
					sub_hash_value = sub_hash_value % Hash_Size;
				}
				task_station[selected_task] = n_stations;
				assigned_tasks.push_back(selected_task);
			}
			else {
				break;
			}
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
}
void SALBProblemII::decoding2() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::decoding3() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			else if (elite_task_set.size() == 0) {
				selected_task = eligible_task_set[0];
			}
			else {
				selected_task = elite_task_set[0];
			}
			station_time[n_stations] += t[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::random_decoding1() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::random_shuffle(task_permutation.begin(), task_permutation.end());
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::random_decoding2() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::heuristic_decoding() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double min_priority, max_priority;
	if (n_tasks < 1000) {
		alpha = 25;
	}
	else {
		alpha = 45;
	}
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::ranked_positional_weight_heuristic_decoding() {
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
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
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			task_permutation.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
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
}
void SALBProblemII::obtain_scores() {
	int cycle_time = (int)station_time[0];
	for (int j = 1; j < max_n_stations; j++) {
		if (cycle_time < station_time[j]) {
			cycle_time = (int)station_time[j];
		}
	}
	objectives.push_back(cycle_time);
	objectives.push_back(cycle_time);
}
Solution* SALBProblemII::create_evaluate_random_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		random_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* SALBProblemII::create_evaluate_heuristic_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* SALBProblemII::create_evaluate_ranked_positional_weight_heuristic_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		ranked_positional_weight_heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* SALBProblemII::create_evaluate_random_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		random_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* SALBProblemII::create_evaluate_heuristic_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* SALBProblemII::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		ranked_positional_weight_heuristic_decoding();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
std::string SALBProblemII::get_name() {
	return problem_name_;
}


FloatSALBPII::FloatSALBPII(std::string file_path, std::string filename) : SALBProblemII(file_path, filename) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
FloatSALBPII::~FloatSALBPII() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** FloatSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatSALBPII::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	initialize_decoding();
	remedy_solution(solution);
	std::vector<double>task_variables;
	for (int i = 0; i < number_of_variables_; i++) {
		task_variables.push_back(solution->get_value(i));
		task_permutation.push_back(i);
	}
	for (int i = 0; i < number_of_variables_ - 1; i++) {
		for (int j = i + 1; j < number_of_variables_; j++) {
			if (task_variables[i] < task_variables[j]) {
				std::swap(task_variables[i], task_variables[j]);
				std::swap(task_permutation[i], task_permutation[j]);
			}
		}
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
	int ct_start = (int)ceil(root_ct_lb), ct_end = int(solution->objectives_[0]);
	int ct_gap = ct_end - ct_start;
	while (1) {
		if (ct_start + 2 >= ct_end) {
			break;
		}
		ct = ct_end;
		initialize_decoding();
		remedy_solution(solution);
		std::vector<double>task_variables;
		for (int i = 0; i < number_of_variables_; i++) {
			task_variables.push_back(solution->get_value(i));
			task_permutation.push_back(i);
		}
		for (int i = 0; i < number_of_variables_ - 1; i++) {
			for (int j = i + 1; j < number_of_variables_; j++) {
				if (task_variables[i] < task_variables[j]) {
					std::swap(task_variables[i], task_variables[j]);
					std::swap(task_permutation[i], task_permutation[j]);
				}
			}
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_end -= ct_gap;
		}
		else {
			ct_end += ct_gap;
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_start = ct;
		}
	}
	ct = ct_start;
	while (1) {
		initialize_decoding();
		remedy_solution(solution);
		std::vector<double>task_variables;
		for (int i = 0; i < number_of_variables_; i++) {
			task_variables.push_back(solution->get_value(i));
			task_permutation.push_back(i);
		}
		for (int i = 0; i < number_of_variables_ - 1; i++) {
			for (int j = i + 1; j < number_of_variables_; j++) {
				if (task_variables[i] < task_variables[j]) {
					std::swap(task_variables[i], task_variables[j]);
					std::swap(task_permutation[i], task_permutation[j]);
				}
			}
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void FloatSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	remedy_solution(solution);
	std::vector<double>task_variables;
	for (int i = 0; i < number_of_variables_; i++) {
		task_variables.push_back(solution->get_value(i));
		task_permutation.push_back(i);
	}
	for (int i = 0; i < number_of_variables_ - 1; i++) {
		for (int j = i + 1; j < number_of_variables_; j++) {
			if (task_variables[i] < task_variables[j]) {
				std::swap(task_variables[i], task_variables[j]);
				std::swap(task_permutation[i], task_permutation[j]);
			}
		}
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
void FloatSALBPII::remedy_solution(Solution* solution) {
	for (int i = 0; i < solution->size(); i++) {
		double value = solution->get_value(i);
		if (value < lower_bound_[i]) {
			solution->set_value(i, lower_bound_[i]);
		}
		else if (value > upper_bound_[i]) {
			solution->set_value(i, upper_bound_[i]);
		}
	}
}
std::string FloatSALBPII::get_name() {
	return problem_name_;
}


PermutationSALBPII::PermutationSALBPII(std::string file_path, std::string filename) : SALBProblemII(file_path, filename) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PermutationSALBPII::~PermutationSALBPII() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PermutationSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	double lower_bound = lower_bound_[0], upper_bound = upper_bound_[0];
	std::vector<int>values;
	for (int i = (int)lower_bound; i <= (int)upper_bound; i++) {
		values.push_back(i);
	}
	std::random_shuffle(values.begin(), values.end());
	for (int i = 0; i < number_of_variables_; i++) {
		Variable* variable = new Int(lower_bound_[0], upper_bound_[0]);
		variable->set_value(values[i]);
		variables[i] = variable;
	}
	values.clear();
	return variables;
}
Solution* PermutationSALBPII::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PermutationSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation.push_back((int)solution->get_value(i));
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
	int ct_start = (int)ceil(root_ct_lb), ct_end = int(solution->objectives_[0]);
	int ct_gap = ct_end - ct_start;
	while (1) {
		if (ct_start + 2 >= ct_end) {
			break;
		}
		ct = ct_end;
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation.push_back((int)solution->get_value(i));
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_end -= ct_gap;
		}
		else {
			ct_end += ct_gap;
			ct_gap = max(1, (int)((ct_end - ct_start) / 2));
			ct_start = ct;
		}
	}
	ct = ct_start;
	while (1) {
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation.push_back((int)solution->get_value(i));
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void PermutationSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation.push_back((int)solution->get_value(i));
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
std::string PermutationSALBPII::get_name() {
	return problem_name_;
}


AntSALBPII::AntSALBPII(std::string file_path, std::string filename) : SALBProblemII(file_path, filename) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void AntSALBPII::initialize_decoding() {
	degrees = root_degrees;
	rev_degrees = rev_root_degrees;
	task_station.resize(n_tasks, 0);
	for (int i = 0; i < (int)tasks_to_stations.size(); i++) {
		tasks_to_stations[i].clear();
	}
	tasks_to_stations.clear();
	task_permutation.clear();
	station_time.clear();
	objectives.clear();
}
void AntSALBPII::probability_decoding1() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double uniform_num, best_task_select_probability;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				if (assigned_task_set.size() == 0) {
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
						task_select_probability.push_back(pow(task_task_prob[assigned_task_set.back()][i], alpha) * pow(task_probability[i], beta));
					}
				}
				uniform_num = random_->rand_double(0.0, 1.0);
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	task_permutation = assigned_task_set;
	unassigned_task_set.clear();
	assigned_task_set.clear();
}
void AntSALBPII::probability_decoding2() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double uniform_num, sum_task_station_prob, best_task_select_probability;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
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
				if (degrees[i] == 0 && ((t[i] + station_time[n_stations] <= ct) || (n_stations == max_n_stations - 1))) {
					eligible_task_set.push_back(i);
				}
			}
			if (eligible_task_set.size() == 0) {
				break;
			}
			else {
				for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
					int i = eligible_task_set[task_index];
					sum_task_station_prob = 0.0;
					for (int j = 0; j <= n_stations; j++) {
						sum_task_station_prob += task_station_prob[i][j];
					}
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
				}
				uniform_num = random_->rand_double(0.0, 1.0);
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			degrees[selected_task] -= 1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	task_permutation = assigned_task_set;
	unassigned_task_set.clear();
	assigned_task_set.clear();
}
void AntSALBPII::obtain_scores() {
	int cycle_time = (int)station_time[0];
	for (int j = 1; j < max_n_stations; j++) {
		if (cycle_time < station_time[j]) {
			cycle_time = (int)station_time[j];
		}
	}
	objectives.push_back(cycle_time);
	objectives.push_back(cycle_time);
	std::cout << objectives[0] << ' ' << objectives[1] << ' ' << ' ';
}
Solution* AntSALBPII::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	first_task_prob = first_task_prob_copy;
	task_task_prob = task_task_prob_copy;
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		probability_decoding1();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_permutation[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* AntSALBPII::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
	task_station_prob = task_station_prob_copy;
	ct = (int)ceil(root_ct_lb);
	while (1) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		initialize_decoding();
		probability_decoding2();
		obtain_scores();
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = objectives[i];
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, task_station[i]);
		}
		if (new_solution->objectives_[0] <= ct) {
			return new_solution;
		}
		else {
			ct += 1;
		}
	}
}
Solution* AntSALBPII::create_solution1(Solution* g_best, std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	ct = (int)g_best->objectives_[0] - 1;
	first_task_prob = first_task_prob_copy;
	task_task_prob = task_task_prob_copy;
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	initialize_decoding();
	probability_decoding1();
	obtain_scores();
	new_solution->survive_time_ = 0;
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_permutation[i]);
	}
	return new_solution;
}
Solution* AntSALBPII::create_solution2(Solution* g_best, std::vector<std::vector<double>>task_station_prob_copy) {
	ct = (int)g_best->objectives_[0] - 1;
	task_station_prob = task_station_prob_copy;
	Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Int(0, number_of_variables_ - 1);
	}
	new_solution->variables_ = variables;
	initialize_decoding();
	probability_decoding2();
	obtain_scores();
	new_solution->survive_time_ = 0;
	for (int i = 0; i < number_of_objectives_; i++) {
		new_solution->objectives_[i] = objectives[i];
	}
	for (int i = 0; i < number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
Variable** AntSALBPII::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	double lower_bound = lower_bound_[0], upper_bound = upper_bound_[0];
	std::vector<int>values;
	for (int i = (int)lower_bound; i <= (int)upper_bound; i++) {
		values.push_back(i);
	}
	std::random_shuffle(values.begin(), values.end());
	for (int i = 0; i < number_of_variables_; i++) {
		Variable* variable = new Int(lower_bound_[0], upper_bound_[0]);
		variable->set_value(values[i]);
		variables[i] = variable;
	}
	values.clear();
	return variables;
}
Solution* AntSALBPII::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void AntSALBPII::evaluate_solution(Solution* solution) {
	ct = (int)ceil(root_ct_lb);
	while (1) {
		initialize_decoding();
		for (int i = 0; i < number_of_variables_; i++) {
			task_permutation.push_back((int)solution->get_value(i));
		}
		decoding2();
		obtain_scores();
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = objectives[i];
		}
		if (solution->objectives_[0] <= ct) {
			break;
		}
		else {
			ct += 1;
		}
	}
}
void AntSALBPII::evaluate_solution(Solution* g_best, Solution* solution) {
	ct = (int)g_best->objectives_[0] - 1;
	initialize_decoding();
	for (int i = 0; i < number_of_variables_; i++) {
		task_permutation.push_back((int)solution->get_value(i));
	}
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
std::string AntSALBPII::get_name() {
	return problem_name_;
}
