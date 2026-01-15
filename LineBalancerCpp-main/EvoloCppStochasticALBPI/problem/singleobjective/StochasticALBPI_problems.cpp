#include "StochasticALBPI_problems.h"
#include "StochasticALBPI_lower_bounding.h"

PointerStochasticALBPIBase::PointerStochasticALBPIBase() :PointerALBPIBase() {
	problem_name_ = "ALBPIBase";
}
PointerStochasticALBPIBase::~PointerStochasticALBPIBase() {
}
void PointerStochasticALBPIBase::select_search_direction() {
	std::vector<int>earliest_station(n_tasks + 1);
	std::vector<int>latest_station(n_tasks + 1);
	for (int j = 1; j <= n_tasks; ++j) {
		double f_time = t[j];
		double r_time = t[j];
		for (int i = 1; i <= n_tasks; ++i) {
			if (all_precedence_matrix[i][j]) {
				f_time += t[i];
			}
			if (all_precedence_matrix[j][i]) {
				r_time += t[i];
			}
		}
		earliest_station[j] = (int)ceil(f_time / ct); latest_station[j] = (int)ceil(r_time / ct);
	}	
	double f = 1.0, r = 1.0;
	for (int m = 1; m <= 5; ++m) {
		unsigned int f_count = 0;
		unsigned int r_count = 0;
		for (int j = 1; j <= n_tasks; ++j) {
			if (earliest_station[j] <= m) {
				++f_count;
			}
			if (latest_station[j] <= m) {
				++r_count;
			}
		}
		f *= f_count;
		r *= r_count;
	}
	reverse_direction = 0;
	if (r < f) {
		printf("running in reverse_direction %.0lf %.0lf\n", f, r);
		reverse_precedence();
	}
	else {
		printf("running forward %.0lf %.0lf\n", f, r);
	}
}
void PointerStochasticALBPIBase::reverse_precedence() {
	reverse_direction = 1 - reverse_direction;
	for (int i = 1; i <= n_tasks; i++) {
		for (int j = 1; j <= n_tasks - i + 1; j++) {
			int temp = imm_precedence_matrix[i][j];
			imm_precedence_matrix[i][j] = imm_precedence_matrix[n_tasks - j + 1][n_tasks - i + 1];
			imm_precedence_matrix[n_tasks - j + 1][n_tasks - i + 1] = temp;
		}
	}
	int i = 1;
	int j = n_tasks;
	while (i < j) {
		int temp = t[i];
		double num_temp = variance[i];
		t[i] = t[j];
		variance[i] = variance[j];
		t[j] = temp;
		variance[j] = num_temp;
		i += 1;
		j -= 1;
	}
	for (int j = 1; j <= n_tasks; ++j) {
		delete[] all_precedence_matrix[j];
	}
	delete[] all_precedence_matrix;
	close_precedence();
}
void PointerStochasticALBPIBase::compute_potentially_dominates() {
	dominates = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		dominates[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			dominates[i][j] = 0;
			if ((i != j) && (t[i] >= t[j]) && (t[i] + z_alpha * sqrt(variance[i]) >= t[j] + z_alpha * sqrt(variance[j])) && (all_precedence_matrix[i][j] == 0) && (all_precedence_matrix[j][i] == 0)) {
				int super_set = 1;
				for (int task_index = 1; task_index <= successors[j][0]; task_index++) {
					int k = successors[j][task_index];
					if (all_precedence_matrix[i][k] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (successors[i][0] == successors[j][0]) {
						super_set = 2;
					}
				}
				if (super_set >= 1) {
					if ((t[i] + z_alpha * sqrt(variance[i]) > t[j] + z_alpha * sqrt(variance[j])) || ((t[i] + z_alpha * sqrt(variance[i]) == t[j] + z_alpha * sqrt(variance[j])) && ((i < j) || (super_set == 1))))
						dominates[i][j] = 1;
				}
			}
		}
	}
	rev_dominates = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		rev_dominates[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			rev_dominates[i][j] = 0;
			if ((i != j) && (t[i] >= t[j]) && (t[i] + z_alpha * sqrt(variance[i]) >= t[j] + z_alpha * sqrt(variance[j])) && (all_precedence_matrix[i][j] == 0) && (all_precedence_matrix[j][i] == 0)) {
				int super_set = 1;
				for (int task_index = 1; task_index <= predecessors[j][0]; task_index++) {
					int k = predecessors[j][task_index];
					if (all_precedence_matrix[k][i] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if (predecessors[i][0] == predecessors[j][0]) {
						super_set = 2;
					}
				}
				if (super_set >= 1) {
					if ((t[i] + z_alpha * sqrt(variance[i]) > t[j] + z_alpha * sqrt(variance[j])) || ((t[i] + z_alpha * sqrt(variance[i]) == t[j] + z_alpha * sqrt(variance[j])) && ((i < j) || (super_set == 1))))
						rev_dominates[i][j] = 1;
				}
			}
		}
	}
}
void PointerStochasticALBPIBase::compute_lb2_values() {
	lb2_values = new double[n_tasks + 1];
	lb2_values[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] > ct / 2.0) {
			lb2_values[i] = 1;
			continue;
		}
		if ((t[i] == ct / 2.0) && (variance[i] > 0)) {
			lb2_values[i] = 1;
			continue;
		}
		if ((t[i] == ct / 2.0) && (variance[i] == 0)) {
			lb2_values[i] = 0.5;
			continue;
		}
		lb2_values[i] = 0;
	}
}
void PointerStochasticALBPIBase::compute_lb3_values() {
	lb3_values = new double[n_tasks + 1];
	lb3_values[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] > 2.0 * ct / 3.0) {
			lb3_values[i] = 1;
			continue;
		}
		if ((t[i] == 2.0 * ct / 3.0) && (variance[i] > 0)) {
			lb3_values[i] = 1;
			continue;
		}
		if ((t[i] == 2.0 * ct / 3.0) && (variance[i] == 0)) {
			lb3_values[i] = 2 / 3.0;
			continue;
		}
		if ((ct / 3.0 < t[i]) && (t[i] < 2.0 * ct / 3.0)) {
			lb3_values[i] = 0.5;
			continue;
		}
		if ((t[i] == ct / 3.0) && (variance[i] > 0)) {
			lb3_values[i] = 0.5;
			continue;
		}
		if ((t[i] == ct / 3.0) && (variance[i] == 0)) {
			lb3_values[i] = 1.0 / 3.0;
			continue;
		}
		lb3_values[i] = 0;
	}
}


PointerStochasticALBProblemI::PointerStochasticALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha) :PointerStochasticALBPIBase() {
	problem_name_ = "SimpleALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	reverse_direction = 0;
	seed = 3.1567;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;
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
		task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (max_predecessor_num < n_predecessors[i]) max_predecessor_num = n_predecessors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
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
PointerStochasticALBProblemI::~PointerStochasticALBProblemI() {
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
void PointerStochasticALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
		std::stringstream(line) >> ct;
		printf("cycle time=%d\n", ct);
		break;
	}
	t = new int[n_tasks + 1];
	t[0] = n_tasks;
	variance = new double[n_tasks + 1];
	variance[0] = n_tasks;
	for (int i = 1; i <= n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		if (variance_type == 1) {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i];
		}
		else {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i] >> variance[i];
		}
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
	input_true_low_bound();
	close_precedence();
	find_successors();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
}
void PointerStochasticALBProblemI::obtain_low_bound() {
	PointerStochasticALBPILowerBounding lower_bounding_class(this);
	short* list_of_items = new short[n_tasks + 1];
	list_of_items[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		list_of_items[i] = i;
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	int lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	int lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	std::cout << lower_bounding_class.sample_calculate_lb1(list_of_items) << ' ' << lower_bounding_class.sample_calculate_lb1_lb2_lb3(list_of_items) << ' ' <<
		lower_bounding_class.sample_calculate_lb6(list_of_items) << ' ' << lower_bounding_class.sample_dual_feasible_function_3(list_of_items) << ' ' <<
		lower_bounding_class.sample_dual_feasible_function_100(list_of_items) << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
	delete[] list_of_items;
}
void PointerStochasticALBProblemI::input_true_low_bound(void) {
}
void PointerStochasticALBProblemI::initialize_decoding() {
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
void PointerStochasticALBProblemI::decoding1() {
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
		double total_var = 0.0;
		while (n_assigned < n_tasks) {
			if (station_time[n_stations] + t[feasible_task_permutation[n_assigned + 1]] + z_alpha * sqrt(total_var + variance[feasible_task_permutation[n_assigned + 1]]) <= ct) {
				selected_task = feasible_task_permutation[n_assigned + 1];
				station_time[n_stations] += t[selected_task];
				total_var += variance[selected_task];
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
void PointerStochasticALBProblemI::decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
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
void PointerStochasticALBProblemI::decoding3() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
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
			total_var += variance[selected_task];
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
void PointerStochasticALBProblemI::random_decoding1() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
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
void PointerStochasticALBProblemI::random_decoding2() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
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
void PointerStochasticALBProblemI::heuristic_decoding() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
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
			total_var += variance[selected_task];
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
void PointerStochasticALBProblemI::ranked_positional_weight_heuristic_decoding() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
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
			total_var += variance[selected_task];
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
void PointerStochasticALBProblemI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
}
Solution* PointerStochasticALBProblemI::create_evaluate_random_solution() {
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
	return new_solution;
}
Solution* PointerStochasticALBProblemI::create_evaluate_heuristic_solution() {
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
	return new_solution;
}
Solution* PointerStochasticALBProblemI::create_evaluate_ranked_positional_weight_heuristic_solution() {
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
	return new_solution;
}
Solution* PointerStochasticALBProblemI::create_evaluate_random_integer_solution() {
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
	return new_solution;
}
Solution* PointerStochasticALBProblemI::create_evaluate_heuristic_integer_solution() {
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
	return new_solution;
}
Solution* PointerStochasticALBProblemI::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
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
	return new_solution;
}
std::string PointerStochasticALBProblemI::get_name() {
	return problem_name_;
}


PointerFloatStochasticALBPI::PointerFloatStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
PointerFloatStochasticALBPI::~PointerFloatStochasticALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerFloatStochasticALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* PointerFloatStochasticALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerFloatStochasticALBPI::evaluate_solution(Solution* solution) {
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
	delete task_variables;
}
void PointerFloatStochasticALBPI::remedy_solution(Solution* solution) {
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
std::string PointerFloatStochasticALBPI::get_name() {
	return problem_name_;
}


PointerPermutationStochasticALBPI::PointerPermutationStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PointerPermutationStochasticALBPI::~PointerPermutationStochasticALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerPermutationStochasticALBPI::create_variables() {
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
Solution* PointerPermutationStochasticALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerPermutationStochasticALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerPermutationStochasticALBPI::get_name() {
	return problem_name_;
}


PointerAntStochasticALBPI::PointerAntStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void PointerAntStochasticALBPI::initialize_decoding() {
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
void PointerAntStochasticALBPI::probability_decoding1() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if (degrees[i] == 0 && station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct) {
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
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
void PointerAntStochasticALBPI::probability_decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	double uniform_num, sum_task_station_prob, best_task_select_probability;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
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
					sum_task_station_prob = 0.0;
					for (int j = 1; j <= n_stations; j++) {
						sum_task_station_prob += task_station_prob[i][j];
					}
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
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
void PointerAntStochasticALBPI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
	std::cout << objectives[0] << ' ' << objectives[1] << ' ' << ' ';
}
Solution* PointerAntStochasticALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* PointerAntStochasticALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** PointerAntStochasticALBPI::create_variables() {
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
Solution* PointerAntStochasticALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerAntStochasticALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerAntStochasticALBPI::get_name() {
	return problem_name_;
}


PointerStochasticUALBProblemI::PointerStochasticUALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha) :PointerStochasticALBPIBase() {
	problem_name_ = "StochasticUALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	reverse_direction = 0;
	seed = 3.1567;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;
	__read_instance_from_file(file_path, filename);
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;

	degrees = new short[n_tasks + 1];
	rev_degrees = new short[n_tasks + 1];
	task_permutation = new short[n_tasks + 1];
	feasible_task_permutation = new short[n_tasks + 1];
	real_task_permutation = new short[n_tasks + 1];
	task_side = new char[n_tasks + 1];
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
		task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_successors[i] / (max_successor_num * 1.0);
	}
	for (int i = 1; i <= n_tasks; i++) {
		if (max_predecessor_num < n_predecessors[i]) max_predecessor_num = n_predecessors[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		rev_task_probability[i] = (t[i] + z_alpha * sqrt(variance[i])) / (ct * 1.0) + n_predecessors[i] / (max_predecessor_num * 1.0);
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
PointerStochasticUALBProblemI::~PointerStochasticUALBProblemI() {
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
	delete[] real_task_permutation;
	delete[] task_side;
	delete[] task_station;
	delete[] station_time;
	delete[] objectives;
	delete[] task_probability;
	delete[] rev_task_probability;
	delete[] normalized_task_probability;
	delete[] rev_normalized_task_probability;
}
void PointerStochasticUALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
		std::stringstream(line) >> ct;
		printf("cycle time=%d\n", ct);
		break;
	}
	t = new int[n_tasks + 1];
	t[0] = n_tasks;
	variance = new double[n_tasks + 1];
	variance[0] = n_tasks;
	for (int i = 1; i <= n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		if (variance_type == 1) {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i];
		}
		else {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i] >> variance[i];
		}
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
	input_true_low_bound();
	close_precedence();
	find_successors();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
}
void PointerStochasticUALBProblemI::obtain_low_bound() {
	PointerStochasticALBPILowerBounding lower_bounding_class(this);
	short* list_of_items = new short[n_tasks + 1];
	list_of_items[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		list_of_items[i] = i;
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	int lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	int lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
	delete[] list_of_items;
}
void PointerStochasticUALBProblemI::input_true_low_bound(void) {
}
void PointerStochasticUALBProblemI::initialize_decoding() {
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = root_degrees[i];
		rev_degrees[i] = rev_root_degrees[i];
		task_station[i] = 0;
		station_time[i] = 0;
		real_task_permutation[i] = -1;
		task_side[i] = -1;
	}
	for (int j = 1; j <= n_tasks; j++) {
		for (int i = 1; i <= n_tasks; i++) {
			tasks_to_stations[j][i] = 0;
		}
	}
}
void PointerStochasticUALBProblemI::decoding1() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	while (n_assigned < n_tasks) {
		for (int task_index = 1; task_index <= n_tasks; task_index++) {
			int i = task_permutation[task_index];
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
				selected_task = i;
				break;
			}
		}
		feasible_task_permutation[++n_assigned] = selected_task;
		if (degrees[selected_task] == 0) {
			task_side[selected_task] = 1;
		}
		else {
			task_side[selected_task] = 2;
		}
		if (task_side[selected_task] == 1) {
			for (int i = 1; i <= n_tasks; i++) {
				if (real_task_permutation[i] == -1) {
					real_task_permutation[i] = selected_task;
					break;
				}
			}
		}
		else {
			for (int i = n_tasks; i >= 1; i--) {
				if (real_task_permutation[i] == -1) {
					real_task_permutation[i] = selected_task;
					break;
				}
			}
		}
		if (task_side[selected_task] == 1) {
			degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
		}
		else {
			rev_degrees[selected_task] -= 1;
			for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
				int j = predecessors[selected_task][task_index];
				rev_degrees[j] -= 1;
			}
		}
	}
	n_assigned = 0;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (n_assigned < n_tasks) {
			if (station_time[n_stations] + t[feasible_task_permutation[n_assigned + 1]] + z_alpha * sqrt(total_var + variance[feasible_task_permutation[n_assigned + 1]]) <= ct) {
				selected_task = feasible_task_permutation[n_assigned + 1];
				station_time[n_stations] += t[selected_task];
				total_var += variance[selected_task];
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
void PointerStochasticUALBProblemI::decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::decoding3() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
					eligible_task_set.push_back(i);
				}
			}
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] == ct)) {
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
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::random_decoding1() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
					selected_task = i;
					break;
				}
			}
			if (selected_task == -1) {
				break;
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::random_decoding2() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::heuristic_decoding() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::ranked_positional_weight_heuristic_decoding() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
			elite_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerStochasticUALBProblemI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
}
Solution* PointerStochasticUALBProblemI::create_evaluate_random_solution() {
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
	return new_solution;
}
Solution* PointerStochasticUALBProblemI::create_evaluate_heuristic_solution() {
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
	return new_solution;
}
Solution* PointerStochasticUALBProblemI::create_evaluate_ranked_positional_weight_heuristic_solution() {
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
	return new_solution;
}
Solution* PointerStochasticUALBProblemI::create_evaluate_random_integer_solution() {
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
	return new_solution;
}
Solution* PointerStochasticUALBProblemI::create_evaluate_heuristic_integer_solution() {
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
	return new_solution;
}
Solution* PointerStochasticUALBProblemI::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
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
	return new_solution;
}
std::string PointerStochasticUALBProblemI::get_name() {
	return problem_name_;
}


PointerFloatStochasticUALBPI::PointerFloatStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
PointerFloatStochasticUALBPI::~PointerFloatStochasticUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerFloatStochasticUALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* PointerFloatStochasticUALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerFloatStochasticUALBPI::evaluate_solution(Solution* solution) {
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
	delete task_variables;
}
void PointerFloatStochasticUALBPI::remedy_solution(Solution* solution) {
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
std::string PointerFloatStochasticUALBPI::get_name() {
	return problem_name_;
}


PointerPermutationStochasticUALBPI::PointerPermutationStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PointerPermutationStochasticUALBPI::~PointerPermutationStochasticUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerPermutationStochasticUALBPI::create_variables() {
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
Solution* PointerPermutationStochasticUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerPermutationStochasticUALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerPermutationStochasticUALBPI::get_name() {
	return problem_name_;
}


PointerAntStochasticUALBPI::PointerAntStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : PointerStochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void PointerAntStochasticUALBPI::initialize_decoding() {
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
void PointerAntStochasticUALBPI::probability_decoding1() {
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
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
						if (degrees[i] == 0) {
							task_select_probability.push_back(pow(first_task_prob[i], alpha) * pow(task_probability[i], beta));
						}
						else {
							task_select_probability.push_back(pow(first_task_prob[i], alpha) * pow(rev_task_probability[i], beta));
						}
					}
				}
				else {
					for (int task_index = 0; task_index < (int)eligible_task_set.size(); task_index++) {
						int i = eligible_task_set[task_index];
						task_select_set.push_back(i);
						if (degrees[i] == 0) {
							task_select_probability.push_back(pow(task_task_prob[feasible_task_permutation[n_assigned]][i], alpha) * pow(task_probability[i], beta));
						}
						else {
							task_select_probability.push_back(pow(task_task_prob[feasible_task_permutation[n_assigned]][i], alpha) * pow(rev_task_probability[i], beta));
						}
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerAntStochasticUALBPI::probability_decoding2() {
	uint64_t sub_hash_value = 0;
	int n_assigned = 0, selected_task = -1, depth = 0;
	double uniform_num, sum_task_station_prob, best_task_select_probability;
	for (int i = 1; i <= n_tasks; i++) {
		task_permutation[i] = i;
	}
	std::vector<short>eligible_task_set;
	n_stations = 0;
	while (n_assigned < n_tasks) {
		n_stations += 1;
		depth = 0;
		double total_var = 0.0;
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
					if (degrees[i] == 0) {
						task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
					}
					else {
						task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(rev_normalized_task_probability[i], beta));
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			feasible_task_permutation[++n_assigned] = selected_task;
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 1; i <= n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks; i >= 1; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= successors[selected_task][0]; task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 1; task_index <= predecessors[selected_task][0]; task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations[n_stations][0] = depth;
	}
}
void PointerAntStochasticUALBPI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
	std::cout << objectives[0] << ' ' << objectives[1] << ' ' << ' ';
}
Solution* PointerAntStochasticUALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* PointerAntStochasticUALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** PointerAntStochasticUALBPI::create_variables() {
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
Solution* PointerAntStochasticUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerAntStochasticUALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerAntStochasticUALBPI::get_name() {
	return problem_name_;
}


StochasticALBPIBase::StochasticALBPIBase() :ALBPIBase() {
	problem_name_ = "StochasticALBPIBase";
}
StochasticALBPIBase::~StochasticALBPIBase() {
}
void StochasticALBPIBase::select_search_direction() {
	std::vector<int>earliest_station(n_tasks);
	std::vector<int>latest_station(n_tasks);
	for (int j = 0; j < n_tasks; ++j) {
		double f_time = t[j];
		double r_time = t[j];
		for (int i = 0; i < n_tasks; ++i) {
			if (all_precedence_matrix[i][j]) f_time += t[i]; // If task i precedes task j
			if (all_precedence_matrix[j][i]) r_time += t[i]; // If task j precedes task i
		}
		earliest_station[j] = (int)ceil(f_time / ct) - 1; latest_station[j] = (int)ceil(r_time / ct) - 1;
	}
	double f = 1.0, r = 1.0;
	for (int m = 0; m < 5; ++m) {
		unsigned int f_count = 0;
		unsigned int r_count = 0;
		for (int j = 0; j < n_tasks; ++j) {
			if (earliest_station[j] <= m) {
				++f_count;
			}
			if (latest_station[j] <= m) {
				++r_count;
			}
		}
		f *= f_count; r *= r_count;
	}
	reverse_direction = 0;
	if (r < f) {		
		printf("running in reverse_direction %.0lf %.0lf\n", f, r);
		reverse_precedence();
	}
	else {		
		printf("running forward %.0lf %.0lf\n", f, r);
	}
}
void StochasticALBPIBase::reverse_precedence() {
	reverse_direction = 1 - reverse_direction;
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks - i; j++) {
			int temp_task = imm_precedence_matrix[i][j];
			imm_precedence_matrix[i][j] = imm_precedence_matrix[n_tasks - 1 - j][n_tasks - 1 - i];
			imm_precedence_matrix[n_tasks - 1 - j][n_tasks - 1 - i] = temp_task;
		}
	}
	int i = 0;
	int j = n_tasks - 1;
	while (i < j) {
		std::swap(t[i], t[j]);
		std::swap(variance[i], variance[j]);
		i += 1;
		j -= 1;
	}
	for (int j = 0; j < n_tasks; ++j) {
		all_precedence_matrix[j].clear();
	}
	all_precedence_matrix.clear();
	close_precedence();
}
void StochasticALBPIBase::compute_lb2_values() {
	lb2_values.resize(n_tasks, 0.0);
	for (int i = 0; i < n_tasks; i++) {
		if (t[i] > ct / 2.0) {
			lb2_values[i] = 1;
			continue;
		}
		if ((t[i] == ct / 2.0) && (variance[i] > 0)) {
			lb2_values[i] = 1;
			continue;
		}
		if ((t[i] == ct / 2.0) && (variance[i] == 0)) {
			lb2_values[i] = 0.5;
			continue;
		}
	}
}
void StochasticALBPIBase::compute_lb3_values() {
	lb3_values.resize(n_tasks, 0.0);
	for (int i = 0; i < n_tasks; i++) {
		if (t[i] > 2.0 * ct / 3.0) {
			lb3_values[i] = 1;
			continue;
		}
		if ((t[i] == 2.0 * ct / 3.0) && (variance[i] > 0)) {
			lb3_values[i] = 1;
			continue;
		}
		if ((t[i] == 2.0 * ct / 3.0) && (variance[i] == 0)) {
			lb3_values[i] = 2 / 3.0;
			continue;
		}
		if ((ct / 3.0 < t[i]) && (t[i] < 2.0 * ct / 3.0)) {
			lb3_values[i] = 0.5;
			continue;
		}
		if ((t[i] == ct / 3.0) && (variance[i] > 0)) {
			lb3_values[i] = 0.5;
			continue;
		}
		if ((t[i] == ct / 3.0) && (variance[i] == 0)) {
			lb3_values[i] = 1.0 / 3.0;
			continue;
		}
	}
}
void StochasticALBPIBase::obtain_low_bound(void) {
	double t_sum = 0, lb2 = 0, lb3 = 0, total_var = 0.0;
	for (int i = 0; i < n_tasks; i++) {
		t_sum += t[i];
		total_var += variance[i];
		lb2 += lb2_values[i];
		lb3 += lb3_values[i];
	}
	root_ns_lb = (int)ceil((t_sum + z_alpha * sqrt(total_var)) / (double)ct - pow(10, -8));
	lb2 = (int)ceil(lb2 - pow(10, -8));
	lb3 = (int)ceil(lb3 - pow(10, -8));
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
};


StochasticALBProblemI::StochasticALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha) :StochasticALBPIBase() {
	problem_name_ = "StochasticALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	seed = 3.1567;
	search_direction = 1;
	reverse_direction = 0;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;
	__read_instance_from_file(file_path, filename);

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
StochasticALBProblemI::~StochasticALBProblemI() {
	delete roulette_wheel_selection_;
}
double StochasticALBProblemI::ggubfs() {
	double product = 16807.0 * seed;
	int div = int(product / 2147483647.0);
	seed = product - (div * 2147483647.0);
	return (seed / 2147483648.0);
}
int StochasticALBProblemI::randomize(int n) {
	int truncate = int(n * ggubfs()) + 1;
	return truncate;
}
void StochasticALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
		std::stringstream(line) >> ct;
		printf("cycle time=%d\n", ct);
		break;
	}
	t.resize(n_tasks);
	variance.resize(n_tasks, 0.0);
	for (int i = 0; i < n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		if (variance_type == 1) {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i];
		}
		else {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i] >> variance[i];
		}
	}
	imm_precedence_matrix.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		imm_precedence_matrix[i].resize(n_tasks, 0);
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream sline(line);
		int i, j;
		sline >> i;		sline.ignore();		sline >> j;
		if ((i == j) || (i < 1) || (i > n_tasks) || (j < 1) || (j > n_tasks)) {
			fprintf(stderr, "Error reading predecessors.\n");
		}
		imm_precedence_matrix[i - 1][j - 1] = 1;
	}
	seed = 3.1567;
	for (int i = 0; i < n_tasks; i++) {
		hash_values.push_back(randomize(Hash_Size) - 1);
	}
	//input_true_low_bound();
	close_precedence();
	/*if (search_direction == 1) {
		select_search_direction();
	}*/
	find_successors();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();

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
void StochasticALBProblemI::input_true_low_bound(void) {
}
void StochasticALBProblemI::initialize_decoding() {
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
void StochasticALBProblemI::decoding1() {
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
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			if (station_time[n_stations] + t[unassigned_task_set[0]] + z_alpha * sqrt(total_var + variance[unassigned_task_set[0]]) <= ct) {
				selected_task = unassigned_task_set[0];
				station_time[n_stations] += t[selected_task];
				total_var += variance[selected_task];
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
void StochasticALBProblemI::decoding2() {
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
void StochasticALBProblemI::decoding3() {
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
			else if (elite_task_set.size() == 0) {
				selected_task = eligible_task_set[0];
			}
			else {
				selected_task = elite_task_set[0];
			}

			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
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
	eligible_task_set.clear();
	elite_task_set.clear();
}
void StochasticALBProblemI::random_decoding1() {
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
void StochasticALBProblemI::random_decoding2() {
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
	eligible_task_set.clear();
}
void StochasticALBProblemI::heuristic_decoding() {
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
	eligible_task_set.clear();
}
void StochasticALBProblemI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* StochasticALBProblemI::create_evaluate_random_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticALBProblemI::create_evaluate_heuristic_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticALBProblemI::create_evaluate_random_integer_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticALBProblemI::create_evaluate_heuristic_integer_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
std::string StochasticALBProblemI::get_name() {
	return problem_name_;
}


FloatStochasticALBPI::FloatStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "FloatStochasticALBPI";
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
FloatStochasticALBPI::~FloatStochasticALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** FloatStochasticALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatStochasticALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatStochasticALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
void FloatStochasticALBPI::remedy_solution(Solution* solution) {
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
std::string FloatStochasticALBPI::get_name() {
	return problem_name_;
}


PermutationStochasticALBPI::PermutationStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "PermutationStochasticALBPI";
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PermutationStochasticALBPI::~PermutationStochasticALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PermutationStochasticALBPI::create_variables() {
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
Solution* PermutationStochasticALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PermutationStochasticALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
std::string PermutationStochasticALBPI::get_name() {
	return problem_name_;
}


AntStochasticALBPI::AntStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "AntStochasticALBPI";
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
void AntStochasticALBPI::initialize_decoding() {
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
void AntStochasticALBPI::probability_decoding1() {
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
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
	eligible_task_set.clear();
}
void AntStochasticALBPI::probability_decoding2() {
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
					sum_task_station_prob = 0.0;
					for (int j = 0; j <= n_stations; j++) {
						sum_task_station_prob += task_station_prob[i][j];
					}
					task_select_set.push_back(i);
					task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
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
	eligible_task_set.clear();
}
void AntStochasticALBPI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* AntStochasticALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
Solution* AntStochasticALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
Variable** AntStochasticALBPI::create_variables() {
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
Solution* AntStochasticALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void AntStochasticALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
std::string AntStochasticALBPI::get_name() {
	return problem_name_;
}


StochasticUALBProblemI::StochasticUALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha) :StochasticALBPIBase() {
	problem_name_ = "StochasticALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	seed = 3.1567;
	search_direction = 1;
	reverse_direction = 0;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	this->variance_type = variance_type;
	this->z_alpha = z_alpha;
	__read_instance_from_file(file_path, filename);

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
	real_task_permutation.resize(n_tasks, -1);
	task_side.resize(n_tasks, -1);
}
StochasticUALBProblemI::~StochasticUALBProblemI() {
	delete roulette_wheel_selection_;
}
double StochasticUALBProblemI::ggubfs() {
	double product = 16807.0 * seed;
	int div = int(product / 2147483647.0);
	seed = product - (div * 2147483647.0);
	return (seed / 2147483648.0);
}
int StochasticUALBProblemI::randomize(int n) {
	int truncate = int(n * ggubfs()) + 1;
	return truncate;
}
void StochasticUALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
		std::stringstream(line) >> ct;
		printf("cycle time=%d\n", ct);
		break;
	}
	t.resize(n_tasks);
	variance.resize(n_tasks, 0.0);
	for (int i = 0; i < n_tasks; ++i) {
		getline(input, line);
		if (line.length() == 0 || line[0] == '<' || line == "") { --i; continue; };
		if (variance_type == 1) {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i];
		}
		else {
			std::stringstream(line) >> t[i] >> t[i] >> variance[i] >> variance[i];
		}
	}
	imm_precedence_matrix.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		imm_precedence_matrix[i].resize(n_tasks, 0);
	}
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream sline(line);
		int i, j;
		sline >> i;		sline.ignore();		sline >> j;
		if ((i == j) || (i < 1) || (i > n_tasks) || (j < 1) || (j > n_tasks)) {
			fprintf(stderr, "Error reading predecessors.\n");
		}
		imm_precedence_matrix[i - 1][j - 1] = 1;
	}
	seed = 3.1567;
	for (int i = 0; i < n_tasks; i++) {
		hash_values.push_back(randomize(Hash_Size) - 1);
	}
	//input_true_low_bound();
	close_precedence();
	/*if (search_direction == 1) {
		select_search_direction();
	}*/
	find_successors();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();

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
void StochasticUALBProblemI::input_true_low_bound(void) {
}
void StochasticUALBProblemI::initialize_decoding() {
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
	for (int i = 0; i < n_tasks; i++) {
		real_task_permutation[i] = -1;
		task_side[i] = -1;
	}
}
void StochasticUALBProblemI::decoding1() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	feasible_task_permutation.clear();
	while ((int)unassigned_task_set.size() > 0) {
		for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
			int i = unassigned_task_set[task_index];
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0))) {
				selected_task = i;	break;
			}
		}
		unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
		feasible_task_permutation.push_back(selected_task);
		if (degrees[selected_task] == 0) {
			task_side[selected_task] = 1;
		}
		else {
			task_side[selected_task] = 2;
		}
		if (task_side[selected_task] == 1) {
			for (int i = 0; i < n_tasks; i++) {
				if (real_task_permutation[i] == -1) {
					real_task_permutation[i] = selected_task;
					break;
				}
			}
		}
		else {
			for (int i = n_tasks - 1; i >= 0; i--) {
				if (real_task_permutation[i] == -1) {
					real_task_permutation[i] = selected_task;
					break;
				}
			}
		}
		if (task_side[selected_task] == 1) {
			degrees[selected_task] -= 1;
			for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
				int j = successors[selected_task][task_index];
				degrees[j] -= 1;
			}
		}
		else {
			rev_degrees[selected_task] -= 1;
			for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
				int j = predecessors[selected_task][task_index];
				rev_degrees[j] -= 1;
			}
		}
	}
	unassigned_task_set = feasible_task_permutation;
	std::vector<short>assigned_task_set;
	std::vector<short>assigned_tasks;
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			if (station_time[n_stations] + t[unassigned_task_set[0]] + z_alpha * sqrt(total_var + variance[unassigned_task_set[0]]) <= ct) {
				selected_task = unassigned_task_set[0];
				station_time[n_stations] += t[selected_task];
				total_var += variance[selected_task];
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
void StochasticUALBProblemI::decoding2() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>assigned_tasks;
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
}
void StochasticUALBProblemI::decoding3() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>elite_task_set;
	std::vector<short>assigned_tasks;
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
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
}
void StochasticUALBProblemI::random_decoding1() {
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
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
}
void StochasticUALBProblemI::random_decoding2() {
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
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
}
void StochasticUALBProblemI::heuristic_decoding() {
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
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>assigned_tasks;
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
}
void StochasticUALBProblemI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* StochasticUALBProblemI::create_evaluate_random_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticUALBProblemI::create_evaluate_heuristic_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticUALBProblemI::create_evaluate_random_integer_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
Solution* StochasticUALBProblemI::create_evaluate_heuristic_integer_solution() {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
	return new_solution;
}
std::string StochasticUALBProblemI::get_name() {
	return problem_name_;
}


FloatStochasticUALBPI::FloatStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "FloatStochasticUALBPI";
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
FloatStochasticUALBPI::~FloatStochasticUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** FloatStochasticUALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatStochasticUALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatStochasticUALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
void FloatStochasticUALBPI::remedy_solution(Solution* solution) {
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
std::string FloatStochasticUALBPI::get_name() {
	return problem_name_;
}


PermutationStochasticUALBPI::PermutationStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "PermutationStochasticUALBPI";
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PermutationStochasticUALBPI::~PermutationStochasticUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PermutationStochasticUALBPI::create_variables() {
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
Solution* PermutationStochasticUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PermutationStochasticUALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
std::string PermutationStochasticUALBPI::get_name() {
	return problem_name_;
}


AntStochasticUALBPI::AntStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha) : StochasticUALBProblemI(file_path, filename, variance_type, z_alpha) {
	problem_name_ = "AntStochasticUALBPI";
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
void AntStochasticUALBPI::initialize_decoding() {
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
void AntStochasticUALBPI::probability_decoding1() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double uniform_num, best_task_select_probability;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>assigned_tasks;
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
						if (degrees[i] == 0) {
							task_select_probability.push_back(pow(task_task_prob[assigned_task_set.back()][i], alpha) * pow(task_probability[i], beta));
						}
						else {
							task_select_probability.push_back(pow(task_task_prob[assigned_task_set.back()][i], alpha) * pow(rev_task_probability[i], beta));
						}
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	task_permutation = assigned_task_set;
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
}
void AntStochasticUALBPI::probability_decoding2() {
	uint64_t sub_hash_value = 0;
	int selected_task = -1;
	double uniform_num, sum_task_station_prob, best_task_select_probability;
	task_permutation.clear();
	for (int i = 0; i < n_tasks; i++) {
		task_permutation.push_back(i);
	}
	std::vector<short>unassigned_task_set(task_permutation);
	std::vector<short>assigned_task_set;
	std::vector<short>eligible_task_set;
	std::vector<short>assigned_tasks;
	feasible_task_permutation.clear();
	n_stations = -1;
	while ((int)unassigned_task_set.size() > 0) {
		station_time.push_back(0);
		n_stations += 1;
		double total_var = 0.0;
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] + z_alpha * sqrt(total_var + variance[i]) <= ct)) {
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
					if (degrees[i] == 0) {
						task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(normalized_task_probability[i], beta));
					}
					else {
						task_select_probability.push_back(pow(sum_task_station_prob, alpha) * pow(rev_normalized_task_probability[i], beta));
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
					for (int i = 0; i < (int)task_select_probability.size(); i++) {
						task_select_probability[i] = 1.0;
					}
					selected_task = roulette_wheel_selection_->return_element_from_probabilities(task_select_probability, task_select_set);
				}
				task_select_set.clear();
				task_select_probability.clear();
			}
			station_time[n_stations] += t[selected_task];
			total_var += variance[selected_task];
			unassigned_task_set.erase(find(unassigned_task_set.begin(), unassigned_task_set.end(), selected_task));
			assigned_task_set.push_back(selected_task);
			feasible_task_permutation.push_back(selected_task);
			if (degrees[selected_task] == 0) {
				task_side[selected_task] = 1;
			}
			else {
				task_side[selected_task] = 2;
			}
			if (task_side[selected_task] == 1) {
				for (int i = 0; i < n_tasks; i++) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			else {
				for (int i = n_tasks - 1; i >= 0; i--) {
					if (real_task_permutation[i] == -1) {
						real_task_permutation[i] = selected_task;
						break;
					}
				}
			}
			sub_hash_value += hash_values[selected_task];
			if (sub_hash_value > Hash_Size) {
				sub_hash_value = sub_hash_value % Hash_Size;
			}
			task_station[selected_task] = n_stations;
			assigned_tasks.push_back(selected_task);
			if (task_side[selected_task] == 1) {
				degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)successors[selected_task].size(); task_index++) {
					int j = successors[selected_task][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[selected_task] -= 1;
				for (int task_index = 0; task_index < (int)predecessors[selected_task].size(); task_index++) {
					int j = predecessors[selected_task][task_index];
					rev_degrees[j] -= 1;
				}
			}
			eligible_task_set.clear();
		}
		tasks_to_stations.push_back(assigned_tasks);
		assigned_tasks.clear();
	}
	task_permutation = assigned_task_set;
	unassigned_task_set.clear();
	assigned_task_set.clear();
	eligible_task_set.clear();
}
void AntStochasticUALBPI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* AntStochasticUALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
Solution* AntStochasticUALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		Solution* new_solution = new IntegerSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
		Variable** variables = new Variable * [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			variables[i] = new Int(0, number_of_variables_ - 1);
		}
		new_solution->variables_ = variables;
		new_solution->survive_time_ = 0;
		for (int i = 0; i < number_of_objectives_; i++) {
			new_solution->objectives_[i] = 10000;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			new_solution->set_value(i, i);
		}
		return new_solution;
	}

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
Variable** AntStochasticUALBPI::create_variables() {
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
Solution* AntStochasticUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void AntStochasticUALBPI::evaluate_solution(Solution* solution) {
	bool exit_solution = true;
	for (int i = 0; i < number_of_variables_; i++) {
		if (t[i] + z_alpha * sqrt(variance[i]) > ct) {
			exit_solution = false;
		}
	}
	if (!exit_solution) {
		for (int i = 0; i < number_of_objectives_; i++) {
			solution->objectives_[i] = 10000;
		}
	}
	else {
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
}
std::string AntStochasticUALBPI::get_name() {
	return problem_name_;
}