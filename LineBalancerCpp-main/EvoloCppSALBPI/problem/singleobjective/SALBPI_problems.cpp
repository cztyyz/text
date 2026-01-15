#include "InputOutput.h"
#include "SALBPI_problems.h"
#include "SALBPI_lower_bounding.h"


PointerALBPIBase::PointerALBPIBase() :Problem() {
	problem_name_ = "PointerALBPIBase";
}
PointerALBPIBase::~PointerALBPIBase() {
}
double PointerALBPIBase::ggubfs() {
	double product = 16807.0 * seed;
	int div = int(product / 2147483647.0);
	seed = product - (div * 2147483647.0);
	return (seed / 2147483648.0);
}
int PointerALBPIBase::randomize(int n) {
	int truncate = int(n * ggubfs()) + 1;
	return truncate;
}
void PointerALBPIBase::close_precedence() {
	all_precedence_matrix = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		all_precedence_matrix[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			all_precedence_matrix[i][j] = imm_precedence_matrix[i][j];
		}
	}
	int new_precedence = 0;
	while (1) {
		new_precedence = 0;
		for (int i = 1; i <= n_tasks; i++) {
			for (int j = 1; j <= n_tasks; j++) {
				for (int k = 1; k <= n_tasks; k++) {
					if ((all_precedence_matrix[i][j] == 1) && (all_precedence_matrix[j][k] == 1) && (all_precedence_matrix[i][k] < 1)) {
						all_precedence_matrix[i][k] = 1;
						new_precedence = 1;
					}
				}
			}
		}
		if (!new_precedence) {
			break;
		}
	}
}
void PointerALBPIBase::select_search_direction() {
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
void PointerALBPIBase::reverse_precedence() {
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
		t[i] = t[j];
		t[j] = temp;
		i += 1;
		j -= 1;
	}
	for (int j = 1; j <= n_tasks; ++j) {
		delete[] all_precedence_matrix[j];
	}
	delete[] all_precedence_matrix;
	close_precedence();
}
void PointerALBPIBase::find_successors() {
	short k1, k2, * n_predecessors, * n_successors;
	n_successors = new short[n_tasks + 1];
	n_predecessors = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		n_predecessors[i] = 0;
		n_successors[i] = 0;
	}
	for (int i = 1; i <= n_tasks; i++) {
		for (int j = 1; j <= n_tasks; j++) {
			if (imm_precedence_matrix[j][i] == 1) n_predecessors[i] += 1;
			if (imm_precedence_matrix[i][j] == 1) n_successors[i] += 1;
		}
	}
	predecessors = new short* [n_tasks + 1];
	successors = new short* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		predecessors[i] = new short[n_predecessors[i] + 1];
		successors[i] = new short[n_successors[i] + 1];
		k1 = 0;	k2 = 0;
		for (int j = 1; j <= n_tasks; j++) {
			if (imm_precedence_matrix[j][i] == 1)predecessors[i][++k1] = j;
			if (imm_precedence_matrix[i][j] == 1)successors[i][++k2] = j;
		}
		predecessors[i][0] = k1;
		successors[i][0] = k2;
	}
	delete[] n_predecessors;
	delete[] n_successors;

	root_degrees = new short[n_tasks + 1];
	rev_root_degrees = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		int count = 0;
		for (int j = 1; j <= n_tasks; j++) {
			if (imm_precedence_matrix[j][i] == 1) count += 1;
		}
		root_degrees[i] = count;
	}
	for (int i = 1; i <= n_tasks; i++) {
		int count = 0;
		for (int j = 1; j <= n_tasks; j++) {
			if (imm_precedence_matrix[i][j] == 1) {
				count += 1;
			}
		}
		rev_root_degrees[i] = count;
	}
}
void PointerALBPIBase::compute_potentially_dominates() {
	dominates = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		dominates[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			dominates[i][j] = 0;
			if ((i != j) && (t[i] >= t[j]) && (all_precedence_matrix[i][j] == 0) && (all_precedence_matrix[j][i] == 0)) {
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
					if ((t[i] > t[j]) || ((t[i] == t[j]) && ((i < j) || (super_set == 1)))) {
						dominates[i][j] = 1;
					}
				}
			}
		}
	}
	rev_dominates = new char* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		rev_dominates[i] = new char[n_tasks + 1];
		for (int j = 1; j <= n_tasks; j++) {
			rev_dominates[i][j] = 0;
			if ((i != j) && (t[i] >= t[j]) && (all_precedence_matrix[i][j] == 0) && (all_precedence_matrix[j][i] == 0)) {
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
					if ((t[i] > t[j]) || ((t[i] == t[j]) && ((i > j) || (super_set == 1)))) {
						rev_dominates[i][j] = 1;
					}
				}
			}
		}
	}
}
void PointerALBPIBase::compute_lb2_values() {
	lb2_values = new double[n_tasks + 1];
	lb2_values[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] > ct / 2.0) {
			lb2_values[i] = 1;
			continue;
		}
		if (t[i] == ct / 2.0) { lb2_values[i] = 0.5; continue; }
		lb2_values[i] = 0;
	}
}
void PointerALBPIBase::compute_lb3_values() {
	lb3_values = new double[n_tasks + 1];
	lb3_values[0] = n_tasks;
	for (int i = 1; i <= n_tasks; i++) {
		if (t[i] > 2.0 * ct / 3.0) { lb3_values[i] = 1; continue; }
		if ((ct / 3.0 < t[i]) && (t[i] < 2.0 * ct / 3.0)) { lb3_values[i] = 0.5; continue; }
		if (t[i] == 2.0 * ct / 3.0) { lb3_values[i] = 2 / 3.0; continue; }
		if (t[i] == ct / 3.0) { lb3_values[i] = 1 / 3.0; continue; }
		lb3_values[i] = 0;
	}
}
void PointerALBPIBase::compute_positional_weights() {
	n_predecessors = new short[n_tasks + 1];
	n_successors = new short[n_tasks + 1];
	positional_weight = new int[n_tasks + 1];
	rev_positional_weight = new int[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		n_predecessors[i] = 0;
		n_successors[i] = 0;
		positional_weight[i] = t[i];
		rev_positional_weight[i] = t[i];
	}
	for (int i = 1; i <= n_tasks; i++) {
		int count = 0;
		int t_sum = 0;
		for (int j = 1; j <= n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				t_sum += t[j];
			}
		}
		n_successors[i] = count;
		positional_weight[i] += t_sum;
	}
	for (int j = n_tasks; j >= 1; j--) {
		int count = 0;
		int t_sum = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				t_sum += t[i];
			}
		}
		n_predecessors[j] = count;
		rev_positional_weight[j] += t_sum;
	}
}
void PointerALBPIBase::compute_descending_order() {
	descending_order = new int[n_tasks + 1];
	sorted_task_times = new int[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		descending_order[i] = i;
		sorted_task_times[i] = t[i];
	}
	for (int i = 1; i <= n_tasks - 1; i++) {
		int max_value = sorted_task_times[i];
		int task_index = i;
		for (int j = i + 1; j <= n_tasks; j++) {
			if (sorted_task_times[j] > max_value) {
				max_value = sorted_task_times[j];
				task_index = j;
			}
		}
		int temp = descending_order[i];
		descending_order[i] = descending_order[task_index];
		descending_order[task_index] = temp;
		temp = sorted_task_times[i];
		sorted_task_times[i] = sorted_task_times[task_index];
		sorted_task_times[task_index] = temp;
	}
}


PointerSALBProblemI::PointerSALBProblemI(std::string file_path, std::string filename) :PointerALBPIBase() {
	problem_name_ = "PointerSimpleALBPI";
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
PointerSALBProblemI::~PointerSALBProblemI() {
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
void PointerSALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> order_strength;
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
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
	input_true_low_bound();
}
void PointerSALBProblemI::obtain_low_bound() {
	int i, t_sum = 0;
	short lb2, lb3;
	PointerSALBPILowerBounding lower_bounding_class(this);
	short* list_of_items = new short[n_tasks + 1];
	list_of_items[0] = n_tasks;
	for (i = 1; i <= n_tasks; i++) {
		list_of_items[i] = i;
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	for (i = 1; i <= n_tasks; i++) {
		t_sum += t[i];
	}
	lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
	delete[] list_of_items;
}
void PointerSALBProblemI::input_true_low_bound(void) {
}
void PointerSALBProblemI::initialize_decoding() {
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
void PointerSALBProblemI::decoding1() {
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
			if (t[feasible_task_permutation[n_assigned + 1]] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::decoding2() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::decoding3() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::random_decoding1() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::random_decoding2() {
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
void PointerSALBProblemI::heuristic_decoding() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::ranked_positional_weight_heuristic_decoding() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerSALBProblemI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
}
Solution* PointerSALBProblemI::create_evaluate_random_solution() {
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
Solution* PointerSALBProblemI::create_evaluate_heuristic_solution() {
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
Solution* PointerSALBProblemI::create_evaluate_ranked_positional_weight_heuristic_solution() {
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
Solution* PointerSALBProblemI::create_evaluate_random_integer_solution() {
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
Solution* PointerSALBProblemI::create_evaluate_heuristic_integer_solution() {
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
Solution* PointerSALBProblemI::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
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
std::string PointerSALBProblemI::get_name() {
	return problem_name_;
}


PointerFloatSALBPI::PointerFloatSALBPI(std::string file_path, std::string filename) : PointerSALBProblemI(file_path, filename) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
PointerFloatSALBPI::~PointerFloatSALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerFloatSALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* PointerFloatSALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerFloatSALBPI::evaluate_solution(Solution* solution) {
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
	delete task_variables;
	decoding2();
	obtain_scores();
	for (int i = 0; i < number_of_objectives_; i++) {
		solution->objectives_[i] = objectives[i];
	}
}
void PointerFloatSALBPI::remedy_solution(Solution* solution) {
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
std::string PointerFloatSALBPI::get_name() {
	return problem_name_;
}


PointerPermutationSALBPI::PointerPermutationSALBPI(std::string file_path, std::string filename) : PointerSALBProblemI(file_path, filename) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PointerPermutationSALBPI::~PointerPermutationSALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerPermutationSALBPI::create_variables() {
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
Solution* PointerPermutationSALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerPermutationSALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerPermutationSALBPI::get_name() {
	return problem_name_;
}


PointerAntSALBPI::PointerAntSALBPI(std::string file_path, std::string filename) : PointerSALBProblemI(file_path, filename) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void PointerAntSALBPI::initialize_decoding() {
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
void PointerAntSALBPI::probability_decoding1() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void PointerAntSALBPI::probability_decoding2() {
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
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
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
void PointerAntSALBPI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
}
Solution* PointerAntSALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* PointerAntSALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** PointerAntSALBPI::create_variables() {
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
Solution* PointerAntSALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerAntSALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerAntSALBPI::get_name() {
	return problem_name_;
}


PointerUALBProblemI::PointerUALBProblemI(std::string file_path, std::string filename) :PointerALBPIBase() {
	problem_name_ = "UALBPI";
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
PointerUALBProblemI::~PointerUALBProblemI() {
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
void PointerUALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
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
	input_true_low_bound();
	close_precedence();
	find_successors();
	compute_positional_weights();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
}
void PointerUALBProblemI::obtain_low_bound() {
	int i, lb2, lb3, t_sum = 0;
	PointerSALBPILowerBounding lower_bounding_class(this);
	short* list_of_items = new short[n_tasks + 1];
	list_of_items[0] = n_tasks;
	for (i = 1; i <= n_tasks; i++) {
		list_of_items[i] = i;
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	for (i = 1; i <= n_tasks; i++) {
		t_sum += t[i];
	}
	lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
	delete[] list_of_items;
}
void PointerUALBProblemI::input_true_low_bound(void) {
}
void PointerUALBProblemI::initialize_decoding() {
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
void PointerUALBProblemI::decoding1() {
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
		while (n_assigned < n_tasks) {
			if (t[feasible_task_permutation[n_assigned + 1]] + station_time[n_stations] <= ct) {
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
void PointerUALBProblemI::decoding2() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerUALBProblemI::decoding3() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
			task_station[selected_task] = n_stations;
			tasks_to_stations[n_stations][++depth] = selected_task;
			sub_hash_value += hash_values[selected_task];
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
void PointerUALBProblemI::random_decoding1() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerUALBProblemI::random_decoding2() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerUALBProblemI::heuristic_decoding() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerUALBProblemI::ranked_positional_weight_heuristic_decoding() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerUALBProblemI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
}
Solution* PointerUALBProblemI::create_evaluate_random_solution() {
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
Solution* PointerUALBProblemI::create_evaluate_heuristic_solution() {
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
Solution* PointerUALBProblemI::create_evaluate_ranked_positional_weight_heuristic_solution() {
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
Solution* PointerUALBProblemI::create_evaluate_random_integer_solution() {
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
Solution* PointerUALBProblemI::create_evaluate_heuristic_integer_solution() {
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
Solution* PointerUALBProblemI::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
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
std::string PointerUALBProblemI::get_name() {
	return problem_name_;
}


PointerFloatUALBPI::PointerFloatUALBPI(std::string file_path, std::string filename) : PointerUALBProblemI(file_path, filename) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
PointerFloatUALBPI::~PointerFloatUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerFloatUALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* PointerFloatUALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerFloatUALBPI::evaluate_solution(Solution* solution) {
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
void PointerFloatUALBPI::remedy_solution(Solution* solution) {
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
std::string PointerFloatUALBPI::get_name() {
	return problem_name_;
}


PointerPermutationUALBPI::PointerPermutationUALBPI(std::string file_path, std::string filename) : PointerUALBProblemI(file_path, filename) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PointerPermutationUALBPI::~PointerPermutationUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PointerPermutationUALBPI::create_variables() {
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
Solution* PointerPermutationUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerPermutationUALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerPermutationUALBPI::get_name() {
	return problem_name_;
}


PointerAntUALBPI::PointerAntUALBPI(std::string file_path, std::string filename) : PointerUALBProblemI(file_path, filename) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void PointerAntUALBPI::initialize_decoding() {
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
void PointerAntUALBPI::probability_decoding1() {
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
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerAntUALBPI::probability_decoding2() {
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
		while (1) {
			selected_task = -1;
			for (int task_index = 1; task_index <= n_tasks; task_index++) {
				int i = task_permutation[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void PointerAntUALBPI::obtain_scores() {
	objectives[0] = n_stations;
	objectives[1] = n_stations + (station_time[n_stations - 1] + station_time[n_stations]) / (2.0 * ct);
	std::cout << objectives[0] << ' ' << objectives[1] << ' ' << ' ';
}
Solution* PointerAntUALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* PointerAntUALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** PointerAntUALBPI::create_variables() {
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
Solution* PointerAntUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PointerAntUALBPI::evaluate_solution(Solution* solution) {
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
std::string PointerAntUALBPI::get_name() {
	return problem_name_;
}


ALBPIBase::ALBPIBase() :Problem() {
	problem_name_ = "ALBPIBase";
}
ALBPIBase::~ALBPIBase() {
}
double ALBPIBase::ggubfs() {
	double product = 16807.0 * seed;
	int div = int(product / 2147483647.0);
	seed = product - (div * 2147483647.0);
	return (seed / 2147483648.0);
}
int ALBPIBase::randomize(int n) {
	int truncate = int(n * ggubfs()) + 1;
	return truncate;
}
void ALBPIBase::close_precedence() {
	all_precedence_matrix.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		all_precedence_matrix[i] = imm_precedence_matrix[i];
	}
	int new_precedence = 0;
	while (1) {
		new_precedence = 0;
		for (int i = 0; i < n_tasks; i++) {
			for (int j = 0; j < n_tasks; j++) {
				for (int k = 0; k < n_tasks; k++) {
					if ((all_precedence_matrix[i][j] == 1) && (all_precedence_matrix[j][k] == 1) && (all_precedence_matrix[i][k] < 1)) {
						all_precedence_matrix[i][k] = 1;
						new_precedence = 1;
					}
				}
			}
		}
		if (!new_precedence) {
			break;
		}
	}
}
void ALBPIBase::select_search_direction() {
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
void ALBPIBase::reverse_precedence() {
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
		i += 1;
		j -= 1;
	}
	for (int j = 0; j < n_tasks; ++j) {
		all_precedence_matrix[j].clear();
	}
	all_precedence_matrix.clear();
	close_precedence();
}
void ALBPIBase::find_successors() {
	predecessors.resize(n_tasks);
	successors.resize(n_tasks);
	int count;
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (imm_precedence_matrix[j][i] == 1) {
				predecessors[i].push_back(j);
			}
			if (imm_precedence_matrix[i][j] == 1) {
				successors[i].push_back(j);
			}
		}
	}
	for (int i = 0; i < n_tasks; i++) {
		count = 0;
		for (int j = 0; j < n_tasks; j++) {
			if (imm_precedence_matrix[j][i] == 1) {
				count += 1;
			}
		}
		root_degrees.push_back(count);
	}
	for (int i = 0; i < n_tasks; i++) {
		count = 0;
		for (int j = 0; j < n_tasks; j++) {
			if (imm_precedence_matrix[i][j] == 1) {
				count += 1;
			}
		}
		rev_root_degrees.push_back(count);
	}
}
void ALBPIBase::compute_positional_weights() {
	n_predecessors.resize(n_tasks, 0);
	n_successors.resize(n_tasks, 0);
	positional_weight.resize(n_tasks);
	rev_positional_weight.resize(n_tasks);
	positional_weight = t;
	rev_positional_weight = t;
	for (int i = 0; i < n_tasks; i++) {
		int count = 0;
		int t_sum = 0;
		for (int j = 0; j < n_tasks; j++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				t_sum += t[j];
			}
		}
		n_successors[i] = count;
		positional_weight[i] += t_sum;
	}
	for (int j = n_tasks - 1; j >= 0; j--) {
		int count = 0;
		int t_sum = 0;
		for (int i = 0; i < n_tasks; i++) {
			if (all_precedence_matrix[i][j] == 1) {
				count += 1;
				t_sum += t[i];
			}
		}
		n_predecessors[j] = count;
		rev_positional_weight[j] += t_sum;
	}
}
void ALBPIBase::compute_potentially_dominates() {
	dominates.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		dominates[i].resize(n_tasks);
		for (int j = 0; j < n_tasks; j++) {
			dominates[i][j] = 0;
			if ((i != j) && (t[i] >= t[j]) && (all_precedence_matrix[i][j] == 0) && (all_precedence_matrix[j][i] == 0)) {
				int super_set = 1;
				for (int task_index = 0; task_index < (int)successors[j].size(); task_index++) {
					int k = successors[j][task_index];
					if (all_precedence_matrix[i][k] != 1) {
						super_set = 0;
						break;
					}
				}
				if (super_set == 1) {
					if ((int)successors[i].size() == (int)successors[j].size()) {
						super_set = 2;
					}
				}
				if (super_set >= 1) {
					if ((t[i] > t[j]) || ((t[i] == t[j]) && ((i < j) || (super_set == 1)))) {
						dominates[i][j] = 1;
					}
				}
			}
		}
	}
}
void ALBPIBase::compute_descending_order() {
	descending_order.resize(n_tasks);
	sorted_task_times.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		descending_order[i] = i;
		sorted_task_times[i] = t[i];
	}
	for (int i = 0; i < n_tasks - 1; i++) {
		int task = i;
		int max_value = sorted_task_times[i];
		for (int j = i + 1; j < n_tasks; j++) {
			if (sorted_task_times[j] > max_value) {
				max_value = sorted_task_times[j];
				task = j;
			}
		}
		std::swap(descending_order[i], descending_order[task]);
		std::swap(sorted_task_times[i], sorted_task_times[task]);
	}
}
void ALBPIBase::compute_lb2_values() {
	lb2_values.resize(n_tasks, 0);
	for (int i = 0; i < n_tasks; i++) {
		if (t[i] > ct / 2.0) {
			lb2_values[i] = 1;
			continue;
		}
		if (t[i] == ct / 2.0) {
			lb2_values[i] = 0.5;
			continue;
		}
	}
}
void ALBPIBase::compute_lb3_values() {
	lb3_values.resize(n_tasks, 0);
	for (int i = 0; i < n_tasks; i++) {
		if (t[i] > 2.0 * ct / 3.0) {
			lb3_values[i] = 1;
			continue;
		}
		if ((ct / 3.0 < t[i]) && (t[i] < 2.0 * ct / 3.0)) {
			lb3_values[i] = 0.5;
			continue;
		}
		if (t[i] == 2.0 * ct / 3.0) {
			lb3_values[i] = 2 / 3.0;
			continue;
		}
		if (t[i] == ct / 3.0) {
			lb3_values[i] = 1.0 / 3.0;
			continue;
		}
	}
}


SALBProblemI::SALBProblemI(std::string file_path, std::string filename) :ALBPIBase() {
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
SALBProblemI::~SALBProblemI() {
	delete roulette_wheel_selection_;
}
void SALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
		std::stringstream(line) >> order_strength;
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
	/*
	if (search_direction == 1) {
		select_search_direction();
	}
	*/
	find_successors();
	compute_positional_weights();
	compute_potentially_dominates();
	compute_descending_order();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
	input_true_low_bound();

	/*
	std::default_random_engine gen;
	std::normal_distribution<double> dist_x(2.0, 1.0);
	std::normal_distribution<double> dist_y(0.7, 1.0);
	int robot_type = 4;
	std::vector<std::vector<int>>list_time_robot_RF_CF_2, list_time_cobot_RF_CF_2, list_time_robot_RF_CF_4, list_time_cobot_RF_CF_4;
	for (int r = 0; r < robot_type; r++) {
		std::vector<int>time_robot_RF_CF_2, time_cobot_RF_CF_2, time_robot_RF_CF_4, time_cobot_RF_CF_4;
		for (int i = 0; i < n_tasks; i++) {
			int task_time_RF_CF_2 = 10000, task_time_RF_CF_4 = 10000;
			if (random_->rand_double(0.0, 1.0) <= 0.4) {
				task_time_RF_CF_4 = (int)t[i] * dist_x(gen);
				task_time_RF_CF_4 = (int)max(min(task_time_RF_CF_4, t[i] * 2.0 * 1.2), t[i] * 2.0 * 0.8);
				if (random_->rand_double(0.0, 1.0) <= 0.5) {
					task_time_RF_CF_2 = task_time_RF_CF_4;
				}
			}
			time_robot_RF_CF_2.push_back(task_time_RF_CF_2);
			time_robot_RF_CF_4.push_back(task_time_RF_CF_4);
			task_time_RF_CF_2 = 10000, task_time_RF_CF_4 = 10000;
			if (random_->rand_double(0.0, 1.0) <= 0.4) {
				task_time_RF_CF_4 = (int)(int)ceil(t[i] * dist_y(gen));
				task_time_RF_CF_4 = (int)max(min(task_time_RF_CF_4, t[i] * 0.7 * 1.2), t[i] * 0.7 * 0.8);
				if (random_->rand_double(0.0, 1.0) <= 0.5) {
					task_time_RF_CF_2 = task_time_RF_CF_4;
				}
			}
			time_cobot_RF_CF_2.push_back(task_time_RF_CF_2);
			time_cobot_RF_CF_4.push_back(task_time_RF_CF_4);
		}
		list_time_robot_RF_CF_2.push_back(time_robot_RF_CF_2);
		list_time_cobot_RF_CF_2.push_back(time_cobot_RF_CF_2);
		list_time_robot_RF_CF_4.push_back(time_robot_RF_CF_4);
		list_time_cobot_RF_CF_4.push_back(time_cobot_RF_CF_4);
	}

	for (int instance_index = 0; instance_index < 10; instance_index++) {
		int number_of_robot, max_n_stations;
		double RF = 0.0, CF = 0.0, RD = 0.0;
		if (n_tasks == 20) {
			if (instance_index == 0) {
				number_of_robot = 0;
				max_n_stations = 5;
			}
			if (instance_index == 1) {
				number_of_robot = 1;
				max_n_stations = 5;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 2) {
				number_of_robot = 1;
				max_n_stations = 5;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;
			}
			if (instance_index == 3) {
				number_of_robot = 2;
				max_n_stations = 5;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 4) {
				number_of_robot = 2;
				max_n_stations = 5;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
			if (instance_index == 5) {
				number_of_robot = 0;
				max_n_stations = 10;
			}
			if (instance_index == 6) {
				number_of_robot = 2;
				max_n_stations = 10;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 7) {
				number_of_robot = 2;
				max_n_stations = 10;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;
			}
			if (instance_index == 8) {
				number_of_robot = 4;
				max_n_stations = 10;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 9) {
				number_of_robot = 4;
				max_n_stations = 10;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
		}
		if (n_tasks == 50) {
			if (instance_index == 0) {
				number_of_robot = 0;
				max_n_stations = 13;
			}
			if (instance_index == 1) {
				number_of_robot = 3;
				max_n_stations = 13;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 2) {
				number_of_robot = 3;
				max_n_stations = 13;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;
			}
			if (instance_index == 3) {
				number_of_robot = 5;
				max_n_stations = 13;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 4) {
				number_of_robot = 5;
				max_n_stations = 13;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
			if (instance_index == 5) {
				number_of_robot = 0;
				max_n_stations = 25;
			}
			if (instance_index == 6) {
				number_of_robot = 5;
				max_n_stations = 25;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 7) {
				number_of_robot = 5;
				max_n_stations = 25;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;
			}
			if (instance_index == 8) {
				number_of_robot = 10;
				max_n_stations = 25;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 9) {
				number_of_robot = 10;
				max_n_stations = 25;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
		}
		if (n_tasks == 100) {
			if (instance_index == 0) {
				number_of_robot = 0;
				max_n_stations = 25;
			}
			if (instance_index == 1) {
				number_of_robot = 5;
				max_n_stations = 25;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 2) {
				number_of_robot = 5;
				max_n_stations = 25;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;
			}
			if (instance_index == 3) {
				number_of_robot = 10;
				max_n_stations = 25;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 4) {
				number_of_robot = 10;
				max_n_stations = 25;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
			if (instance_index == 5) {
				number_of_robot = 0;
				max_n_stations = 50;
			}
			if (instance_index == 6) {
				number_of_robot = 10;
				max_n_stations = 50;
				RF = 0.2;
				CF = 0.2;
				RD = 0.2;
			}
			if (instance_index == 7) {
				number_of_robot = 10;
				max_n_stations = 50;
				RF = 0.4;
				CF = 0.4;
				RD = 0.2;

			}
			if (instance_index == 8) {
				number_of_robot = 20;
				max_n_stations = 50;
				RF = 0.2;
				CF = 0.2;
				RD = 0.4;
			}
			if (instance_index == 9) {
				number_of_robot = 20;
				max_n_stations = 50;
				RF = 0.4;
				CF = 0.4;
				RD = 0.4;
			}
		}

		std::vector<std::vector<int>>list_time_robot, list_time_cobot;
		if (RF == 0.0) {
			list_time_robot = list_time_robot_RF_CF_2;
			list_time_cobot = list_time_cobot_RF_CF_2;
		}
		else if (RF == 0.2) {
			list_time_robot = list_time_robot_RF_CF_2;
			list_time_cobot = list_time_cobot_RF_CF_2;
		}
		else if (RF == 0.4) {
			list_time_robot = list_time_robot_RF_CF_4;
			list_time_cobot = list_time_cobot_RF_CF_4;
		}

		std::string problem_name = filename;
		problem_name.erase(problem_name.end() - 4, problem_name.end());
		problem_name = problem_name + "_" + std::to_string(instance_index) + ".txt";
		std::string output_path = "F:/Benchmarks/ALBPInstances/Instances/" + problem_name;
		FILE* fs;
		errno_t err = fopen_s(&fs, output_path.c_str(), "w");
		fprintf(fs, "<number of tasks>\n");
		fprintf(fs, "%d\n", n_tasks);
		fprintf(fs, "<number of stations>\n");
		fprintf(fs, "%d\n", max_n_stations);
		fprintf(fs, "<order strength>\n");
		fprintf(fs, "%.3f\n", order_strength);
		fprintf(fs, "<type of the robots>\n");
		fprintf(fs, "%d\n", robot_type);
		fprintf(fs, "<robot flexibility>\n");
		fprintf(fs, "%.2f\n", RF);
		fprintf(fs, "<collaboration flexibility>\n");
		fprintf(fs, "%.2f\n", CF);
		fprintf(fs, "<number of robots>\n");
		std::vector<int>list_number_of_robots(robot_type, 0);
		while (number_of_robot > 0) {
			for (int i = 0; i < list_number_of_robots.size(); i++) {
				if (number_of_robot > 0) {
					list_number_of_robots[i] += 1;
					number_of_robot -= 1;
				}
			}
		}
		for (int r = 0; r < robot_type; r++) {
			fprintf(fs, "%d\n", list_number_of_robots[r]);
		}
		fprintf(fs, "<task times>\n");
		for (int i = 0; i < n_tasks; i++) {
			fprintf(fs, "%d %d", i + 1, t[i]);
			for (int r = 0; r < robot_type; r++) {
				fprintf(fs, " %d", list_time_robot[r][i]);
			}
			for (int r = 0; r < robot_type; r++) {
				fprintf(fs, " %d", list_time_cobot[r][i]);
			}
			fprintf(fs, "\n");
		}
		fprintf(fs, "<precedence relations>\n");
		for (int i = 0; i < n_tasks; i++) {
			for (int j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j]) {
					fprintf(fs, "%d,%d\n", i + 1, j + 1);
				}
			}
		}
		fprintf(fs, "<end>");
		fclose(fs);
	}
	*/

	/*
	std::string output_path = "F:/Benchmarks/ALBPInstances/Instances/" + filename;
	output_path.erase(output_path.end() - 4, output_path.end());
	output_path.append(".txt");
	FILE* fs;
	errno_t err = fopen_s(&fs, output_path.c_str(), "w");
	fprintf(fs, "<number of tasks>\n");
	fprintf(fs, "%d\n", n_tasks);
	fprintf(fs, "<cycle time>\n");
	fprintf(fs, "%d\n", ct);
	fprintf(fs, "<order strength>\n");
	fprintf(fs, "%.3f\n", order_strength);
	fprintf(fs, "<task times>\n");
	for (int i = 0; i < n_tasks; i++) {
		fprintf(fs, "%d %d\n", i + 1, t[i]);
	}
	fprintf(fs, "<precedence relations>\n");
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (imm_precedence_matrix[i][j]) {
				fprintf(fs, "%d,%d\n", i + 1, j + 1);
			}
		}
	}
	fprintf(fs, "<end>");
	fclose(fs);*/

}
void SALBProblemI::obtain_low_bound(void) {
	int i, t_sum = 0;
	short lb2, lb3;
	SALBPILowerBounding lower_bounding_class(this);
	std::vector<short>list_of_items;
	for (i = 0; i < n_tasks; i++) {
		list_of_items.push_back(i);
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	for (i = 0; i < n_tasks; i++) {
		t_sum += t[i];
	}
	lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
};
void SALBProblemI::input_true_low_bound(void) {
}
void SALBProblemI::initialize_decoding() {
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
void SALBProblemI::decoding1() {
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
			if (t[unassigned_task_set[0]] + station_time[n_stations] <= ct) {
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
void SALBProblemI::decoding2() {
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
void SALBProblemI::decoding3() {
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
void SALBProblemI::random_decoding1() {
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
void SALBProblemI::random_decoding2() {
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
void SALBProblemI::heuristic_decoding() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void SALBProblemI::ranked_positional_weight_heuristic_decoding() {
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
void SALBProblemI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* SALBProblemI::create_evaluate_random_solution() {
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
Solution* SALBProblemI::create_evaluate_heuristic_solution() {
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
Solution* SALBProblemI::create_evaluate_ranked_positional_weight_heuristic_solution() {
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
	return new_solution;
}
Solution* SALBProblemI::create_evaluate_random_integer_solution() {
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
Solution* SALBProblemI::create_evaluate_heuristic_integer_solution() {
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
Solution* SALBProblemI::create_evaluate_ranked_positional_weight_heuristic_integer_solution() {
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
	return new_solution;
}
std::string SALBProblemI::get_name() {
	return problem_name_;
}


FloatSALBPI::FloatSALBPI(std::string file_path, std::string filename) : SALBProblemI(file_path, filename) {
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
FloatSALBPI::~FloatSALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** FloatSALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatSALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatSALBPI::evaluate_solution(Solution* solution) {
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
void FloatSALBPI::remedy_solution(Solution* solution) {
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
std::string FloatSALBPI::get_name() {
	return problem_name_;
}


PermutationSALBPI::PermutationSALBPI(std::string file_path, std::string filename) : SALBProblemI(file_path, filename) {
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PermutationSALBPI::~PermutationSALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PermutationSALBPI::create_variables() {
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
Solution* PermutationSALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PermutationSALBPI::evaluate_solution(Solution* solution) {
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
std::string PermutationSALBPI::get_name() {
	return problem_name_;
}


AntSALBPI::AntSALBPI(std::string file_path, std::string filename) : SALBProblemI(file_path, filename) {
	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
}
void AntSALBPI::initialize_decoding() {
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
void AntSALBPI::probability_decoding1() {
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
				if (degrees[i] == 0 && t[i] + station_time[n_stations] <= ct) {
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
void AntSALBPI::probability_decoding2() {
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
void AntSALBPI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* AntSALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* AntSALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** AntSALBPI::create_variables() {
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
Solution* AntSALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void AntSALBPI::evaluate_solution(Solution* solution) {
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
std::string AntSALBPI::get_name() {
	return problem_name_;
}


UALBProblemI::UALBProblemI(std::string file_path, std::string filename) :ALBPIBase() {
	problem_name_ = "UALBPI";
	number_of_objectives_ = 2;
	number_of_constraints_ = 0;
	seed = 3.1567;
	search_direction = 1;
	reverse_direction = 0;
	roulette_wheel_selection_ = new RouletteWheelSelection();
	std::cout << "Input problem and precess the problem data" << std::endl;
	__read_instance_from_file(file_path, filename);

	alpha = 1.00;
	beta = 2.00;
	gamma = 0.00;
	real_task_permutation.resize(n_tasks, -1);
	task_side.resize(n_tasks, -1);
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
UALBProblemI::~UALBProblemI() {
	delete roulette_wheel_selection_;
}
void UALBProblemI::obtain_low_bound(void) {
	short lb2, lb3;
	int t_sum = 0;
	SALBPILowerBounding lower_bounding_class(this);
	std::vector<short>list_of_items;
	for (int i = 0; i < n_tasks; i++) {
		list_of_items.push_back(i);
	}
	root_ns_lb = lower_bounding_class.calculate_lb1(list_of_items);
	for (int i = 0; i < n_tasks; i++) {
		t_sum += t[i];
	}
	lb2 = lower_bounding_class.calculate_lb2(list_of_items);
	lb3 = lower_bounding_class.calculate_lb3(list_of_items);
	root_ns_lb = max(root_ns_lb, max((int)lb2, (int)lb3));
	std::cout << "root_ns_lb= " << root_ns_lb << std::endl;
	//std::cout << lower_bounding_class.dual_feasible_function_100(list_of_items) << std::endl;
};
void UALBProblemI::__read_instance_from_file(std::string file_path, std::string filename) {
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
	while (getline(input, line)) {
		if (line.length() == 0 || line[0] == '<' || line == "") { continue; }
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
	compute_potentially_dominates();
	compute_descending_order();
	compute_lb2_values();
	compute_lb3_values();
	obtain_low_bound();
}
void UALBProblemI::initialize_decoding() {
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
void UALBProblemI::decoding1() {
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
		while ((int)unassigned_task_set.size() > 0) {
			if (t[unassigned_task_set[0]] + station_time[n_stations] <= ct) {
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
void UALBProblemI::decoding2() {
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
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void UALBProblemI::decoding3() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void UALBProblemI::random_decoding1() {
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
		while ((int)unassigned_task_set.size() > 0) {
			selected_task = -1;
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void UALBProblemI::random_decoding2() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void UALBProblemI::heuristic_decoding() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void UALBProblemI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* UALBProblemI::create_evaluate_random_solution() {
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
Solution* UALBProblemI::create_evaluate_heuristic_solution() {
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
Solution* UALBProblemI::create_evaluate_random_integer_solution() {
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
Solution* UALBProblemI::create_evaluate_heuristic_integer_solution() {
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
std::string UALBProblemI::get_name() {
	return problem_name_;
}


FloatUALBPI::FloatUALBPI(std::string file_path, std::string filename) : UALBProblemI(file_path, filename) {
	problem_name_ = "UALBPI";
	solution_type_ = "Float";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = 1.0;
	}
}
FloatUALBPI::~FloatUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** FloatUALBPI::create_variables() {
	Variable** variables = new Variable * [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		variables[i] = new Real(lower_bound_[i], upper_bound_[i]);
	}
	return variables;
}
Solution* FloatUALBPI::create_solution() {
	Solution* new_solution = new FloatSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void FloatUALBPI::evaluate_solution(Solution* solution) {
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
void FloatUALBPI::remedy_solution(Solution* solution) {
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
std::string FloatUALBPI::get_name() {
	return problem_name_;
}


PermutationUALBPI::PermutationUALBPI(std::string file_path, std::string filename) : UALBProblemI(file_path, filename) {
	problem_name_ = "UALBPI";
	solution_type_ = "Permutation";
	lower_bound_ = new double[number_of_variables_];
	upper_bound_ = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		lower_bound_[i] = 0.0;
		upper_bound_[i] = number_of_variables_ - 1;
	}
}
PermutationUALBPI::~PermutationUALBPI() {
	if (lower_bound_ != NULL) {
		delete[] lower_bound_;
		lower_bound_ = NULL;
	}
	if (upper_bound_ != NULL) {
		delete[] upper_bound_;
		upper_bound_ = NULL;
	}
}
Variable** PermutationUALBPI::create_variables() {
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
Solution* PermutationUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void PermutationUALBPI::evaluate_solution(Solution* solution) {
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
std::string PermutationUALBPI::get_name() {
	return problem_name_;
}


AntUALBPI::AntUALBPI(std::string file_path, std::string filename) : UALBProblemI(file_path, filename) {
	problem_name_ = "UALBPI";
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
void AntUALBPI::initialize_decoding() {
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
void AntUALBPI::probability_decoding1() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
							task_select_probability.push_back(pow(task_task_prob[assigned_task_set.back()][i], alpha) * pow(task_probability[i], beta));
						}
						else {
							task_select_probability.push_back(pow(task_task_prob[assigned_task_set.back()][i], alpha) * pow(rev_task_probability[i], beta));
						}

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
void AntUALBPI::probability_decoding2() {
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
		while ((int)unassigned_task_set.size() > 0) {
			for (int task_index = 0; task_index < (int)unassigned_task_set.size(); task_index++) {
				int i = unassigned_task_set[task_index];
				if ((degrees[i] >= 0) && (rev_degrees[i] >= 0) && ((degrees[i] == 0) || (rev_degrees[i] == 0)) && (station_time[n_stations] + t[i] <= ct)) {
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
void AntUALBPI::obtain_scores() {
	objectives.push_back(n_stations + 1);
	objectives.push_back(n_stations + 1 + ((double)station_time[n_stations - 1] + (double)station_time[n_stations]) / (2.0 * ct));
}
Solution* AntUALBPI::create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy) {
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
Solution* AntUALBPI::create_solution2(std::vector<std::vector<double>>task_station_prob_copy) {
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
Variable** AntUALBPI::create_variables() {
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
Solution* AntUALBPI::create_solution() {
	Solution* new_solution = new PermutationSolution(number_of_variables_, number_of_objectives_, number_of_constraints_);
	new_solution->variables_ = create_variables();
	return new_solution;
}
void AntUALBPI::evaluate_solution(Solution* solution) {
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
std::string AntUALBPI::get_name() {
	return problem_name_;
}