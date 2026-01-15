#include "StochasticALBPI_lower_bounding.h"

PointerStochasticALBPILowerBounding::PointerStochasticALBPILowerBounding(PointerStochasticALBPIBase* problem) {
	problem_ = problem;
	z_alpha = problem_->z_alpha;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	n_successors = problem_->n_successors;
	n_predecessors = problem_->n_predecessors;
	predecessors = problem_->predecessors;
	successors = problem_->successors;
	dominates = problem_->dominates;
	rev_dominates = problem_->rev_dominates;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;
	hash_values = problem_->hash_values;
	lb2_values = problem_->lb2_values;
	lb3_values = problem_->lb3_values;
	descending_order = problem_->descending_order;
	sorted_task_times = problem_->sorted_task_times;

	if (z_alpha == 1.28) {
		alpha_value = 0.90;
	}
	else if (z_alpha == 1.645) {
		alpha_value = 0.95;
	}
	else if (z_alpha == 1.96) {
		alpha_value = 0.975;
	}
	else {
		std::cout << "Error" << std::endl;
	}

	sample_number = 10000;
	sample_ct = ct * 10000;
	sample_t = new int* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		sample_t[i] = new int[sample_number + 1];
	}
	std::default_random_engine gen(PseudoRandom::rand_double(0.0, 1.0));
	for (int i = 1; i <= n_tasks; i++) {
		for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
			std::normal_distribution<double>distribution(t[i], sqrt(variance[i]));
			sample_t[i][sample_index] = max(0, min(sample_ct, (int)round(distribution(gen) * 10000)));
		}
	}
	sample_descending_order = new int* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		sample_descending_order[i] = new int[sample_number + 1];
	}
	sample_sorted_task_times = new int* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		sample_sorted_task_times[i] = new int[sample_number + 1];
	}
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		for (int i = 1; i <= n_tasks; i++) {
			sample_descending_order[i][sample_index] = i;
			sample_sorted_task_times[i][sample_index] = t[i];
		}
		for (int i = 1; i <= n_tasks - 1; i++) {
			int max_value = sample_sorted_task_times[i][sample_index];
			int task_index = i;
			for (int j = i + 1; j <= n_tasks; j++) {
				if (sample_sorted_task_times[j][sample_index] > max_value) {
					max_value = sample_sorted_task_times[j][sample_index];
					task_index = j;
				}
			}
			int temp = sample_descending_order[i][sample_index];
			sample_descending_order[i][sample_index] = sample_descending_order[task_index][sample_index];
			sample_descending_order[task_index][sample_index] = temp;
			temp = sample_sorted_task_times[i][sample_index];
			sample_sorted_task_times[i][sample_index] = sample_sorted_task_times[task_index][sample_index];
			sample_sorted_task_times[task_index][sample_index] = temp;
		}
	}
	sample_lb2_values = new double* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		sample_lb2_values[i] = new double[sample_number + 1];
	}
	sample_lb3_values = new double* [n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		sample_lb3_values[i] = new double[sample_number + 1];
	}
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		for (int i = 1; i <= n_tasks; i++) {
			if (sample_t[i][sample_index] > sample_ct / 2.0) {
				sample_lb2_values[i][sample_index] = 1;
				continue;
			}
			if (sample_t[i][sample_index] == sample_ct / 2.0) { sample_lb2_values[i][sample_index] = 0.5; continue; }
			sample_lb2_values[i][sample_index] = 0;
		}
	}
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		for (int i = 1; i <= n_tasks; i++) {
			if (sample_t[i][sample_index] > 2.0 * sample_ct / 3.0) { sample_lb3_values[i][sample_index] = 1; continue; }
			if ((sample_ct / 3.0 < sample_t[i][sample_index]) && (sample_t[i][sample_index] < 2.0 * sample_ct / 3.0)) { sample_lb3_values[i][sample_index] = 0.5; continue; }
			if (sample_t[i][sample_index] == 2.0 * sample_ct / 3.0) { sample_lb3_values[i][sample_index] = 2 / 3.0; continue; }
			if (sample_t[i][sample_index] == sample_ct / 3.0) { sample_lb3_values[i][sample_index] = 1 / 3.0; continue; }
			sample_lb3_values[i][sample_index] = 0;
		}
	}
}
PointerStochasticALBPILowerBounding::~PointerStochasticALBPILowerBounding() {
	for (int i = 1; i <= n_tasks; i++) {
		delete sample_t[i];
		delete sample_descending_order[i];
		delete sample_sorted_task_times[i];
		delete sample_lb2_values[i];
		delete sample_lb3_values[i];
	}
	delete sample_t;
	delete sample_descending_order;
	delete sample_sorted_task_times;
	delete sample_lb2_values;
	delete sample_lb3_values;
}
int PointerStochasticALBPILowerBounding::calculate_lb1(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int t_sum = 0;
	double total_var = 0.0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		t_sum += t[list_of_items[i]];
		total_var += variance[list_of_items[i]];
	}
	return (int)ceil((t_sum + z_alpha * sqrt(total_var)) / (double)ct - pow(10, -8));
}
int PointerStochasticALBPILowerBounding::calculate_lb2(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	double lb2_sum = 0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		lb2_sum += lb2_values[list_of_items[i]];
	}
	return (int)ceil(lb2_sum - pow(10, -8));
}
int PointerStochasticALBPILowerBounding::calculate_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	double lb3_sum = 0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		lb3_sum += lb3_values[list_of_items[i]];
	}
	return (int)ceil(lb3_sum - pow(10, -8));
}
int PointerStochasticALBPILowerBounding::calculate_lb1_lb2_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int lb1, lb2, lb3;
	lb1 = calculate_lb1(list_of_items);
	lb2 = calculate_lb2(list_of_items);
	lb3 = calculate_lb3(list_of_items);
	return max(lb1, max(lb2, lb3));
}
int PointerStochasticALBPILowerBounding::calculate_lb6_simplified(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	int d1 = 0, d2 = 0, d3 = 0;
	int* loads; loads = new int[n_tasks + 1];
	for (int i = 0; i <= n_tasks; i++) loads[i] = ct;
	for (int i = 1; i <= items[0]; i++) {
		if (t[items[i]] > ct / 2.0) loads[++d1] -= t[items[i]];
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) d2 += 1;
		if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1 + 1; i <= items[0]; i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 1; j <= d1; j++) {
				if (t[items[i]] <= loads[j]) {
					loads[j] -= t[items[i]];
					d2 -= 1;
					break;
				}
			}
		}
		else {
			break;
		}
	}
	d2 = d2 / 2 + d2 % 2;
	delete[] items; delete[] loads;
	return d1 + d2 + d3;
}
int PointerStochasticALBPILowerBounding::calculate_lb6(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	int d1 = 0, d2 = 0, d3 = 0;
	int* loads; loads = new int[n_tasks + 1];
	for (int i = 0; i <= n_tasks; i++) loads[i] = ct;
	for (int i = 1; i <= items[0]; i++) {
		if (t[items[i]] > ct / 2.0) loads[++d1] -= t[items[i]];
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) d2 += 1;
		if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1 + 1; i <= items[0]; i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 1; j <= d1; j++) {
				if (t[items[i]] <= loads[j]) {
					loads[j] -= t[items[i]];
					d2 -= 1;
					break;
				}
			}
		}
		else {
			break;
		}
	}
	d2 = d2 / 2 + d2 % 2;
	int time_interval = 0, t_sum_temp = 0, d3_temp;
	for (int j = 0; j <= items[0]; j++) {
		if (j >= 1) {
			if ((j < items[0] - 1) && (t[items[j]] == t[items[j + 1]])) {
				continue;
			}
			else if (time_interval < ct - t[items[j]]) {
				time_interval = ct - t[items[j]];
			}
		}
		if (time_interval > ct / 3.0) {
			break;
		}
		t_sum_temp = 0;
		if (j == 0) { for (int i = 1; i <= items[0]; i++) t_sum_temp += t[items[i]]; }
		else {
			for (int i = j + 1; i <= items[0]; i++) {
				if ((t[items[i]] > time_interval) && (t[items[i]] < ct - time_interval)) t_sum_temp += t[items[i]];
				if (t[items[i]] <= time_interval) {
					break;
				}
			}
		}
		d3_temp = (int)ceil(t_sum_temp / (ct * 1.0)) - d1 + j - d2;
		d3 = max(d3, d3_temp);
	}
	delete[] items; delete[] loads;
	return d1 + d2 + d3;
}
int PointerStochasticALBPILowerBounding::dual_feasible_function_3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	short lb = 0, time_interval = 0;
	double task_weight, t_sum_temp;
	for (int k = 0; k < 3; k++) {
		time_interval = 0;
		for (int j = 0; j <= items[0]; j++) {
			if ((j >= 1) && (j < items[0])) {
				if (time_interval == (ct - t[items[j]])) continue;
			}
			if (j >= 1) time_interval = ct - t[items[j]];
			if (time_interval >= ct / 2.0) {
				break;
			}
			t_sum_temp = 0.0;
			for (int i = 1; i <= list_of_items[0]; i++) {
				task_weight = t[list_of_items[i]] / (ct * 1.0);
				if (task_weight >= (ct - time_interval) / (ct * 1.0)) task_weight = 1;
				if (task_weight <= time_interval / (ct * 1.0)) task_weight = 0;
				if ((k >= 1) && (task_weight > time_interval / (ct * 1.0)) && (task_weight < (ct - time_interval) / (ct * 1.0))) {
					if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0)
						task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
				}
				t_sum_temp += task_weight;
			}
			short sub_lb = (int)ceil(t_sum_temp - pow(10, -8));
			lb = max(sub_lb, lb);
		}
	}
	delete[] items;
	return lb;
}
int PointerStochasticALBPILowerBounding::dual_feasible_function_100(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	short* items = new short[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	short lb = 0, sub_lb, time_interval = 0;
	double task_weight, t_sum_temp;
	for (int k = 0; k < 50; k++) {
		time_interval = 0;
		for (int j = 0; j <= items[0]; j++) {
			if ((j >= 1) && (j < items[0])) {
				if (time_interval == (ct - t[items[j]])) continue;
			}
			if (j >= 1) time_interval = ct - t[items[j]];
			if (time_interval >= ct / 2.0) {
				break;
			}
			t_sum_temp = 0.0;
			for (int i = 1; i <= list_of_items[0]; i++) {
				task_weight = t[list_of_items[i]] / (ct * 1.0);
				if (task_weight >= (ct - time_interval) / (ct * 1.0)) task_weight = 1;
				if (task_weight <= time_interval / (ct * 1.0)) task_weight = 0;
				if ((k >= 1) && (task_weight > time_interval / (ct * 1.0)) && (task_weight < (ct - time_interval) / (ct * 1.0))) {
					if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0)
						task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
				}
				t_sum_temp += task_weight;
			}
			sub_lb = (int)ceil(t_sum_temp - pow(10, -8));
			lb = max(sub_lb, lb);
		}
	}
	delete[] items;
	return lb;
}

int PointerStochasticALBPILowerBounding::sample_calculate_lb1(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		int t_sum = 0;
		for (int i = 1; i <= list_of_items[0]; i++) {
			t_sum += sample_t[list_of_items[i]][sample_index];
		}
		lb_values.push_back((int)ceil(t_sum / (double)sample_ct - pow(10, -8)));
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_calculate_lb2(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		double lb2_sum = 0;
		for (int i = 1; i <= list_of_items[0]; i++) {
			lb2_sum += sample_lb2_values[list_of_items[i]][sample_index];
		}
		lb_values.push_back((int)ceil(lb2_sum - pow(10, -8)));
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_calculate_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		double lb3_sum = 0;
		for (int i = 1; i <= list_of_items[0]; i++) {
			lb3_sum += sample_lb3_values[list_of_items[i]][sample_index];
		}
		lb_values.push_back((int)ceil(lb3_sum - pow(10, -8)));
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_calculate_lb1_lb2_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		int lb1, lb2, lb3;
		lb1 = calculate_lb1(list_of_items);
		lb2 = calculate_lb2(list_of_items);
		lb3 = calculate_lb3(list_of_items);
		lb_values.push_back(max(lb1, max(lb2, lb3)));
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_calculate_lb6_simplified(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		short* sub_degrees = new short[n_tasks + 1];
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
		for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
		short* items = new short[n_tasks + 1];
		for (int i = 1; i <= n_tasks; i++) {
			int j = sample_descending_order[i][sample_index];
			if (sub_degrees[j] >= 0) items[++n] = j;
		}
		items[0] = n; delete[] sub_degrees;
		int d1 = 0, d2 = 0, d3 = 0;
		int* loads; loads = new int[n_tasks + 1];
		for (int i = 0; i <= n_tasks; i++) loads[i] = sample_ct;
		for (int i = 1; i <= items[0]; i++) {
			if (sample_t[items[i]][sample_index] > sample_ct / 2.0) loads[++d1] -= sample_t[items[i]][sample_index];
			if ((sample_t[items[i]][sample_index] <= sample_ct / 2.0) && (sample_t[items[i]][sample_index] > sample_ct / 3.0)) d2 += 1;
			if (sample_t[items[i]][sample_index] <= sample_ct / 3.0) {
				break;
			}
		}
		for (int i = d1 + 1; i <= items[0]; i++) {
			if ((sample_t[items[i]][sample_index] <= sample_ct / 2.0) && (sample_t[items[i]][sample_index] > sample_ct / 3.0)) {
				for (int j = 1; j <= d1; j++) {
					if (sample_t[items[i]][sample_index] <= loads[j]) {
						loads[j] -= sample_t[items[i]][sample_index];
						d2 -= 1;
						break;
					}
				}
			}
			else {
				break;
			}
		}
		d2 = d2 / 2 + d2 % 2;
		delete[] items; delete[] loads;
		lb_values.push_back(d1 + d2 + d3);
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_calculate_lb6(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		short* sub_degrees = new short[n_tasks + 1];
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
		for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
		short* items = new short[n_tasks + 1];
		for (int i = 1; i <= n_tasks; i++) {
			int j = sample_descending_order[i][sample_index];
			if (sub_degrees[j] >= 0) items[++n] = j;
		}
		items[0] = n; delete[] sub_degrees;
		int d1 = 0, d2 = 0, d3 = 0;
		int* loads; loads = new int[n_tasks + 1];
		for (int i = 0; i <= n_tasks; i++) loads[i] = sample_ct;
		for (int i = 1; i <= items[0]; i++) {
			if (sample_t[items[i]][sample_index] > sample_ct / 2.0) loads[++d1] -= sample_t[items[i]][sample_index];
			if ((sample_t[items[i]][sample_index] <= sample_ct / 2.0) && (sample_t[items[i]][sample_index] > sample_ct / 3.0)) d2 += 1;
			if (sample_t[items[i]][sample_index] <= sample_ct / 3.0) {
				break;
			}
		}
		for (int i = d1 + 1; i <= items[0]; i++) {
			if ((sample_t[items[i]][sample_index] <= sample_ct / 2.0) && (sample_t[items[i]][sample_index] > sample_ct / 3.0)) {
				for (int j = 1; j <= d1; j++) {
					if (sample_t[items[i]][sample_index] <= loads[j]) {
						loads[j] -= sample_t[items[i]][sample_index];
						d2 -= 1;
						break;
					}
				}
			}
			else {
				break;
			}
		}
		d2 = d2 / 2 + d2 % 2;
		int time_interval = 0, t_sum_temp = 0, d3_temp;
		for (int j = 0; j <= items[0]; j++) {
			if (j >= 1) {
				if ((j < items[0] - 1) && (sample_t[items[j]] == sample_t[items[j + 1]])) {
					continue;
				}
				else if (time_interval < sample_ct - sample_t[items[j]][sample_index]) {
					time_interval = sample_ct - sample_t[items[j]][sample_index];
				}
			}
			if (time_interval > sample_ct / 3.0) {
				break;
			}
			t_sum_temp = 0;
			if (j == 0) { for (int i = 1; i <= items[0]; i++) t_sum_temp += sample_t[items[i]][sample_index]; }
			else {
				for (int i = j + 1; i <= items[0]; i++) {
					if ((sample_t[items[i]][sample_index] > time_interval) && (sample_t[items[i]][sample_index] < sample_ct - time_interval)) t_sum_temp += sample_t[items[i]][sample_index];
					if (sample_t[items[i]][sample_index] <= time_interval) {
						break;
					}
				}
			}
			d3_temp = (int)ceil(t_sum_temp / (sample_ct * 1.0)) - d1 + j - d2;
			d3 = max(d3, d3_temp);
		}
		delete[] items; delete[] loads;
		lb_values.push_back(d1 + d2 + d3);
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_dual_feasible_function_3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		short* sub_degrees = new short[n_tasks + 1];
		for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
		for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
		short* items = new short[n_tasks + 1];
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			int j = sample_descending_order[i][sample_index];
			if (sub_degrees[j] >= 0) items[++n] = j;
		}
		items[0] = n; delete[] sub_degrees;
		short lb = 0, time_interval = 0;
		double task_weight, t_sum_temp;
		for (int k = 0; k < 3; k++) {
			time_interval = 0;
			for (int j = 0; j <= items[0]; j++) {
				if ((j >= 1) && (j < items[0])) {
					if (time_interval == (sample_ct - sample_t[items[j]][sample_index])) continue;
				}
				if (j >= 1) time_interval = sample_ct - sample_t[items[j]][sample_index];
				if (time_interval >= sample_ct / 2.0) {
					break;
				}
				t_sum_temp = 0.0;
				for (int i = 1; i <= list_of_items[0]; i++) {
					task_weight = sample_t[list_of_items[i]][sample_index] / (sample_ct * 1.0);
					if (task_weight >= (sample_ct - time_interval) / (sample_ct * 1.0)) task_weight = 1;
					if (task_weight <= time_interval / (sample_ct * 1.0)) task_weight = 0;
					if ((k >= 1) && (task_weight > time_interval / (sample_ct * 1.0)) && (task_weight < (sample_ct - time_interval) / (sample_ct * 1.0))) {
						if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0)
							task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
					}
					t_sum_temp += task_weight;
				}
				short sub_lb = (int)ceil(t_sum_temp - pow(10, -8));
				lb = max(sub_lb, lb);
			}
		}
		delete[] items;
		lb_values.push_back(lb);
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}
int PointerStochasticALBPILowerBounding::sample_dual_feasible_function_100(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	std::vector<int>lb_values;
	for (int sample_index = 1; sample_index <= sample_number; sample_index++) {
		short* sub_degrees = new short[n_tasks + 1];
		for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
		for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
		short* items = new short[n_tasks + 1];
		short n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			int j = sample_descending_order[i][sample_index];
			if (sub_degrees[j] >= 0) items[++n] = j;
		}
		items[0] = n; delete[] sub_degrees;
		short lb = 0, sub_lb, time_interval = 0;
		double task_weight, t_sum_temp;
		for (int k = 0; k < 50; k++) {
			time_interval = 0;
			for (int j = 0; j <= items[0]; j++) {
				if ((j >= 1) && (j < items[0])) {
					if (time_interval == (sample_ct - sample_t[items[j]][sample_index])) continue;
				}
				if (j >= 1) time_interval = sample_ct - sample_t[items[j]][sample_index];
				if (time_interval >= sample_ct / 2.0) {
					break;
				}
				t_sum_temp = 0.0;
				for (int i = 1; i <= list_of_items[0]; i++) {
					task_weight = sample_t[list_of_items[i]][sample_index] / (sample_ct * 1.0);
					if (task_weight >= (sample_ct - time_interval) / (sample_ct * 1.0)) task_weight = 1;
					if (task_weight <= time_interval / (sample_ct * 1.0)) task_weight = 0;
					if ((k >= 1) && (task_weight > time_interval / (sample_ct * 1.0)) && (task_weight < (sample_ct - time_interval) / (sample_ct * 1.0))) {
						if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0)
							task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
					}
					t_sum_temp += task_weight;
				}
				sub_lb = (int)ceil(t_sum_temp - pow(10, -8));
				lb = max(sub_lb, lb);
			}
		}
		delete[] items;
		lb_values.push_back(lb);
	}
	sort(lb_values.begin(), lb_values.end());
	return lb_values[(int)ceil(alpha_value * lb_values.size()) - 1];
}


StochasticALBPILowerBounding::StochasticALBPILowerBounding(Problem* problem) {
	__EPS = 10E-10;
	StochasticALBProblemI* problem_ = (StochasticALBProblemI*)problem;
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
}
int StochasticALBPILowerBounding::calculate_lb1(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	double t_sum = 0, total_var = 0.0;
	for (int i = 0; i < list_of_items.size(); i++) {
		t_sum += t[list_of_items[i]];
		total_var += variance[list_of_items[i]];
	}
	return (int)ceil((t_sum + z_alpha * sqrt(total_var)) / (double)ct - __EPS);
}
int StochasticALBPILowerBounding::calculate_lb2(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	double lb2_sum = 0;
	for (int i = 0; i < list_of_items.size(); i++) {
		lb2_sum += lb2_values[list_of_items[i]];
	}
	return (int)ceil(lb2_sum - __EPS);
}
int StochasticALBPILowerBounding::calculate_lb3(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	double lb3_sum = 0;
	for (int i = 0; i < list_of_items.size(); i++) {
		lb3_sum += lb3_values[list_of_items[i]];
	}
	return (int)ceil(lb3_sum - __EPS);
}
int StochasticALBPILowerBounding::calculate_lb1_lb2_lb3(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	int lb1, lb2, lb3;
	lb1 = calculate_lb1(list_of_items);
	lb2 = calculate_lb2(list_of_items);
	lb3 = calculate_lb3(list_of_items);
	return max(lb1, max(lb2, lb3));
}
