#define Big_Int 2147483647
#include "pointer_StochasticALBPI_bbrbacktrack_heuristic.h"

PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic(PointerStochasticALBPIBase* problem, int max_n_full_loads) {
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

	max_n_full_loads_ = max_n_full_loads;
	list_of_items = new short[n_tasks + 1];
	degrees = new short[n_tasks + 1];
	rev_degrees = new short[n_tasks + 1];
	task_side = new char[n_tasks + 1];
	best_tasks_side = new char[n_tasks + 1];
	best_tasks = new short[n_tasks + 1];
	eligible_tasks = new short[(n_tasks + 1) * n_tasks];
	assigned_tasks = new short[n_tasks + 1];	
	task_station = new short[n_tasks + 1];
	lower_bounding_ = new PointerStochasticALBPILowerBounding(problem);
}
PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::~PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic() {
	delete[] list_of_items;
	delete[] degrees;
	delete[] rev_degrees;
	delete[] task_side;
	delete[] best_tasks_side;
	delete[] best_tasks;
	delete[] eligible_tasks;
	delete[] assigned_tasks;	
	delete[] task_station;
	delete lower_bounding_;
}
Solution* PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::hoffman() {
	selected_direction = 1;
	for (int i = 1; i <= n_tasks; i++) {
		degrees[i] = problem_->root_degrees[i];
		rev_degrees[i] = problem_->rev_root_degrees[i];
		task_side[i] = -1;
		best_tasks_side[i] = -1;
	}
	for (int i = 0; i <= n_tasks; i++) {
		best_tasks[i] = -1;
		eligible_tasks[i] = -1;
		assigned_tasks[i] = -1;
		task_station[i] = -1;
	}
	int n_assigned = 0;
	int n_stations = 0;
	station = 0;
	while (n_assigned < n_tasks) {
		int n_eligible = 0;
		if (selected_direction == 1) {
			for (int i = 1; i <= n_tasks; i++) {
				if ((degrees[i] == 0) && (rev_degrees[i] >= 0)) {
					eligible_tasks[++n_eligible] = i;
				}
			}
		}
		else {
			for (int i = n_tasks; i >= 1; i--) {
				if ((rev_degrees[i] == 0) && (degrees[i] >= 0)) {
					eligible_tasks[++n_eligible] = i;
				}
			}
		}
		min_cost = Big_Int;
		best_tasks[0] = 0;
		n_full_loads = 0;
		short ns_lb = 0, n = 0;
		for (int i = 1; i <= n_tasks; i++) {
			if ((degrees[i] >= 0) && (rev_degrees[i] >= 0)) {
				list_of_items[++n] = i;
			}
		}
		list_of_items[0] = n;
		ns_lb = lower_bounding_->calculate_lb1_lb2_lb3(list_of_items) + station;
		if (ns_lb >= ns_ub_) {
			int number_of_variables_ = n_tasks;
			int number_of_objectives_ = 3;
			int number_of_constraints_ = 0;
			Solution* new_solution = new IntegerSolution(number_of_variables_ + 1, number_of_objectives_, number_of_constraints_);
			Variable** variables = new Variable * [number_of_variables_ + 1];
			for (int i = 0; i <= number_of_variables_; i++) {
				variables[i] = new Int(1, number_of_variables_);
			}
			new_solution->variables_ = variables;
			new_solution->survive_time_ = 0;
			new_solution->objectives_[0] = n_tasks + 1;
			for (int i = 1; i <= number_of_variables_; i++) {
				new_solution->set_value(i, task_station[i]);
			}
			return new_solution;
		}
		n_stations += 1;
		station = n_stations;
		if (selected_direction == 1) {
			obtain_loads_without_bounds_with_number_limit(1, ct, 1, n_eligible, ct, 0.0);
		}
		else {
			rev_obtain_loads_without_bounds_with_number_limit(1, ct, 1, n_eligible, ct, 0.0);
		}
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			task_side[best_tasks[ii]] = best_tasks_side[best_tasks[ii]];
			task_station[best_tasks[ii]] = n_stations;
		}
		for (int ii = 1; ii <= best_tasks[0]; ii++) {
			n_assigned += 1;
			int i = best_tasks[ii];
			if (task_side[i] == 1) {
				degrees[i] -= 1;
				for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
					int j = successors[i][task_index];
					degrees[j] -= 1;
				}
			}
			else {
				rev_degrees[i] -= 1;
				for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
					int j = predecessors[i][task_index];
					rev_degrees[j] -= 1;
				}
			}
		}
	}
	int number_of_variables_ = n_tasks;
	int number_of_objectives_ = 3;
	int number_of_constraints_ = 0;
	Solution* new_solution = new IntegerSolution(number_of_variables_ + 1, number_of_objectives_, number_of_constraints_);
	Variable** variables = new Variable * [number_of_variables_ + 1];
	for (int i = 0; i <= number_of_variables_; i++) {
		variables[i] = new Int(1, number_of_variables_);
	}
	new_solution->variables_ = variables;
	new_solution->survive_time_ = 0;
	new_solution->objectives_[0] = n_stations;
	for (int i = 1; i <= number_of_variables_; i++) {
		new_solution->set_value(i, task_station[i]);
	}
	return new_solution;
}
Solution* PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::modified_hoffman() {
	ns_ub_ = n_tasks + 1;
	int n_stations;
	Solution* local_best = NULL;
	for (alpha_obj = 0.000; alpha_obj <= 0.02; alpha_obj += 0.005) {
		for (beta_obj = 0.000; beta_obj <= 0.02; beta_obj += 0.005) {
			for (gamma_obj = 0; gamma_obj <= 0.03; gamma_obj += 0.01) {
				if (ns_ub_ == problem_->root_ns_lb) {
					break;
				}
				Solution* new_solution = hoffman();
				n_stations = (int)new_solution->objectives_[0];
				if (n_stations < ns_ub_) {
					ns_ub_ = n_stations;
					if (local_best != NULL) {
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
void PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			double sub_cost = cost - t[i] - alpha_obj * positional_weight[i] - beta_obj * successors[i][0] + gamma_obj;
			obtain_reduced_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}
void PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 1;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			degrees[i] -= 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] == 0) && (rev_degrees[j] >= 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			double sub_cost = cost - t[i] - alpha_obj * positional_weight[i] - beta_obj * successors[i][0] + gamma_obj;
			obtain_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			degrees[i] += 1;
			for (int task_index = 1; task_index <= successors[i][0]; task_index++) {
				int j = successors[i][task_index];
				degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}
void PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::rev_obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			double sub_cost = cost - t[i] - alpha_obj * rev_positional_weight[i] - beta_obj * predecessors[i][0] + gamma_obj;
			rev_obtain_reduced_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, ii + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}
void PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic::rev_obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var) {
	int full_load = 1;
	for (int ii = start; ii <= n_eligible; ii++) {
		int i = eligible_tasks[ii];
		if (t[i] + z_alpha * sqrt(total_var + variance[i]) <= remaining_time) {
			task_side[i] = 2;
			assigned_tasks[depth] = i;
			int sub_n_eligible = n_eligible;
			full_load = 0;
			rev_degrees[i] -= 1;
			for (int task_index = predecessors[i][0]; task_index >= 1; task_index--) {
				int j = predecessors[i][task_index];
				rev_degrees[j] -= 1;
			}
			for (int j = 1; j <= n_tasks; j++) {
				if ((degrees[j] >= 0) && (rev_degrees[j] == 0)) {
					eligible_tasks[++sub_n_eligible] = j;
				}
			}
			int sub_remaining_time = remaining_time - t[i];
			double sub_var = total_var + variance[i];
			double sub_cost = cost - t[i] - alpha_obj * rev_positional_weight[i] - beta_obj * predecessors[i][0] + gamma_obj;
			rev_obtain_loads_without_bounds_with_number_limit(depth + 1, sub_remaining_time, n_eligible + 1, sub_n_eligible, sub_cost, sub_var);
			assigned_tasks[depth] = -1;
			rev_degrees[i] += 1;
			for (int task_index = 1; task_index <= predecessors[i][0]; task_index++) {
				int j = predecessors[i][task_index];
				rev_degrees[j] += 1;
			}
			task_side[i] = -1;
		}
		if (n_full_loads >= max_n_full_loads_) {
			return;
		}
	}
	if (full_load == 1) {
		n_full_loads += 1;
		if (depth == 1) {
			return;
		}
		if (cost < min_cost) {
			min_cost = cost;
			for (int task_index = 1; task_index <= depth - 1; task_index++) {
				best_tasks[task_index] = assigned_tasks[task_index];
				best_tasks_side[assigned_tasks[task_index]] = task_side[assigned_tasks[task_index]];
			}
			best_tasks[0] = depth - 1;
		}
	}
}