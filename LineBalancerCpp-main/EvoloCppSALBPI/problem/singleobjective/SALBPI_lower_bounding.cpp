#include "SALBPI_lower_bounding.h"

PointerSALBPILowerBounding::PointerSALBPILowerBounding(PointerALBPIBase* problem) {
	problem_ = problem;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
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
	reverse_direction = problem_->reverse_direction;
	seed = problem_->seed;
}
int PointerSALBPILowerBounding::calculate_lb1(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int t_sum = 0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		t_sum += t[list_of_items[i]];
	}
	return (int)ceil((double)t_sum / (ct * 1.0) - pow(10, -8));
}
int PointerSALBPILowerBounding::calculate_lb2(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	double lb2_sum = 0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		lb2_sum += lb2_values[list_of_items[i]];
	}
	return (int)ceil(lb2_sum - pow(10, -8));
}
int PointerSALBPILowerBounding::calculate_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	double lb3_sum = 0;
	for (int i = 1; i <= list_of_items[0]; i++) {
		lb3_sum += lb3_values[list_of_items[i]];
	}
	return (int)ceil(lb3_sum - pow(10, -8));
}
int PointerSALBPILowerBounding::calculate_lb1_lb2_lb3(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int lb1, lb2, lb3;
	lb1 = calculate_lb1(list_of_items);
	lb2 = calculate_lb2(list_of_items);
	lb3 = calculate_lb3(list_of_items);
	return max(lb1, max(lb2, lb3));
}
int PointerSALBPILowerBounding::calculate_lb6_simplified(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	int* loads = new int[n_tasks + 1];
	int  n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n;
	int d1 = 0, d2 = 0, d3 = 0;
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
	delete[] sub_degrees;
	delete[] items;
	delete[] loads;
	return d1 + d2 + d3;
}
int PointerSALBPILowerBounding::calculate_lb6(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	short* sub_degrees = new short[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	int* loads = new int[n_tasks + 1];
	short n = 0;
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;

	for (int i = 1; i <= n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n;
	int d1 = 0, d2 = 0, d3 = 0;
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
	delete[] items;
	delete[] loads;
	delete[] sub_degrees;
	return d1 + d2 + d3;
}
int PointerSALBPILowerBounding::dual_feasible_function_3(short* list_of_items) {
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
				if (time_interval < ct - t[items[j]]) {
					time_interval = ct - t[items[j]];
				}
				else { continue; }
			}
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
int PointerSALBPILowerBounding::dual_feasible_function_100(short* list_of_items) {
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
	for (int k = 0; k < 100; k++) {
		time_interval = 0;
		for (int j = 0; j <= items[0]; j++) {
			if ((j >= 1) && (j < items[0])) {
				if (time_interval < ct - t[items[j]]) {
					time_interval = ct - t[items[j]];
				}
				else { continue; }
			}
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

	std::string output_path = "F:/LB_CLanguage_New";
	output_path.append(".txt");
	FILE* fs;
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%d\t%d\t%d\n", n_tasks, ct, lb);
	fclose(fs);

	delete[] items;
	return lb;
}
int PointerSALBPILowerBounding::calculate_lb7(short* list_of_items) {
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
	int k, lb = 0, currentCT, subCT = 0;
	short sub_lb = calculate_lb1(items); lb = max(sub_lb, lb);
	while (1) {
		currentCT = 0;
		int j = (int)(items[0] / lb); if (items[0] % lb == 0) j -= 1;
		for (int i = 1; i <= j; i++) {
			subCT = 0;
			for (k = 0; k <= i; k++) subCT += t[items[lb * i + 1 - k]];
			if (currentCT < subCT) currentCT = subCT;
		}
		if (currentCT > ct) lb += 1;
		else {
			break;
		}
	}
	delete[] items; return (lb);
}
int PointerSALBPILowerBounding::lb4OC(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, iii, j, temptask, lb = 0, sub_lb = 0;
	double Makespan, subMakespan;
	int* Ei, * Li;
	Ei = new int[n_tasks + 1];
	Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double TotalWeight = 0.0;
	double* Weights;
	Weights = new double[n_tasks + 1];
	double* TotalSuc;
	TotalSuc = new double[n_tasks + 1];
	double* TotalPre;
	TotalPre = new double[n_tasks + 1];
	int* BackwardStation;
	BackwardStation = new int[n_tasks + 1];
	int* ForwardStation;
	ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	short n = 0;
	for (int ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
	items[0] = n; sub_lb = calculate_lb1_lb2_lb3(items); lb = max(sub_lb, lb);
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (int ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (int ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (int ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		n = 0;
		for (int ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (int ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (int ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
	}
	if (1) {
		n = 0;
		for (int ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (int ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (int ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (int ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (int ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (int ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		n = 0;
		for (int ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (int ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (int ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
	}
	if (1) {
		n = 0;
		for (int ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (int ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (int ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	delete Weights; delete TotalSuc; delete TotalPre; delete Ei; delete Li; delete BackwardStation; delete ForwardStation;
	delete[] items;
	return (lb);
}
int PointerSALBPILowerBounding::lb4C(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double* TotalWeight;
	TotalWeight = new double[3];
	double** Weights;
	Weights = new double* [3];
	for (i = 0; i < 3; i++) Weights[i] = new double[n_tasks + 1];
	double** TotalSuc;
	TotalSuc = new double* [3];
	for (i = 0; i < 3; i++) TotalSuc[i] = new double[n_tasks + 1];
	double** TotalPre;
	TotalPre = new double* [3];
	for (i = 0; i < 3; i++) TotalPre[i] = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (k = 0; k < 3; k++) {
		if (k == 0) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0); }
		if (k == 1) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb2_values[list_of_items[i]]; }
		if (k == 2) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb3_values[list_of_items[i]]; }
		for (i = 1; i <= list_of_items[0]; i++) { TotalSuc[k][list_of_items[i]] = 0.0; TotalPre[k][list_of_items[i]] = 0.0; }
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalSuc[k][items[ii]] < TotalSuc[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalSuc[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalSuc[k][list_of_items[i]] < Makespan) TotalSuc[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
				TotalSuc[k][list_of_items[i]] = (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalSuc[ii][list_of_items[i]] < TotalSuc[k][list_of_items[i]]) TotalSuc[ii][list_of_items[i]] = TotalSuc[k][list_of_items[i]];
				}
			}
		}
	}
	for (k = 0; k < 3; k++) {
		short n = 0;
		for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalSuc[k][items[ii]] < TotalSuc[k][items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight[k] = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight[k] += Weights[k][items[ii]];
			subMakespan = TotalWeight[k] + TotalSuc[k][items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0.0;
			for (ii = 1; ii < i; ii++) {
				if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = 1; ii < i; ii++) {
				if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalPre[k][items[ii]] < TotalPre[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalPre[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalPre[k][list_of_items[i]] < Makespan) TotalPre[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
				TotalPre[k][list_of_items[i]] = (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalPre[ii][list_of_items[i]] < TotalPre[k][list_of_items[i]]) TotalPre[ii][list_of_items[i]] = TotalPre[k][list_of_items[i]];
				}
			}
		}
	}
	for (k = 0; k < 3; k++) {
		short n = 0;
		for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalPre[k][items[ii]] < TotalPre[k][items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight[k] = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight[k] += Weights[k][items[ii]];
			subMakespan = TotalWeight[k] + TotalPre[k][items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	for (k = 0; k < 3; k++) { delete Weights[k]; delete TotalSuc[k]; delete TotalPre[k]; }
	delete Weights; delete TotalSuc; delete TotalPre; delete Ei; delete Li; delete BackwardStation; delete ForwardStation; delete[] items; delete TotalWeight;
	return (lb);
}
int PointerSALBPILowerBounding::lb5OC(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, temptask, lb = 0, sub_lb = 0;
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	//n = 0;
	//for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
	//items[0] = n; sub_lb = calculate_lb1_lb2_lb3(items); lb = max(sub_lb, lb);
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		sub_lb = Ei[list_of_items[i]] + Li[list_of_items[i]] - 1; lb = max(sub_lb, lb);
	}
	delete Weights; delete TotalSuc; delete TotalPre; delete Ei; delete Li; delete BackwardStation; delete ForwardStation; delete[] items;
	return (lb);
}
int PointerSALBPILowerBounding::lb5C(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double* TotalWeight; TotalWeight = new double[3];
	double** Weights; Weights = new double* [3]; for (i = 0; i < 3; i++) Weights[i] = new double[n_tasks + 1];
	double** TotalSuc; TotalSuc = new double* [3]; for (i = 0; i < 3; i++) TotalSuc[i] = new double[n_tasks + 1];
	double** TotalPre; TotalPre = new double* [3]; for (i = 0; i < 3; i++) TotalPre[i] = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (k = 0; k < 3; k++) {
		if (k == 0) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0); }
		if (k == 1) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb2_values[list_of_items[i]]; }
		if (k == 2) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb3_values[list_of_items[i]]; }
		for (i = 1; i <= list_of_items[0]; i++) { TotalSuc[k][list_of_items[i]] = 0.0; TotalPre[k][list_of_items[i]] = 0.0; }
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalSuc[k][items[ii]] < TotalSuc[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalSuc[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalSuc[k][list_of_items[i]] < Makespan) TotalSuc[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
				TotalSuc[k][list_of_items[i]] = (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalSuc[ii][list_of_items[i]] < TotalSuc[k][list_of_items[i]]) TotalSuc[ii][list_of_items[i]] = TotalSuc[k][list_of_items[i]];
				}
			}
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalSuc[k][list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8));
			if (((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0.0;
			for (ii = 1; ii < i; ii++) {
				if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = 1; ii < i; ii++) {
				if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalPre[k][items[ii]] < TotalPre[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalPre[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalPre[k][list_of_items[i]] < Makespan) TotalPre[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
				TotalPre[k][list_of_items[i]] = (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalPre[ii][list_of_items[i]] < TotalPre[k][list_of_items[i]]) TotalPre[ii][list_of_items[i]] = TotalPre[k][list_of_items[i]];
				}
			}
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalPre[k][list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8));
			if (((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		sub_lb = Ei[list_of_items[i]] + Li[list_of_items[i]] - 1; lb = max(sub_lb, lb);
	}
	for (k = 0; k < 3; k++) { delete Weights[k]; delete TotalSuc[k]; delete TotalPre[k]; }
	delete Weights; delete TotalSuc; delete TotalPre; delete Ei; delete Li; delete BackwardStation; delete ForwardStation; delete[] items; delete TotalWeight;
	return (lb);
}
int PointerSALBPILowerBounding::lb45OC(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, temptask, lb = 0, sub_lb = 0;
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	short n = 0;
	for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
	items[0] = n; sub_lb = calculate_lb1_lb2_lb3(items); lb = max(sub_lb, lb);
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	if (1) {
		n = 0;
		for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	if (1) {
		n = 0;
		for (ii = 1; ii <= list_of_items[0]; ii++) items[++n] = list_of_items[ii];
		items[0] = n;
		for (ii = 1; ii < items[0]; ii++) {
			for (iii = ii + 1; iii <= items[0]; iii++) {
				if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
					temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		sub_lb = (int)ceil(Makespan - pow(10, -8)); lb = max(sub_lb, lb);
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		sub_lb = Ei[list_of_items[i]] + Li[list_of_items[i]] - 1; lb = max(sub_lb, lb);
	}
	delete Weights; delete TotalSuc; delete TotalPre; delete Ei; delete Li; delete BackwardStation; delete ForwardStation; delete[] items;
	return (lb);
}
int PointerSALBPILowerBounding::lb8OC(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	delete Weights; delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation; delete[] items;
	int m1, m2, wronglb = 0;
	short* sub_list_of_items = new short[n_tasks + 1];
	while (1) {
		wronglb = 0;
		for (m1 = 1; m1 <= lb; m1++) {
			for (m2 = m1; m2 <= lb; m2++) {
				short n = 0;
				for (i = 1; i <= list_of_items[0]; i++) {
					if ((Ei[list_of_items[i]] >= m1) && (lb + 1 - Li[list_of_items[i]] <= m2))
						sub_list_of_items[++n] = list_of_items[i];
				}
				sub_list_of_items[0] = n;
				if (n <= 1) continue;
				if (calculate_lb1_lb2_lb3(sub_list_of_items) > m2 - m1 + 1) {
					wronglb = 1;
					break;
				}
			}
			if (wronglb == 1) {
				break;
			}
		}
		if (wronglb == 1) lb += 1;
		else {
			break;
		}
	}
	delete Ei; delete Li; delete sub_list_of_items;
	return (lb);
}
int PointerSALBPILowerBounding::lb8C(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double* TotalWeight; TotalWeight = new double[3];
	double** Weights; Weights = new double* [3]; for (i = 0; i < 3; i++) Weights[i] = new double[n_tasks + 1];
	double** TotalSuc; TotalSuc = new double* [3]; for (i = 0; i < 3; i++) TotalSuc[i] = new double[n_tasks + 1];
	double** TotalPre; TotalPre = new double* [3]; for (i = 0; i < 3; i++) TotalPre[i] = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (k = 0; k < 3; k++) {
		if (k == 0) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0); }
		if (k == 1) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb2_values[list_of_items[i]]; }
		if (k == 2) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb3_values[list_of_items[i]]; }
		for (i = 1; i <= list_of_items[0]; i++) { TotalSuc[k][list_of_items[i]] = 0.0; TotalPre[k][list_of_items[i]] = 0.0; }
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalSuc[k][items[ii]] < TotalSuc[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalSuc[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalSuc[k][list_of_items[i]] < Makespan) TotalSuc[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
				TotalSuc[k][list_of_items[i]] = (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalSuc[ii][list_of_items[i]] < TotalSuc[k][list_of_items[i]]) TotalSuc[ii][list_of_items[i]] = TotalSuc[k][list_of_items[i]];
				}
			}
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalSuc[k][list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8));
			if (((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0.0;
			for (ii = 1; ii < i; ii++) {
				if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = 1; ii < i; ii++) {
				if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalPre[k][items[ii]] < TotalPre[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalPre[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalPre[k][list_of_items[i]] < Makespan) TotalPre[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
				TotalPre[k][list_of_items[i]] = (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalPre[ii][list_of_items[i]] < TotalPre[k][list_of_items[i]]) TotalPre[ii][list_of_items[i]] = TotalPre[k][list_of_items[i]];
				}
			}
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalPre[k][list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8));
			if (((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (k = 0; k < 3; k++) { delete Weights[k]; delete TotalSuc[k]; delete TotalPre[k]; }
	delete Weights; delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation; delete[] items; delete TotalWeight;
	int m1, m2, wronglb = 0;
	short* sub_list_of_items = new short[n_tasks + 1];
	while (1) {
		wronglb = 0;
		for (m1 = 1; m1 <= lb; m1++) {
			for (m2 = m1; m2 <= lb; m2++) {
				short n = 0;
				for (i = 1; i <= list_of_items[0]; i++) {
					if ((Ei[list_of_items[i]] >= m1) && (lb + 1 - Li[list_of_items[i]] <= m2))
						sub_list_of_items[++n] = list_of_items[i];
				}
				sub_list_of_items[0] = n;
				if (n <= 1) continue;
				if (calculate_lb1_lb2_lb3(sub_list_of_items) > m2 - m1 + 1) {
					wronglb = 1;
					break;
				}
			}
			if (wronglb == 1) {
				break;
			}
		}
		if (wronglb == 1) lb += 1;
		else {
			break;
		}
	}
	delete Ei; delete Li; delete sub_list_of_items;
	return (lb);
}
int PointerSALBPILowerBounding::MFTimeO(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	delete Weights; delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation;

	int* SN;
	SN = new int[n_tasks + 1];
	for (i = 0; i <= n_tasks; i++) SN[i] = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		for (j = 1; j <= list_of_items[0]; j++) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) SN[i] = SN[i] + 1; }
	}
	for (i = 0; i <= list_of_items[0]; i++) items[i] = list_of_items[i];
	int ChangeTask;
	for (i = 1; i < items[0]; i++) {
		for (j = i + 1; j <= items[0]; j++) {
			if ((Li[items[i]] < Li[items[j]]) || ((Li[items[i]] == Li[items[j]]) && (Ei[items[i]] > Ei[items[j]])) || ((Ei[items[i]] == Ei[items[j]]) && (Li[items[i]] == Li[items[j]]) && (SN[items[i]] < SN[items[j]]))) {
				ChangeTask = items[i]; items[i] = items[j]; items[j] = ChangeTask;
			}
		}
	}
	int subTime, Toassign, stopwhi = 1; int* loads; loads = new int[n_tasks + 1];
	while (1) {
		stopwhi = 1;
		for (i = 1; i <= lb; i++) loads[i] = ct;
		for (i = 1; i <= items[0]; i++) {
			subTime = t[items[i]];
			for (k = Ei[items[i]]; k <= lb + 1 - Li[items[i]]; k++) {
				if (subTime > 0) {
					Toassign = loads[k]; if (Toassign > subTime) Toassign = subTime;
					loads[k] = loads[k] - Toassign;
					subTime = subTime - Toassign;
				}
				else {
					break;
				}
			}
			if (subTime > 0) {
				lb += 1;
				stopwhi = 0;
				break;
			}
		}
		if (stopwhi) {
			break;
		}
	}
	delete Ei; delete Li; delete SN; delete[] items; delete[] loads;
	return (lb);
}
int PointerSALBPILowerBounding::MFTime(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double* TotalWeight; TotalWeight = new double[3];
	double** Weights; Weights = new double* [3]; for (i = 0; i < 3; i++) Weights[i] = new double[n_tasks + 1];
	double** TotalSuc; TotalSuc = new double* [3]; for (i = 0; i < 3; i++) TotalSuc[i] = new double[n_tasks + 1];
	double** TotalPre; TotalPre = new double* [3]; for (i = 0; i < 3; i++) TotalPre[i] = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (k = 0; k < 3; k++) {
		if (k == 0) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0); }
		if (k == 1) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb2_values[list_of_items[i]]; }
		if (k == 2) { for (i = 1; i <= list_of_items[0]; i++) Weights[k][list_of_items[i]] = lb3_values[list_of_items[i]]; }
		for (i = 1; i <= list_of_items[0]; i++) { TotalSuc[k][list_of_items[i]] = 0.0; TotalPre[k][list_of_items[i]] = 0.0; }
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = i + 1; ii <= list_of_items[0]; ii++) {
					if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalSuc[k][list_of_items[i]] < TotalWeight[k]) TotalSuc[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = i + 1; ii <= list_of_items[0]; ii++) {
				if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalSuc[k][items[ii]] < TotalSuc[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalSuc[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalSuc[k][list_of_items[i]] < Makespan) TotalSuc[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
				TotalSuc[k][list_of_items[i]] = (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalSuc[ii][list_of_items[i]] < TotalSuc[k][list_of_items[i]]) TotalSuc[ii][list_of_items[i]] = TotalSuc[k][list_of_items[i]];
				}
			}
			if ((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalSuc[k][list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalSuc[k][list_of_items[i]] - pow(10, -8));
			if (((TotalSuc[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalSuc[k][list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		for (k = 0; k < 3; k++) {
			TotalWeight[k] = 0.0;
			for (ii = 1; ii < i; ii++) {
				if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += Weights[k][list_of_items[ii]];
			}
			if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			if (k == 0) {
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb2_values[list_of_items[ii]];
				}
				if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight[k]) - TotalWeight[k] > 0.0)) TotalWeight[k] -= 1 / 2.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
				TotalWeight[k] = 0.0;
				for (ii = 1; ii < i; ii++) {
					if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight[k] += lb3_values[list_of_items[ii]];
				}
				if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight[k] -= 1 / 3.0;
				if (TotalPre[k][list_of_items[i]] < TotalWeight[k]) TotalPre[k][list_of_items[i]] = TotalWeight[k];
			}
			short n = 0;
			for (ii = 1; ii < i; ii++) {
				if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
				//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			}
			items[0] = n;
			if (n > 1) {
				for (ii = 1; ii < items[0]; ii++) {
					for (iii = ii + 1; iii <= items[0]; iii++) {
						if (TotalPre[k][items[ii]] < TotalPre[k][items[iii]]) {
							temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
						}
					}
				}
			}
			TotalWeight[k] = 0.0; Makespan = 0.0;
			for (ii = 1; ii <= items[0]; ii++) {
				TotalWeight[k] += Weights[k][items[ii]];
				subMakespan = TotalWeight[k] + TotalPre[k][items[ii]];
				if (Makespan < subMakespan) Makespan = subMakespan;
			}
			if (TotalPre[k][list_of_items[i]] < Makespan) TotalPre[k][list_of_items[i]] = Makespan;
		}
		for (k = 0; k < 3; k++) {
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
				TotalPre[k][list_of_items[i]] = (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
				for (ii = 0; ii < 3; ii++) {
					if (k == ii) continue;
					if (TotalPre[ii][list_of_items[i]] < TotalPre[k][list_of_items[i]]) TotalPre[ii][list_of_items[i]] = TotalPre[k][list_of_items[i]];
				}
			}
			if ((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] <= (int)ceil(TotalPre[k][list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[k][list_of_items[i]] + TotalPre[k][list_of_items[i]] - pow(10, -8));
			if (((TotalPre[k][list_of_items[i]] + Weights[k][list_of_items[i]] > ceil(TotalPre[k][list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[k][list_of_items[i]] - pow(10, -8));
		}
	}
	for (k = 0; k < 3; k++) { delete Weights[k]; delete TotalSuc[k]; delete TotalPre[k]; }
	delete Weights; delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation; delete TotalWeight;

	int* SN; SN = new int[n_tasks + 1]; for (i = 0; i <= n_tasks; i++) SN[i] = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		for (j = 1; j <= list_of_items[0]; j++) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) SN[i] = SN[i] + 1; }
	}
	for (i = 0; i <= list_of_items[0]; i++) items[i] = list_of_items[i];
	int ChangeTask;
	for (i = 1; i < items[0]; i++) {
		for (j = i + 1; j <= items[0]; j++) {
			if ((Li[items[i]] < Li[items[j]]) || ((Li[items[i]] == Li[items[j]]) && (Ei[items[i]] > Ei[items[j]])) || ((Ei[items[i]] == Ei[items[j]]) && (Li[items[i]] == Li[items[j]]) && (SN[items[i]] < SN[items[j]]))) {
				ChangeTask = items[i]; items[i] = items[j]; items[j] = ChangeTask;
			}
		}
	}
	int subTime, Toassign, stopwhi = 1; int* loads; loads = new int[n_tasks + 1];
	while (1) {
		stopwhi = 1;
		for (i = 1; i <= lb; i++) loads[i] = ct;
		for (i = 1; i <= items[0]; i++) {
			subTime = t[items[i]];
			for (k = Ei[items[i]]; k <= lb + 1 - Li[items[i]]; k++) {
				if (subTime > 0) {
					Toassign = loads[k]; if (Toassign > subTime) Toassign = subTime;
					loads[k] = loads[k] - Toassign;
					subTime = subTime - Toassign;
				}
				else {
					break;
				}
			}
			if (subTime > 0) {
				lb += 1;
				stopwhi = 0;
				break;
			}
		}
		if (stopwhi) {
			break;
		}
	}
	delete Ei; delete Li; delete SN; delete[] items; delete[] loads;
	return (lb);
}
int PointerSALBPILowerBounding::MFlbO3C(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double task_weight, TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation;

	int* SN; SN = new int[n_tasks + 1]; for (i = 0; i <= n_tasks; i++) SN[i] = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		for (j = 1; j <= list_of_items[0]; j++) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) SN[i] = SN[i] + 1; }
	}
	for (i = 0; i <= list_of_items[0]; i++) items[i] = list_of_items[i];
	int ChangeTask;
	for (i = 1; i < items[0]; i++) {
		for (j = i + 1; j <= items[0]; j++) {
			if ((Li[items[i]] < Li[items[j]]) || ((Li[items[i]] == Li[items[j]]) && (Ei[items[i]] > Ei[items[j]])) || ((Ei[items[i]] == Ei[items[j]]) && (Li[items[i]] == Li[items[j]]) && (SN[items[i]] < SN[items[j]]))) {
				ChangeTask = items[i]; items[i] = items[j]; items[j] = ChangeTask;
			}
		}
	}
	int stopwhi = 1;
	double Toassign, para = 0.0, * loads;
	loads = new double[n_tasks + 1];
	for (k = 0; k < 3; k++) {
		if (k == 0) { for (i = 1; i <= list_of_items[0]; i++) Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0); }
		if (k == 1) { for (i = 1; i <= list_of_items[0]; i++) Weights[list_of_items[i]] = lb2_values[list_of_items[i]]; }
		if (k == 2) { for (i = 1; i <= list_of_items[0]; i++) Weights[list_of_items[i]] = lb3_values[list_of_items[i]]; }
		while (1) {
			stopwhi = 1;
			for (i = 0; i <= lb; i++) loads[i] = 1.0;
			for (i = 1; i <= items[0]; i++) {
				task_weight = Weights[items[i]];
				for (int n = Ei[items[i]]; n <= lb + 1 - Li[items[i]]; n++) {
					if (task_weight > pow(10, -8)) {
						Toassign = loads[n]; if (Toassign > task_weight) Toassign = task_weight;
						loads[n] = loads[n] - Toassign;
						task_weight = task_weight - Toassign;
					}
					else {
						break;
					}
				}
				if (task_weight > pow(10, -8)) {
					lb += 1;
					stopwhi = 0;
					break;
				}
			}
			if (stopwhi) {
				break;
			}
		}
	}
	delete Weights; delete Ei; delete Li; delete SN; delete[] items; delete[] loads;
	return (lb);
}
int PointerSALBPILowerBounding::MFlbO6C(short* list_of_items) {
	if (list_of_items[0] == 0) return 0;
	int i, ii, iii, j, k, temptask, lb = 0, sub_lb = 0;
	sub_lb = calculate_lb1_lb2_lb3(list_of_items); lb = max(sub_lb, lb);
	double Makespan, subMakespan;
	int* Ei, * Li; Ei = new int[n_tasks + 1]; Li = new int[n_tasks + 1];
	short* items = new short[n_tasks + 1];
	double task_weight, TotalWeight = 0.0;
	double* Weights; Weights = new double[n_tasks + 1];
	double* TotalSuc; TotalSuc = new double[n_tasks + 1]; double* TotalPre; TotalPre = new double[n_tasks + 1];
	int* BackwardStation; BackwardStation = new int[n_tasks + 1]; int* ForwardStation; ForwardStation = new int[n_tasks + 1];
	int Backward, Forward = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		Backward = 0; Forward = 0;
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 0) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) Backward = 1; }
			if (Backward == 1) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 0) { if (imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) Forward = 1; }
			if (Forward == 1) {
				break;
			}
		}
		for (j = i + 1; j <= list_of_items[0]; j++) {
			if (Backward == 1) { if ((imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Backward = 0; }
			if (Backward == 0) {
				break;
			}
		}
		for (j = 1; j < i; j++) {
			if (Forward == 1) { if ((imm_precedence_matrix[list_of_items[j]][list_of_items[i]] == 1) && (t[list_of_items[i]] + t[list_of_items[j]] <= ct)) Forward = 0; }
			if (Forward == 0) {
				break;
			}
		}
		BackwardStation[list_of_items[i]] = Backward;	ForwardStation[list_of_items[i]] = Forward;
	}
	for (i = 1; i <= list_of_items[0]; i++) { Ei[list_of_items[i]] = 0; Li[list_of_items[i]] = 0; }
	for (i = 1; i <= list_of_items[0]; i++) {
		Weights[list_of_items[i]] = t[list_of_items[i]] / (ct * 1.0);
		TotalSuc[list_of_items[i]] = 0.0; TotalPre[list_of_items[i]] = 0.0;
	}
	for (i = list_of_items[0]; i >= 1; i--) {
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalSuc[list_of_items[i]] < TotalWeight) TotalSuc[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = i + 1; ii <= list_of_items[0]; ii++) {
			if (imm_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[i]][list_of_items[ii]] == 1) items[++n] = list_of_items[ii];
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalSuc[items[ii]] < TotalSuc[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalSuc[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalSuc[list_of_items[i]] < Makespan) TotalSuc[list_of_items[i]] = Makespan;
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]] - pow(10, -8))) || (BackwardStation[list_of_items[i]] == 1)) {
			TotalSuc[list_of_items[i]] = (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalSuc[list_of_items[i]])) && (Li[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalSuc[list_of_items[i]] - pow(10, -8));
		if (((TotalSuc[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalSuc[list_of_items[i]])) || (BackwardStation[list_of_items[i]] == 1)) && (Li[list_of_items[i]] < 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8)))) Li[list_of_items[i]] = 1 + (int)ceil(TotalSuc[list_of_items[i]] - pow(10, -8));
	}
	for (i = 1; i <= list_of_items[0]; i++) {
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += Weights[list_of_items[ii]];
		}
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb2_values[list_of_items[ii]];
		}
		if (!(lb2_values[list_of_items[i]] >= 1 / 2.0) && !(ceil(TotalWeight) - TotalWeight > 0.0)) TotalWeight -= 1 / 2.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		TotalWeight = 0.0;
		for (ii = 1; ii < i; ii++) {
			if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) TotalWeight += lb3_values[list_of_items[ii]];
		}
		if (!(lb3_values[list_of_items[i]] >= 2 / 3.0)) TotalWeight -= 1 / 3.0;
		if (TotalPre[list_of_items[i]] < TotalWeight) TotalPre[list_of_items[i]] = TotalWeight;
		short n = 0;
		for (ii = 1; ii < i; ii++) {
			if (imm_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];
			//if (all_precedence_matrix[list_of_items[ii]][list_of_items[i]] == 1) items[++n] = list_of_items[ii];				
		}
		items[0] = n;
		if (n > 1) {
			for (ii = 1; ii < items[0]; ii++) {
				for (iii = ii + 1; iii <= items[0]; iii++) {
					if (TotalPre[items[ii]] < TotalPre[items[iii]]) {
						temptask = items[ii]; items[ii] = items[iii]; items[iii] = temptask;
					}
				}
			}
		}
		TotalWeight = 0.0; Makespan = 0.0;
		for (ii = 1; ii <= items[0]; ii++) {
			TotalWeight += Weights[items[ii]];
			subMakespan = TotalWeight + TotalPre[items[ii]];
			if (Makespan < subMakespan) Makespan = subMakespan;
		}
		if (TotalPre[list_of_items[i]] < Makespan) TotalPre[list_of_items[i]] = Makespan;
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]] - pow(10, -8))) || (ForwardStation[list_of_items[i]] == 1)) {
			TotalPre[list_of_items[i]] = (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
		}
		if ((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] <= (int)ceil(TotalPre[list_of_items[i]])) && (Ei[list_of_items[i]] < ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = (int)ceil(Weights[list_of_items[i]] + TotalPre[list_of_items[i]] - pow(10, -8));
		if (((TotalPre[list_of_items[i]] + Weights[list_of_items[i]] > ceil(TotalPre[list_of_items[i]])) || (ForwardStation[list_of_items[i]] == 1)) && (Ei[list_of_items[i]] < 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8)))) Ei[list_of_items[i]] = 1 + (int)ceil(TotalPre[list_of_items[i]] - pow(10, -8));
	}
	delete TotalSuc; delete TotalPre; delete BackwardStation; delete ForwardStation;

	int* SN; SN = new int[n_tasks + 1]; for (i = 0; i <= n_tasks; i++) SN[i] = 0;
	for (i = 1; i <= list_of_items[0]; i++) {
		for (j = 1; j <= list_of_items[0]; j++) { if (imm_precedence_matrix[list_of_items[i]][list_of_items[j]] == 1) SN[i] = SN[i] + 1; }
	}
	for (i = 0; i <= list_of_items[0]; i++) items[i] = list_of_items[i];
	int ChangeTask;
	for (i = 1; i < items[0]; i++) {
		for (j = i + 1; j <= items[0]; j++) {
			if ((Li[items[i]] < Li[items[j]]) || ((Li[items[i]] == Li[items[j]]) && (Ei[items[i]] > Ei[items[j]])) || ((Ei[items[i]] == Ei[items[j]]) && (Li[items[i]] == Li[items[j]]) && (SN[items[i]] < SN[items[j]]))) {
				ChangeTask = items[i]; items[i] = items[j]; items[j] = ChangeTask;
			}
		}
	}
	short* sub_degrees = new short[n_tasks + 1];
	for (int i = 1; i <= n_tasks; i++) sub_degrees[i] = -1;
	for (int i = 1; i <= list_of_items[0]; i++) sub_degrees[list_of_items[i]] = 0;
	items = new short[n_tasks + 1];
	short n = 0;
	for (i = 1; i <= n_tasks; i++) {
		j = descending_order[i];
		if (sub_degrees[j] >= 0) items[++n] = j;
	}
	items[0] = n; delete[] sub_degrees;
	int time_interval = 0, stopwhi = 1;
	double Toassign, para = 0.0, * loads; loads = new double[n_tasks + 1];
	for (k = 0; k < 2; k++) {
		time_interval = 0;
		for (j = 0; j <= items[0]; j++) {
			if ((j >= 1) && (j < items[0])) {
				if (time_interval == (ct - t[items[j]])) continue;
			}
			if (j >= 1) time_interval = ct - t[items[j]];
			if (time_interval >= ct / 2.0) {
				break;
			}
			for (i = 1; i <= items[0]; i++) {
				task_weight = t[items[i]] / (ct * 1.0);
				if (task_weight >= (ct - time_interval) / (ct * 1.0)) task_weight = 1;
				if (task_weight <= time_interval / (ct * 1.0)) task_weight = 0;
				if ((k >= 1) && (task_weight > time_interval / (ct * 1.0)) && (task_weight < (ct - time_interval) / (ct * 1.0))) {
					if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0)
						task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
				}
				Weights[items[i]] = task_weight;
			}
			if (k == 2) {
				int d1 = 0, d2 = 0;
				int* loads; loads = new int[n_tasks + 1];
				for (i = 0; i <= n_tasks; i++) loads[i] = ct;
				for (i = 1; i <= items[0]; i++) Weights[list_of_items[i]] = 0.0;
				for (i = 1; i <= items[0]; i++) {
					if (t[items[i]] > ct / 2.0) { loads[++d1] -= t[items[i]]; Weights[items[i]] = 1.0; }
					if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) { d2 += 1; Weights[items[i]] = 0.5; }
					if (t[items[i]] <= ct / 3.0) {
						break;
					}
				}
				for (i = d1 + 1; i <= items[0]; i++) {
					if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
						for (j = 1; j <= d1; j++) {
							if (t[items[i]] <= loads[j]) {
								loads[j] -= t[items[i]];
								Weights[items[i]] = 0.0;
								d2 -= 1;
								break;
							}
						}
					}
					else {
						break;
					}
				}
				delete[] loads;
			}
			while (1) {
				stopwhi = 1;
				for (i = 0; i <= lb; i++) loads[i] = 1.0;
				for (i = 1; i <= items[0]; i++) {
					task_weight = Weights[items[i]];
					for (n = Ei[items[i]]; n <= lb + 1 - Li[items[i]]; n++) {
						if (task_weight > pow(10, -8)) {
							Toassign = loads[n]; if (Toassign > task_weight) Toassign = task_weight;
							loads[n] = loads[n] - Toassign;
							task_weight = task_weight - Toassign;
						}
						else {
							break;
						}
					}
					if (task_weight > pow(10, -8)) {
						lb += 1;
						stopwhi = 0;
						break;
					}
				}
				if (stopwhi) {
					break;
				}
			}
			if (k == 2) {
				break;
			}
		}
	}
	delete Weights; delete Ei; delete Li; delete SN; delete[] items; delete[] items; delete[] loads;
	return (lb);
}


SALBPILowerBounding::SALBPILowerBounding(Problem* problem) {
	__EPS = 10E-10;
	SALBProblemI* problem_ = (SALBProblemI*)problem;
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
}
int SALBPILowerBounding::calculate_lb1(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	int t_sum = 0;
	for (int i = 0; i < list_of_items.size(); i++) {
		t_sum += t[list_of_items[i]];
	}
	return (int)ceil((double)t_sum / (ct * 1.0) - __EPS);
}
int SALBPILowerBounding::calculate_lb2(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	double lb2_sum = 0;
	for (int i = 0; i < list_of_items.size(); i++) {
		lb2_sum += lb2_values[list_of_items[i]];
	}
	return (int)ceil(lb2_sum - __EPS);
}
int SALBPILowerBounding::calculate_lb3(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	double lb3_sum = 0;
	for (int i = 0; i < list_of_items.size(); i++) {
		lb3_sum += lb3_values[list_of_items[i]];
	}
	return (int)ceil(lb3_sum - __EPS);
}
int SALBPILowerBounding::calculate_lb1_lb2_lb3(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	int lb1, lb2, lb3;
	lb1 = calculate_lb1(list_of_items);
	lb2 = calculate_lb2(list_of_items);
	lb3 = calculate_lb3(list_of_items);
	return max(lb1, max(lb2, lb3));
}
int SALBPILowerBounding::calculate_lb6(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	int d1 = 0, d2 = 0, d3 = 0;
	std::vector<int>sub_degrees(n_tasks, -1);
	for (int i = 0; i < list_of_items.size(); i++) {
		sub_degrees[list_of_items[i]] = 0;
	}
	std::vector<int>items;
	for (int i = 0; i < n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) {
			items.push_back(j);
		}
	}
	sub_degrees.clear();
	std::vector<int>partial_solutions(list_of_items.size(), ct);
	for (int i = 0; i < items.size(); i++) {
		if (t[items[i]] > ct / 2.0) {
			partial_solutions[d1] -= t[items[i]];
			d1 += 1;
		}
		else if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			d2 += 1;
		}
		else if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1; i < items.size(); i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 0; j < d1; j++) {
				if (t[items[i]] <= partial_solutions[j]) {
					partial_solutions[j] -= t[items[i]];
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
	for (int j = 0; j < items.size(); j++) {
		if (j >= 1) {
			if ((j < items.size()) && (t[items[j - 1]] == t[items[j]])) {
				continue;
			}
			else if (time_interval < ct - t[items[j - 1]]) {
				time_interval = ct - t[items[j - 1]];
			}
		}
		if (time_interval > ct / 3.0) {
			break;
		}
		t_sum_temp = 0;
		if (j == 0) {
			for (int i = 0; i < items.size(); i++) {
				t_sum_temp += t[items[i]];
			}
		}
		else {
			for (int i = j; i < items.size(); i++) {
				if ((t[items[i]] > time_interval) && (t[items[i]] < ct - time_interval)) {
					t_sum_temp += t[items[i]];
				}
				if (t[items[i]] <= time_interval) {
					break;
				}
			}

		}
		d3_temp = (int)ceil(t_sum_temp / (ct * 1.0)) + j - d1 - d2;
		d3 = max(d3, d3_temp);
	}
	return d1 + d2 + d3;
}
int SALBPILowerBounding::calculate_lb6_simplified(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	int d1 = 0, d2 = 0, d3 = 0;
	std::vector<int>sub_degrees(n_tasks, -1);
	for (int i = 0; i < list_of_items.size(); i++) {
		sub_degrees[list_of_items[i]] = 0;
	}
	std::vector<int>items;
	for (int i = 0; i < n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) {
			items.push_back(j);
		}
	}
	sub_degrees.clear();
	std::vector<int>partial_solutions(list_of_items.size(), ct);
	for (int i = 0; i < items.size(); i++) {
		if (t[items[i]] > ct / 2.0) {
			partial_solutions[d1] -= t[items[i]];
			d1 += 1;
		}
		else if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			d2 += 1;
		}
		else if (t[items[i]] <= ct / 3.0) {
			break;
		}
	}
	for (int i = d1; i < items.size(); i++) {
		if ((t[items[i]] <= ct / 2.0) && (t[items[i]] > ct / 3.0)) {
			for (int j = 0; j < d1; j++) {
				if (t[items[i]] <= partial_solutions[j]) {
					partial_solutions[j] -= t[items[i]];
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
	return d1 + d2 + d3;
}
int SALBPILowerBounding::calculate_lb7(std::vector<short>list_of_items) {
	int k, lb;
	lb = calculate_lb1(list_of_items);
	std::vector<int>sub_degrees(n_tasks, -1);
	for (int i = 0; i < list_of_items.size(); i++) {
		sub_degrees[list_of_items[i]] = 0;
	}
	std::vector<int>items;
	for (int i = 0; i < n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) {
			items.push_back(j);
		}
	}
	sub_degrees.clear();
	int sub_ct, sum_t;
	while (1) {
		sub_ct = 0;
		for (k = 1; k <= (int)floor((items.size() - 1) / (lb * 1.0)); k++) {
			sum_t = 0;
			for (int i = 0; i <= k; i++) {
				sum_t += t[items[lb * k - i]];
			}
			sub_ct = max(sub_ct, sum_t);
		}
		if (sub_ct > ct) {
			lb += 1;
		}
		else {
			break;
		}
	}
	return (lb);
}
int SALBPILowerBounding::dual_feasible_function_3(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	std::vector<int>sub_degrees(n_tasks, -1);
	for (int i = 0; i < list_of_items.size(); i++) {
		sub_degrees[list_of_items[i]] = 0;
	}
	std::vector<int>items;
	for (int i = 0; i < n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) {
			items.push_back(j);
		}
	}
	sub_degrees.clear();
	short lb = 0, sub_lb, time_interval = 0;
	double task_weight, t_sum_temp;
	for (int k = 0; k < 3; k++) {
		time_interval = 0;
		for (int j = 0; j < items.size(); j++) {
			if (j >= 1) {
				if (time_interval < ct - t[items[j - 1]]) {
					time_interval = ct - t[items[j - 1]];
				}
				else {
					continue;
				}
			}
			if (time_interval >= ct / 2.0) {
				break;
			}
			t_sum_temp = 0.0;
			for (int i = 0; i < items.size(); i++) {
				task_weight = t[items[i]] / (ct * 1.0);
				if (task_weight >= (ct - time_interval) / (ct * 1.0)) {
					task_weight = 1;
				}
				else if (task_weight <= time_interval / (ct * 1.0)) {
					task_weight = 0;
				}
				if ((k >= 1) && (task_weight > time_interval / (ct * 1.0)) && (task_weight < (ct - time_interval) / (ct * 1.0))) {
					if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0) {
						task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
					}
				}
				t_sum_temp += task_weight;
			}
			sub_lb = (int)ceil(t_sum_temp - __EPS);
			lb = max(lb, sub_lb);
		}
	}
	return lb;
}
int SALBPILowerBounding::dual_feasible_function_100(std::vector<short>list_of_items) {
	if (list_of_items.size() == 0) {
		return 0;
	}
	std::vector<int>sub_degrees(n_tasks, -1);
	for (int i = 0; i < list_of_items.size(); i++) {
		sub_degrees[list_of_items[i]] = 0;
	}
	std::vector<int>items;
	for (int i = 0; i < n_tasks; i++) {
		int j = descending_order[i];
		if (sub_degrees[j] >= 0) {
			items.push_back(j);
		}
	}
	sub_degrees.clear();
	short lb = 0, sub_lb, time_interval = 0;
	double task_weight, t_sum_temp;
	for (int k = 0; k < 100; k++) {
		time_interval = 0;
		for (int j = 0; j < items.size(); j++) {
			if (j >= 1) {
				if (time_interval < ct - t[items[j - 1]]) {
					time_interval = ct - t[items[j - 1]];
				}
				else {
					continue;
				}
			}
			if (time_interval >= ct / 2.0) {
				break;
			}
			t_sum_temp = 0.0;
			for (int i = 0; i < items.size(); i++) {
				task_weight = t[items[i]] / (ct * 1.0);
				if (task_weight >= (ct - time_interval) / (ct * 1.0)) {
					task_weight = 1;
				}
				else if (task_weight <= time_interval / (ct * 1.0)) {
					task_weight = 0;
				}
				if ((k >= 1) && (task_weight > time_interval / (ct * 1.0)) && (task_weight < (ct - time_interval) / (ct * 1.0))) {
					if (task_weight * (k + 1) - (int)(task_weight * (k + 1)) > 0.0) {
						task_weight = floor(task_weight * (k + 1)) / (k * 1.0);
					}
				}
				t_sum_temp += task_weight;
			}
			sub_lb = (int)ceil(t_sum_temp - __EPS);
			lb = max(lb, sub_lb);
		}
	}
	return lb;
}