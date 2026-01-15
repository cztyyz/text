#ifndef __PointerSALBPIHoffmanHeuristic__
#define __PointerSALBPIHoffmanHeuristic__
#include "PseudoRandom.h"
#include "Solution.h"
#include "pointer_SALBPI_bbr_problems.h"
#include "SALBPI_lower_bounding.h"
class PointerSALBPIHoffmanHeuristic {
public:
	PointerALBPIBase* problem_;
	int n_tasks;
	int ct;
	int* t;
	char** imm_precedence_matrix;
	char** all_precedence_matrix;
	short* n_successors;
	short* n_predecessors;
	short** predecessors;
	short** successors;
	char** dominates;
	char** rev_dominates;
	int* positional_weight;
	int* rev_positional_weight;
	int* hash_values;
	double* lb2_values;
	double* lb3_values;
	int* descending_order;
	int* sorted_task_times;

	short* list_of_items;
	short* degrees;
	short* best_tasks;
	short* eligible_tasks;
	short* assigned_tasks;
	short* task_station;
	short station;
	double min_cost;
	int n_full_loads;
	int max_n_full_loads_;
	double alpha_obj, beta_obj, gamma_obj;
	int ns_ub_;

	PointerSALBPILowerBounding* lower_bounding_;
	PointerSALBPIHoffmanHeuristic(PointerALBPIBase* problem, int max_n_full_loads = 10000);
	~PointerSALBPIHoffmanHeuristic();
	Solution* hoffman();
	Solution* modified_hoffman();
	void obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost);
	void obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost);
};
#endif