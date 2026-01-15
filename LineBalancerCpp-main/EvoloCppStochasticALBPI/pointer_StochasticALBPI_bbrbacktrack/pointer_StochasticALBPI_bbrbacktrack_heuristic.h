#ifndef __PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic__
#define __PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic__
#include "Solution.h"
#include "pointer_StochasticALBPI_bbrbacktrack_problems.h"
#include "StochasticALBPI_lower_bounding.h"
class PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic {
public:
	PointerStochasticALBPIBase* problem_;
	double z_alpha;
	int n_tasks;
	int ct;
	int* t;
	double* variance;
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
	short* rev_degrees;
	char* task_side;
	char* best_tasks_side;
	short* best_tasks;
	short* eligible_tasks;
	short* assigned_tasks;	
	short* task_station;
	short station;
	double min_cost;
	int n_full_loads;
	int max_n_full_loads_;
	char selected_direction;
	double alpha_obj, beta_obj, gamma_obj;
	int ns_ub_;

	PointerStochasticALBPILowerBounding* lower_bounding_;
	PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic(PointerStochasticALBPIBase* problem, int max_n_full_loads = 10000);
	~PointerStochasticALBPIBbrbacktrackBaseHoffmanHeuristic();
	Solution* hoffman();
	Solution* modified_hoffman();
	void obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);
	void obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);
	void rev_obtain_reduced_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);
	void rev_obtain_loads_without_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double cost, double total_var);
};
#endif