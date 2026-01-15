#include <stdio.h>
#include <stdlib.h> 
#include <time.h>
#include <assert.h>
#include <memory.h>
#include <math.h>
#include <vector>
#include <string>
#include <iostream>
#include <fstream>
#include <sstream>
#include <windows.h>
#include <random>
#define State_Space 12000000 


#ifndef __BackState__
#define __BackState__
typedef struct BackState {
public:
	int n_stations;
	short ns_lb;
	int previous;
	char open;
	short* assigned_tasks;
	char* assigned_tasks_side;
}BackState;
#endif


#ifndef __BacktrackInformation__
#define __BacktrackInformation__
typedef struct BacktrackInformation {
	~BacktrackInformation() {
		delete[] degrees;
		delete[] rev_degrees;
	}
	int idle_time;
	unsigned int hash_value;
	short* degrees;
	short* rev_degrees;
	char* task_side;
} BacktrackInformation;
#endif

#ifndef __PartialSolution__
#define __PartialSolution__
typedef struct PartialSolution {
public:
	double state_score;
	int n_stations;
	short ns_lb;
	int idle_time;
	int previous;
	char open;
	unsigned int hash_value;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	short* assigned_tasks;
}PartialSolution;
#endif


#ifndef __hash_record__
#define __hash_record__
typedef struct hash_record {
	int state_index;
} hash_record;
#endif


#ifndef __heap_record__
#define __heap_record__
typedef struct heap_record {
	double state_score;
	int state_index;
} heap_record;
#endif


#ifndef __PointerStochasticALBPIBbrbacktrackBaseMemoryBase__
#define __PointerStochasticALBPIBbrbacktrackBaseMemoryBase__
#include "Solution.h"
#include "Algorithm.h"
#include "pointer_StochasticALBPI_bbrbacktrack_heuristic.h"
class PointerStochasticALBPIBbrbacktrackBaseMemoryBase :public SwarmRoot {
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

	BackState* states_;
	heap_record** cbfs_heaps_;
	heap_record* bfs_heap_;
	hash_record* hash_table_;
	int* heap_sizes_;
	int first_state_;
	int last_state_;
	int state_status_;
	char state_space_exceeded_;
	char search_strategy_;
	int beam_time_num_;
	int beam_width_;
	int n_in_hash_table_;
	int selected_station_;

	int ns_ub_;
	char optimality_verified_;
	int num_of_generated_states_;
	int num_of_explored_states_;
	int num_of_stored_states_;
	double hoffman_computing_time_;
	double best_first_computing_time_;
	double breadth_first_computing_time_;
	double beam_search_computing_time_;
	PointerStochasticALBPIBbrbacktrackBaseMemoryBase(PointerStochasticALBPIBase* problem);
	~PointerStochasticALBPIBbrbacktrackBaseMemoryBase();
	void initialize_bbr_memory();
	void free_bbr_memory();
	void store_state(PartialSolution* partial_solution);
	BacktrackInformation* get_partial_solution_information(int state_index);
	int find_or_insert_state(PartialSolution* partial_solution);
	int select_best_state_return_index();
	int delete_min_state(int m);
	void insert_into_hash_table_and_store_state(int m, PartialSolution* partial_solution, int add_to_states);
	void sift_up_state(int m, int k);
	void sift_down_state(int m, int k);
};
#endif


#ifndef __PointerStochasticALBPIBbrbacktrackBase__
#define __PointerStochasticALBPIBbrbacktrackBase__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Selection.h"
#include "pointer_StochasticALBPI_bbrbacktrack_problems.h"
#include "StochasticALBPI_lower_bounding.h"
#include "bin_packing_Bbr.h"
class PointerStochasticALBPIBbrbacktrackBase :public PointerStochasticALBPIBbrbacktrackBaseMemoryBase {
public:
	double max_seconds_;
	int bin_pack_flag_;
	int bin_pack_lb_;
	int max_n_full_loads_;
	char selected_direction;
	PartialSolution* partial_solution;
	RouletteWheelSelection* roulette_wheel_selection_;
	PointerStochasticALBPILowerBounding* lower_bounding_;
	PointerBinPackingBBR* bin_packing_bbr_;

	short* list_of_items;
	short* degrees;
	short* rev_degrees;
	char* task_side;
	short* eligible_tasks;
	short* assigned_tasks;
	int state_index;
	short station;
	double idle_time;
	int previous;
	int n_full_loads;
	unsigned int hash_value;
	double* task_probability;
	double* rev_task_probability;
	double* normalized_task_probability;
	double* rev_normalized_task_probability;
	PointerStochasticALBPIBbrbacktrackBase(PointerStochasticALBPIBase* problem, double max_seconds = 180, int bin_pack_lb = 1, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~PointerStochasticALBPIBbrbacktrackBase();
	void run_beam_search_with_hoffman_initilization(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void run_branch_bound_and_remember(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void beam_search(int ns_ub_copy);
	void best_first_search(int ns_ub_copy);
	void breadth_first_search(int ns_ub_copy);
	void initialize_bbr_strategy();
	void free_bbr_strategy();
	void obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void rev_obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void rev_obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void rev_obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void rev_obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	void rev_obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible, double total_var);
	int check_state(int state_index);
	void update_best_solution(int state_index);
	int check_best_solution();
	void generate_quality_indicators();
};
#endif