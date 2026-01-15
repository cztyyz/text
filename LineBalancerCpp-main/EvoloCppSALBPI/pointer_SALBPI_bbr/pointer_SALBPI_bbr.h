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


#ifndef __PartialSolution__
#define __PartialSolution__
typedef struct PartialSolution {
public:
	char open;
	double state_score;
	int n_stations;
	short ns_lb;
	int idle_time;
	int previous;
	unsigned int hash_value;
	short* degrees;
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


#ifndef __PointerSALBPIMemoryBase__
#define __PointerSALBPIMemoryBase__
#include "Solution.h"
#include "Algorithm.h"
#include "pointer_SALBPI_bbr_heuristic.h"
class PointerSALBPIMemoryBase :public SwarmRoot {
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

	PartialSolution* states_;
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
	PointerSALBPIMemoryBase(Problem* problem);
	~PointerSALBPIMemoryBase();
	void initialize_bbr_memory();
	void free_bbr_memory();
	void store_state(PartialSolution* partial_solution);
	int find_or_insert_state(PartialSolution* partial_solution);
	bool memory_based_maximal_load_rule(PartialSolution partial_solution);
	bool memory_based_maximal_load_rule(PartialSolution* partial_solution);
	bool memory_based_extended_Jackson_rule(PartialSolution partial_solution);
	bool memory_based_extended_Jackson_rule(PartialSolution* partial_solution);
	int select_best_state_return_index();
	int delete_min_state(int m);
	void insert_into_hash_table_and_store_state(int m, PartialSolution* partial_solution, int add_to_states);
	void sift_up_state(int m, int k);
	void sift_down_state(int m, int k);
};
#endif


#ifndef __PointerSALBPIBbrBase__
#define __PointerSALBPIBbrBase__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Selection.h"
#include "pointer_SALBPI_bbr_problems.h"
#include "SALBPI_lower_bounding.h"
#include "bin_packing_Bbr.h"
class PointerSALBPIBbrBase :public PointerSALBPIMemoryBase {
public:
	double max_seconds_;
	int bin_pack_flag_;
	int bin_pack_lb_;
	int max_n_full_loads_;
	PartialSolution* partial_solution;
	RouletteWheelSelection* roulette_wheel_selection_;
	PointerSALBPILowerBounding* lower_bounding_;
	PointerBinPackingBBR* bin_packing_bbr_;

	short* list_of_items;
	short* degrees;
	short* eligible_tasks;
	short* assigned_tasks;
	int state_index;
	short station;
	int idle_time;
	int previous;
	int n_full_loads;
	unsigned int hash_value;
	double* task_probability;
	double* normalized_task_probability;
	PointerSALBPIBbrBase(Problem* problem, double max_seconds = 180, int bin_pack_lb = 1, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~PointerSALBPIBbrBase();
	void beam_search(int ns_ub_copy);
	void best_first_search(int ns_ub_copy);
	void breadth_first_search(int ns_ub_copy);
	void initialize_bbr_strategy();
	void free_bbr_strategy();
	void obtain_heuristic_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible);
	void obtain_reduced_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible);
	void obtain_loads_with_bounds_with_number_limit(int depth, int remaining_time, int start, int n_eligible);
	void obtain_reduced_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible);
	void obtain_loads_with_bounds_without_number_limit(int depth, int remaining_time, int start, int n_eligible);
	int check_state(int state_index);
	void update_best_solution(int state_index);
	int check_best_solution();
};
#endif


#ifndef __PointerSALBPIBbr__
#define __PointerSALBPIBbr__
class PointerSALBPIBbr :public PointerSALBPIBbrBase {
public:
	PointerSALBPIBbr(Problem* problem, double max_seconds = 180, int bin_pack_lb = 1, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~PointerSALBPIBbr();
	void run_branch_bound_and_remember(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void run();
};
#endif


#ifndef __PointerSALBPIBS__
#define __PointerSALBPIBS__
class PointerSALBPIBS :public PointerSALBPIBbrBase {
public:
	PointerSALBPIBS(Problem* problem, double max_seconds = 180, int bin_pack_lb = 1, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~PointerSALBPIBS();
	void run_beam_search(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void run_beam_search_with_hoffman_initilization(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void run();
};
#endif