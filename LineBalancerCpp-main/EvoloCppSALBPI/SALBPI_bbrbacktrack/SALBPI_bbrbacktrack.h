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


#ifndef __State__
#define __State__
typedef struct State {
public:
	int n_stations;
	short ns_lb;
	int previous;
	char open;
	std::vector<short>assigned_tasks;
}State;
#endif


#ifndef __BacktrackInformation__
#define __BacktrackInformation__
typedef struct BacktrackInformation {
public:
	double state_score;
	int n_stations;
	short ns_lb;
	int idle_time;
	int previous;
	char open;
	unsigned int hash_value;
	std::vector<short>degrees;
	std::vector<short>assigned_tasks;
}BacktrackInformation;
#endif


#ifndef __hash_record__
#define __hash_record__
typedef struct hash_record {
	int state_index;
} hash_record;
#endif


#ifndef __heap_record_
#define __heap_record__
typedef struct heap_record {
	double state_score;
	int state_index;
} heap_record;
#endif


#ifndef __SALBPIMemoryBase_
#define __SALBPIMemoryBase__
#include <math.h>
#include <vector>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Algorithm.h"
#include <SALBPI_problems.h>
#include <SALBPI_lower_bounding.h>
#include "SALBPI_bbr_heuristic.h"
class SALBPIMemoryBase :public SwarmRoot {
public:
	ALBPIBase* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<std::vector<short>>predecessors;
	std::vector<std::vector<short>>successors;
	std::vector<short>n_successors;
	std::vector<short>n_predecessors;
	std::vector<int>positional_weight;
	std::vector<int>rev_positional_weight;
	std::vector<int>hash_values;
	std::vector<std::vector<char>>dominates;
	std::vector<int>descending_order;
	std::vector<int>sorted_task_times;

	BacktrackInformation partial_solution;
	std::vector<State>states_;
	std::vector<std::vector<heap_record>>cbfs_heaps_;
	std::vector<heap_record>bfs_heap_;
	std::vector<hash_record>hash_table_;
	int first_state_;
	int last_state_;
	int state_status_;
	char state_space_exceeded_;
	char search_strategy_;
	int beam_time_num_;
	int beam_width_;
	int selected_station_;
	int n_in_hash_table_;

	int ns_ub_;
	char optimality_verified_;
	int num_of_generated_states_;
	int num_of_explored_states_;
	int num_of_stored_states_;
	double hoffman_computing_time_;
	double best_first_computing_time_;
	double breadth_first_computing_time_;
	double beam_search_computing_time_;
	SALBPIMemoryBase(ALBPIBase* problem);
	~SALBPIMemoryBase();
	void initialize_bbr_memory();
	void free_bbr_memory();
	void store_state(BacktrackInformation partial_solution);
	BacktrackInformation get_partial_solution_information(int state_index);
	int find_or_insert_state(BacktrackInformation partial_solution);
	int select_best_state_return_index();
	int delete_min_state(int m);
	void insert_into_hash_table_and_store_state(int m, BacktrackInformation partial_solution, int add_to_states);
	void sift_up_state(int m, int k);
	void sift_down_state(int m, int k);
};
#endif


#ifndef __SALBPIBbrbacktrackBase_
#define __SALBPIBbrbacktrackBase__
#include <math.h>
#include <vector>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include <SALBPI_lower_bounding.h>
#include "SALBPI_bbr_heuristic.h"
class SALBPIBbrbacktrackBase :public SALBPIMemoryBase {
public:
	double max_seconds_;
	int max_n_full_loads_;
	SALBPILowerBounding* lower_bounding_;
	RouletteWheelSelection* roulette_wheel_selection_;

	std::vector<short>degrees;
	std::vector<short>eligible_tasks;
	std::vector<short>assigned_tasks;
	std::vector<short>list_of_items;
	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	//int n_stations;
	short station;
	int idle_time;	
	int previous;
	int n_full_loads;
	unsigned int hash_value;	

	SALBPIBbrbacktrackBase(ALBPIBase* problem, double max_seconds = 180, char search_strategy = 1, int beam_width = 1, int max_n_full_loads = 10000);
	~SALBPIBbrbacktrackBase();
	void run_beam_search_with_hoffman_initilization(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void run_branch_bound_and_remember(int ns_ub_copy = -1, int ns_lb_copy = -1);
	void beam_search(int ns_ub_copy);
	void best_first_search(int ns_ub_copy);
	void breadth_first_search(int ns_ub_copy);
	void obtain_heuristic_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	void obtain_reduced_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	void obtain_loads_with_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	void obtain_reduced_loads_with_bounds_without_number_limit(int remaining_time, int start_index, int end_index);
	void obtain_loads_with_bounds_without_number_limit(int remaining_time, int start_index, int end_index);
	int check_state(int state_index);
	void update_best_solution(int state_index);
	int check_best_solution();
};
#endif