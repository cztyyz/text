#define Big_Int 2147483647

#ifndef __SALBPISimpleHeuristic__
#define __SALBPISimpleHeuristic__
#include <SALBPI_problems.h>
#include "PseudoRandom.h"
class SALBPISimpleHeuristic {
public:
	SALBProblemI* problem_;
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
	std::vector<short>root_degrees;
	std::vector<short>rev_root_degrees;
	std::vector<double>lb2_values;
	std::vector<double>lb3_values;
	RouletteWheelSelection* roulette_wheel_selection_;

	int n_stations;
	std::vector<short>degrees;
	std::vector<short>rev_degrees;
	std::vector<short>task_permutation;
	std::vector<short>feasible_task_permutation;
	std::vector<short>task_station;
	std::vector<std::vector<short>>tasks_to_stations;
	std::vector<double>station_time;
	std::vector<double>objectives;

	double alpha, beta, gamma;
	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	SALBPISimpleHeuristic(Problem* problem);
	~SALBPISimpleHeuristic();
	void initialize_decoding();
	void obtain_scores();
	Solution* random_search_heuristic1();
	Solution* random_search_heuristic2();
	Solution* random_task_priority_heuristic();
	Solution* longest_operation_time_heuristic();
	Solution* shortest_operation_time_heuristic();
	Solution* maximum_total_number_of_successors_heuristic();
	Solution* minimum_total_number_of_successors_heuristic();
	Solution* maximum_total_operation_time_of_successors_heuristic();
	Solution* minimum_total_operation_time_of_successors_heuristic();
	Solution* maximum_ranked_positional_weight_heuristic();
	Solution* maximum_average_ranked_positional_weight_heuristic();
	Solution* maximum_weighted_operation_time_and_successors_heuristic();
};
#endif