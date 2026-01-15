#define Big_Int 2147483647

#ifndef __StochasticALBPISimpleHeuristic__
#define __StochasticALBPISimpleHeuristic__
#include "PseudoRandom.h"
#include "StochasticALBPI_problems.h"
class StochasticALBPISimpleHeuristic {
public:
	StochasticALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<std::vector<short>>predecessors;
	std::vector<std::vector<short>>successors;
	std::vector<short>n_successors;
	std::vector<short>n_predecessors;
	std::vector<int>positional_weight;
	std::vector<int>rev_positional_weight;
	std::vector<int>hash_values;
	std::vector<short>root_degrees;
	std::vector<short>rev_root_degrees;
	std::vector<double>lb2_values;
	std::vector<double>lb3_values;

	double alpha, beta, gamma;
	int n_stations;
	std::vector<short>degrees;
	std::vector<short>rev_degrees;
	std::vector<short>task_permutation;
	std::vector<short>feasible_task_permutation;
	std::vector<short>task_station;	
	std::vector<std::vector<short>>tasks_to_stations;
	std::vector<double>station_time;
	std::vector<double>objectives;	
	RouletteWheelSelection* roulette_wheel_selection_;

	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	StochasticALBPISimpleHeuristic(Problem* problem);
	~StochasticALBPISimpleHeuristic();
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
	std::vector<int>station_time;
	std::vector<short>task_station;
	std::vector<std::vector<short>>tasks_to_stations;
}BacktrackInformation;
#endif


#ifndef __StochasticALBPIHoffmanHeuristic__
#define __StochasticALBPIHoffmanHeuristic__
#include <StochasticALBPI_Lower_bounding.h>
#include "PseudoRandom.h"
class StochasticALBPIHoffmanHeuristic :StochasticALBPILowerBounding {
public:
	StochasticALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<std::vector<short>>predecessors;
	std::vector<std::vector<short>>successors;
	std::vector<short>n_successors;
	std::vector<short>n_predecessors;
	std::vector<int>positional_weight;
	std::vector<int>rev_positional_weight;
	std::vector<int>hash_values;
	std::vector<short>root_degrees;
	std::vector<short>rev_root_degrees;
	int root_ns_lb;
	RouletteWheelSelection* roulette_wheel_selection_;

	double alpha, beta, gamma;
	double alpha_obj, beta_obj, gamma_obj;
	int n_stations;
	int max_n_full_loads_;
	int n_full_loads;
	std::vector<short>degrees;
	std::vector<std::vector<short>>previous_degrees;
	std::vector<short>assigned_tasks;
	std::vector<short>eligible_task_set;
	std::vector<short>list_of_items;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<short>task_permutation;
	int upper_bound;
	BacktrackInformation best_state;

	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	StochasticALBPIHoffmanHeuristic(Problem* problem);
	~StochasticALBPIHoffmanHeuristic();
	Solution* modified_hoffman();
	Solution* hoffman();
	Solution* hoffman_with_lower_bounds();
	void obtain_reduced_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index);
	void obtain_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index);
	Solution* hoffman_heuristic();
	Solution* hoffman_heuristic_with_lower_bounds();
	void obtain_heuristic_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index);
	Solution* hoffman_heuristic_ACO(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	void obtain_heuristic_ACO_loads_without_bounds_with_number_limit(int remaining_time, double total_var, int start_index, int end_index);
};
#endif