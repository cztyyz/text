#include <vector>
#include <random>

#ifndef __FullState__
#define __FullState__
class FullState {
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
};
#endif


#ifndef __SALBPIHoffmanHeuristic__
#define __SALBPIHoffmanHeuristic__
#include "Solution.h"
#include <SALBPI_problems.h>
#include <SALBPI_lower_bounding.h>
#include "PseudoRandom.h"
class SALBPIHoffmanHeuristic {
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

	double alpha, beta, gamma;
	double alpha_obj, beta_obj, gamma_obj;
	int n_stations;
	int n_full_loads;
	int max_n_full_loads_;

	std::vector<short>degrees;
	std::vector<std::vector<short>>previous_degrees;
	std::vector<short>assigned_tasks;
	std::vector<short>eligible_task_set;
	std::vector<short>list_of_items;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<short>task_permutation;
	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	int ns_ub_;

	FullState best_state_;
	RouletteWheelSelection* roulette_wheel_selection_;
	SALBPILowerBounding* lower_bounding_;
	SALBPIHoffmanHeuristic(Problem* problem, int max_n_full_loads = 10000);
	~SALBPIHoffmanHeuristic();
	Solution* hoffman();
	Solution* hoffman_with_lower_bounds();
	Solution* modified_hoffman();
	void obtain_reduced_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	void obtain_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	Solution* hoffman_heuristic();
	Solution* hoffman_heuristic_with_lower_bounds();
	void obtain_heuristic_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
	Solution* hoffman_heuristic_ACO(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	void obtain_heuristic_ACO_loads_without_bounds_with_number_limit(int remaining_time, int start_index, int end_index);
};
#endif