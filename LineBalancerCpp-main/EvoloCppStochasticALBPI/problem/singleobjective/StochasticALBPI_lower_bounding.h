#ifndef __PointerStochasticALBPILowerBounding__
#define __PointerStochasticALBPILowerBounding__
#include "StochasticALBPI_problems.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
class PointerStochasticALBPILowerBounding {
public:
	PointerStochasticALBPIBase* problem_;
	double alpha_value;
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

	int sample_number;
	int sample_ct;
	int** sample_t;
	int** sample_descending_order;
	int** sample_sorted_task_times;
	double** sample_lb2_values;
	double** sample_lb3_values;

	PointerStochasticALBPILowerBounding(PointerStochasticALBPIBase* problem);
	~PointerStochasticALBPILowerBounding();
	int calculate_lb1(short* list_of_items);
	int calculate_lb2(short* list_of_items);
	int calculate_lb3(short* list_of_items);
	int calculate_lb1_lb2_lb3(short* list_of_items);
	int calculate_lb6_simplified(short* list_of_items);
	int calculate_lb6(short* list_of_items);
	int dual_feasible_function_3(short* list_of_items);
	int dual_feasible_function_100(short* list_of_items);

	int sample_calculate_lb1(short* list_of_items);
	int sample_calculate_lb2(short* list_of_items);
	int sample_calculate_lb3(short* list_of_items);
	int sample_calculate_lb1_lb2_lb3(short* list_of_items);
	int sample_calculate_lb6_simplified(short* list_of_items);
	int sample_calculate_lb6(short* list_of_items);
	int sample_dual_feasible_function_3(short* list_of_items);
	int sample_dual_feasible_function_100(short* list_of_items);
};
#endif


#ifndef __StochasticALBPILowerBounding__
#define __StochasticALBPILowerBounding__
#include "Problem.h"
#include "StochasticALBPI_problems.h"
class StochasticALBPILowerBounding {
public:
	double __EPS;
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

	StochasticALBPILowerBounding(Problem* problem);
	int calculate_lb1(std::vector<short>list_of_items);
	int calculate_lb2(std::vector<short>list_of_items);
	int calculate_lb3(std::vector<short>list_of_items);
	int calculate_lb1_lb2_lb3(std::vector<short>list_of_items);	
};
#endif