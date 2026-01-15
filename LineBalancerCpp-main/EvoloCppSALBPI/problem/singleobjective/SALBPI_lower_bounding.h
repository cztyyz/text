#ifndef __PointerSALBPILowerBounding__
#define __PointerSALBPILowerBounding__
#include "SALBPI_problems.h"
class PointerSALBPILowerBounding {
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
	char reverse_direction;
	double seed;

	PointerSALBPILowerBounding(PointerALBPIBase* problem);
	int calculate_lb1(short* list_of_items);
	int calculate_lb2(short* list_of_items);
	int calculate_lb3(short* list_of_items);
	int calculate_lb1_lb2_lb3(short* list_of_items);
	int calculate_lb6_simplified(short* list_of_items);
	int calculate_lb6(short* list_of_items);
	int calculate_lb7(short* list_of_items);
	int dual_feasible_function_3(short* list_of_items);
	int dual_feasible_function_100(short* list_of_items);
	int lb4OC(short* list_of_items);
	int lb4C(short* list_of_items);
	//int lb4lb6C(int *list_of_items);
	int lb5OC(short* list_of_items);
	int lb5C(short* list_of_items);
	int lb45OC(short* list_of_items);
	int lb8OC(short* list_of_items);
	int lb8C(short* list_of_items);
	int MFTimeO(short* list_of_items);
	int MFTime(short* list_of_items);
	int MFlbO3C(short* list_of_items);
	int MFlbO6C(short* list_of_items);
};
#endif


#ifndef __SALBPILowerBounding__
#define __SALBPILowerBounding__
#include "Problem.h"
#include <SALBPI_problems.h>
class SALBPILowerBounding {
public:
	double __EPS;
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

	SALBPILowerBounding(Problem* problem);
	int calculate_lb1(std::vector<short>list_of_items);
	int calculate_lb2(std::vector<short>list_of_items);
	int calculate_lb3(std::vector<short>list_of_items);
	int calculate_lb1_lb2_lb3(std::vector<short>list_of_items);

	/*
	* Bound LB6 [see bound LB6 in Scholl and Klein 1997]
	* References:
	* [1]Scholl, Armin, and Robert Klein. 1997. "SALOME: A bidirectional branch-and-bound procedure for assembly line balancing."
	* INFORMS Journal on Computing 9 (4):319-34. doi: 10.1287/ijoc.9.4.319.
	*/
	int calculate_lb6(std::vector<short>list_of_items);

	/*
	* Simplified LB6 to strengthen lb2and lb3 with fast speed than the original LB6
	* References:
	* [1]Scholl, Armin, and Robert Klein. 1997. "SALOME: A bidirectional branch-and-bound procedure for assembly line balancing."
	* INFORMS Journal on Computing 9 (4):319-34. doi: 10.1287/ijoc.9.4.319.
	*/
	int calculate_lb6_simplified(std::vector<short>list_of_items);

	/*
	* Bound LB7 [see bound LB7 in Scholl and Klein 1997]
	* References:
	* [1]Scholl, Armin, and Robert Klein. 1997. "SALOME: A bidirectional branch-and-bound procedure for assembly line balancing."
	* INFORMS Journal on Computing 9 (4):319-34. doi: 10.1287/ijoc.9.4.319.
	*/
	int calculate_lb7(std::vector<short>list_of_items);

	/*
	* Dual feasible functions with k as 3 in bin packing lower bounds
	* References:
	* [1]Pereira, Jordi. 2015. "Empirical evaluation of lower bounding methods for the simple assembly line balancing problem."
	* International Journal of Production Research 53 (11):3327-40.doi: 10.1080 / 00207543.2014.980014.
	*/
	int dual_feasible_function_3(std::vector<short>list_of_items);

	/*
	* Dual feasible functions with k as 100 in bin packing lower bounds
	* References:
	* [1]Pereira, Jordi. 2015. "Empirical evaluation of lower bounding methods for the simple assembly line balancing problem."
	* International Journal of Production Research 53 (11):3327-40.doi: 10.1080 / 00207543.2014.980014.
	*/
	int dual_feasible_function_100(std::vector<short>list_of_items);
};
#endif