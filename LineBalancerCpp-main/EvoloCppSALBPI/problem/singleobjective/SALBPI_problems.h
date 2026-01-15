#define Hash_Size 200000033

#ifndef __PointerALBPIBase__
#define __PointerALBPIBase__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
class PointerALBPIBase :public Problem {
public:
	std::string filename_;
	int n_tasks;
	int ct;
	double order_strength;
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
	short* root_degrees;
	short* rev_root_degrees;
	double seed;
	int search_direction;
	int reverse_direction;
	int root_ns_lb;

	double* task_probability;
	double* rev_task_probability;
	double* normalized_task_probability;
	double* rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	PointerALBPIBase();
	~PointerALBPIBase();
	double ggubfs();
	int randomize(int n);
	virtual void close_precedence();
	virtual void select_search_direction();
	virtual void reverse_precedence();
	virtual void find_successors();
	virtual void compute_potentially_dominates();
	virtual void compute_lb2_values();
	virtual void compute_lb3_values();
	virtual void compute_positional_weights();
	virtual void compute_descending_order();
};
#endif


#ifndef __PointerSALBProblemI__
#define __PointerSALBProblemI__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class PointerSALBProblemI :public PointerALBPIBase {
public:
	double alpha, beta, gamma;
	int n_stations;
	short* degrees;
	short* rev_degrees;
	short* task_permutation;
	short* feasible_task_permutation;
	short* task_station;
	short** tasks_to_stations;
	double* station_time;
	double* objectives;
	RouletteWheelSelection* roulette_wheel_selection_;

	PointerSALBProblemI(std::string file_path, std::string filename);
	~PointerSALBProblemI();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void obtain_low_bound();
	void input_true_low_bound();
	void initialize_decoding();
	void decoding1();
	void decoding2();
	void decoding3();
	void random_decoding1();
	void random_decoding2();
	void heuristic_decoding();
	void ranked_positional_weight_heuristic_decoding();
	void obtain_scores();
	Solution* create_evaluate_random_solution();
	Solution* create_evaluate_heuristic_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_solution();
	Solution* create_evaluate_random_integer_solution();
	Solution* create_evaluate_heuristic_integer_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	std::string get_name();
};
#endif


#ifndef __PointerFloatSALBPI__
#define __PointerFloatSALBPI__
#include <string>
#include "Solution.h"
class PointerFloatSALBPI :public PointerSALBProblemI {
public:
	PointerFloatSALBPI(std::string file_path, std::string filename);
	~PointerFloatSALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerPermutationSALBPI__
#define __PointerPermutationSALBPI__
#include <string>
#include "Solution.h"
class PointerPermutationSALBPI :public PointerSALBProblemI {
public:
	PointerPermutationSALBPI(std::string file_path, std::string filename);
	~PointerPermutationSALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerAntSALBPI__
#define __PointerAntSALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class PointerAntSALBPI :public PointerSALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	PointerAntSALBPI(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerUALBProblemI__
#define __PointerUALBProblemI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class PointerUALBProblemI :public PointerALBPIBase {
public:
	double alpha, beta, gamma;
	int n_stations;
	short* degrees;
	short* rev_degrees;
	short* task_permutation;
	short* feasible_task_permutation;
	short* real_task_permutation;
	char* task_side;
	short* task_station;
	short** tasks_to_stations;
	double* station_time;
	double* objectives;
	RouletteWheelSelection* roulette_wheel_selection_;

	PointerUALBProblemI(std::string file_path, std::string filename);
	~PointerUALBProblemI();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void obtain_low_bound();
	void input_true_low_bound();
	void initialize_decoding();
	void decoding1();
	void decoding2();
	void decoding3();
	void random_decoding1();
	void random_decoding2();
	void heuristic_decoding();
	void ranked_positional_weight_heuristic_decoding();
	void obtain_scores();
	Solution* create_evaluate_random_solution();
	Solution* create_evaluate_heuristic_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_solution();
	Solution* create_evaluate_random_integer_solution();
	Solution* create_evaluate_heuristic_integer_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	std::string get_name();
};
#endif


#ifndef __PointerFloatUALBPI__
#define __PointerFloatUALBPI__
#include <string>
#include "Solution.h"
class PointerFloatUALBPI :public PointerUALBProblemI {
public:
	PointerFloatUALBPI(std::string file_path, std::string filename);
	~PointerFloatUALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerPermutationUALBPI__
#define __PointerPermutationUALBPI__
#include <string>
#include "Solution.h"
class PointerPermutationUALBPI :public PointerUALBProblemI {
public:
	PointerPermutationUALBPI(std::string file_path, std::string filename);
	~PointerPermutationUALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerAntUALBPI__
#define __PointerAntUALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class PointerAntUALBPI :public PointerUALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	PointerAntUALBPI(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __ALBPIBase__
#define __ALBPIBase__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
class ALBPIBase :public Problem {
public:
	std::string filename_;
	int n_tasks;
	int ct;
	double order_strength;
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
	double seed;
	int search_direction;
	int reverse_direction;
	int root_ns_lb;	

	std::vector<double>task_probability;
	std::vector<double>rev_task_probability;
	std::vector<double>normalized_task_probability;
	std::vector<double>rev_normalized_task_probability;
	std::vector<int>task_select_set;
	std::vector<double>task_select_probability;

	ALBPIBase();
	~ALBPIBase();
	double ggubfs();
	int randomize(int n);
	virtual void close_precedence();
	virtual void select_search_direction();
	virtual void reverse_precedence();
	virtual void find_successors();
	virtual void compute_lb2_values();
	virtual void compute_lb3_values();
	virtual void compute_positional_weights();
	virtual void compute_potentially_dominates();
	virtual void compute_descending_order();
};
#endif


#ifndef __SALBProblemI__
#define __SALBProblemI__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class SALBProblemI :public ALBPIBase {
public:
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

	SALBProblemI(std::string file_path, std::string filename);
	~SALBProblemI();		
	void __read_instance_from_file(std::string file_path, std::string filename);
	void obtain_low_bound();
	void input_true_low_bound();
	void initialize_decoding();
	void decoding1();
	void decoding2();
	void decoding3();
	void random_decoding1();
	void random_decoding2();
	void heuristic_decoding();
	void ranked_positional_weight_heuristic_decoding();
	void obtain_scores();
	Solution* create_evaluate_random_solution();
	Solution* create_evaluate_heuristic_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_solution();
	Solution* create_evaluate_random_integer_solution();
	Solution* create_evaluate_heuristic_integer_solution();
	Solution* create_evaluate_ranked_positional_weight_heuristic_integer_solution();
	std::string get_name();
};
#endif


#ifndef __FloatSALBPI__
#define __FloatSALBPI__
#include <string>
#include "Solution.h"
class FloatSALBPI :public SALBProblemI {
public:
	FloatSALBPI(std::string file_path, std::string filename);
	~FloatSALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationSALBPI__
#define __PermutationSALBPI__
#include <string>
#include "Solution.h"
class PermutationSALBPI :public SALBProblemI {
public:
	PermutationSALBPI(std::string file_path, std::string filename);
	~PermutationSALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __AntSALBPI__
#define __AntSALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class AntSALBPI :public SALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;
	AntSALBPI(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __UALBProblemI__
#define __UALBProblemI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class UALBProblemI :public ALBPIBase {
public:
	double alpha, beta, gamma;
	int n_stations;
	std::vector<short>degrees;
	std::vector<short>rev_degrees;
	std::vector<short>task_permutation;
	std::vector<short>feasible_task_permutation;
	std::vector<short>real_task_permutation;
	std::vector<short>task_side;
	std::vector<short>task_station;	
	std::vector<std::vector<short>>tasks_to_stations;
	std::vector<double>station_time;
	std::vector<double>objectives;
	RouletteWheelSelection* roulette_wheel_selection_;

	UALBProblemI(std::string file_path, std::string filename);
	~UALBProblemI();
	void obtain_low_bound();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void initialize_decoding();
	void decoding1();
	void decoding2();
	void decoding3();
	void random_decoding1();
	void random_decoding2();
	void heuristic_decoding();
	void obtain_scores();
	Solution* create_evaluate_random_solution();
	Solution* create_evaluate_heuristic_solution();
	Solution* create_evaluate_random_integer_solution();
	Solution* create_evaluate_heuristic_integer_solution();
	std::string get_name();
};
#endif


#ifndef __FloatUALBPI__
#define __FloatUALBPI__
#include <string>
#include "Solution.h"
class FloatUALBPI :public UALBProblemI {
public:
	FloatUALBPI(std::string file_path, std::string filename);
	~FloatUALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationUALBPI__
#define __PermutationUALBPI__
#include <string>
#include "Solution.h"
class PermutationUALBPI :public UALBProblemI {
public:
	PermutationUALBPI(std::string file_path, std::string filename);
	~PermutationUALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __AntUALBPI__
#define __AntUALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class AntUALBPI :public UALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	AntUALBPI(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif