#ifndef __PointerStochasticALBPIBase__
#define __PointerStochasticALBPIBase__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include <SALBPI_problems.h>
class PointerStochasticALBPIBase :public PointerALBPIBase {
public:
	char variance_type;
	double alpha_value;
	double z_alpha;
	double* variance;

	PointerStochasticALBPIBase();
	~PointerStochasticALBPIBase();
	void select_search_direction();
	void reverse_precedence();
	void compute_potentially_dominates();
	void compute_lb2_values();
	void compute_lb3_values();
};
#endif


#ifndef __PointerStochasticALBProblemI__
#define __PointerStochasticALBProblemI__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class PointerStochasticALBProblemI :public PointerStochasticALBPIBase {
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

	PointerStochasticALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerStochasticALBProblemI();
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


#ifndef __PointerFloatStochasticALBPI__
#define __PointerFloatStochasticALBPI__
#include <string>
#include "Solution.h"
class PointerFloatStochasticALBPI :public PointerStochasticALBProblemI {
public:
	PointerFloatStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerFloatStochasticALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerPermutationStochasticALBPI__
#define __PointerPermutationStochasticALBPI__
#include <string>
#include "Solution.h"
class PointerPermutationStochasticALBPI :public PointerStochasticALBProblemI {
public:
	PointerPermutationStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerPermutationStochasticALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerAntStochasticALBPI__
#define __PointerAntStochasticALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class PointerAntStochasticALBPI :public PointerStochasticALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;
	PointerAntStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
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


#ifndef __PointerStochasticUALBProblemI__
#define __PointerStochasticUALBProblemI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class PointerStochasticUALBProblemI :public PointerStochasticALBPIBase {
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

	PointerStochasticUALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerStochasticUALBProblemI();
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


#ifndef __PointerFloatStochasticUALBPI__
#define __PointerFloatStochasticUALBPI__
#include <string>
#include "Solution.h"
class PointerFloatStochasticUALBPI :public PointerStochasticUALBProblemI {
public:
	PointerFloatStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerFloatStochasticUALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerPermutationStochasticUALBPI__
#define __PointerPermutationStochasticUALBPI__
#include <string>
#include "Solution.h"
class PointerPermutationStochasticUALBPI :public PointerStochasticUALBProblemI {
public:
	PointerPermutationStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerPermutationStochasticUALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerAntStochasticUALBPI__
#define __PointerAntStochasticUALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class PointerAntStochasticUALBPI :public PointerStochasticUALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	PointerAntStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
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


#ifndef __StochasticALBPIBase__
#define __StochasticALBPIBase__
#include <math.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include "Solution.h"
#include "Problem.h"
#include "Selection.h"
#include <windows.h>
#include <SALBPI_problems.h>
class StochasticALBPIBase :public ALBPIBase {
public:
	char variance_type;
	double alpha_value;
	double z_alpha;	
	std::vector<double>variance;
	
	StochasticALBPIBase();
	~StochasticALBPIBase(); 
	void select_search_direction();
	void reverse_precedence();
	void compute_lb2_values();
	void compute_lb3_values();
	void obtain_low_bound();
};
#endif


#ifndef __StochasticALBProblemI__
#define __StochasticALBProblemI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class StochasticALBProblemI :public StochasticALBPIBase {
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

	StochasticALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~StochasticALBProblemI();
	double ggubfs();
	int randomize(int n);
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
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


#ifndef __FloatStochasticALBPI__
#define __FloatStochasticALBPI__
#include <string>
#include "Solution.h"
class FloatStochasticALBPI :public StochasticALBProblemI {
public:
	FloatStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~FloatStochasticALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationStochasticALBPI__
#define __PermutationStochasticALBPI__
#include <string>
#include "Solution.h"
class PermutationStochasticALBPI :public StochasticALBProblemI {
public:
	PermutationStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PermutationStochasticALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __AntStochasticALBPI__
#define __AntStochasticALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class AntStochasticALBPI :public StochasticALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	AntStochasticALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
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


#ifndef __StochasticUALBProblemI__
#define __StochasticUALBProblemI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class StochasticUALBProblemI :public StochasticALBPIBase {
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

	StochasticUALBProblemI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~StochasticUALBProblemI();
	double ggubfs();
	int randomize(int n);
	void __read_instance_from_file(std::string file_path, std::string filename);
	void input_true_low_bound();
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


#ifndef __FloatStochasticUALBPI__
#define __FloatStochasticUALBPI__
#include <string>
#include "Solution.h"
class FloatStochasticUALBPI :public StochasticUALBProblemI {
public:
	FloatStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~FloatStochasticUALBPI();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationStochasticUALBPI__
#define __PermutationStochasticUALBPI__
#include <string>
#include "Solution.h"
class PermutationStochasticUALBPI :public StochasticUALBProblemI {
public:
	PermutationStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PermutationStochasticUALBPI();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __AntStochasticUALBPI__
#define __AntStochasticUALBPI__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class AntStochasticUALBPI :public StochasticUALBProblemI {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	AntStochasticUALBPI(std::string file_path, std::string filename, int variance_type, double z_alpha);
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