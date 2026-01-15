#ifndef __PointerALBPIIBase__
#define __PointerALBPIIBase__
#include <math.h>
#include "Solution.h"
#include <SALBPI_problems.h>
#include "Selection.h"
#include <windows.h>
class PointerALBPIIBase :public PointerALBPIBase {
public:
	int max_n_stations;
	int root_ct_lb;

	PointerALBPIIBase();
	~PointerALBPIIBase();
};
#endif


#ifndef __PointerSALBProblemII__
#define __PointerSALBProblemII__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class PointerSALBProblemII :public PointerALBPIIBase {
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

	PointerSALBProblemII(std::string file_path, std::string filename);
	~PointerSALBProblemII();
	void __read_instance_from_file(std::string file_path, std::string filename);
	void obtain_low_bound();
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


#ifndef __PointerFloatSALBPII__
#define __PointerFloatSALBPII__
#include <string>
#include "Solution.h"
class PointerFloatSALBPII :public PointerSALBProblemII {
public:
	PointerFloatSALBPII(std::string file_path, std::string filename);
	~PointerFloatSALBPII();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerPermutationSALBPII__
#define __PointerPermutationSALBPII__
#include <string>
#include "Solution.h"
class PointerPermutationSALBPII :public PointerSALBProblemII {
public:
	PointerPermutationSALBPII(std::string file_path, std::string filename);
	~PointerPermutationSALBPII();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PointerAntSALBPII__
#define __PointerAntSALBPII__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class PointerAntSALBPII :public PointerSALBProblemII {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	PointerAntSALBPII(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Solution* create_solution1(Solution* g_best, std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(Solution* g_best, std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	std::string get_name();
};
#endif


#ifndef __ALBPIIBase__
#define __ALBPIIBase__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include <SALBPI_problems.h>
#include "Selection.h"
#include <windows.h>
class ALBPIIBase :public ALBPIBase {
public:
	int max_n_stations;
	int root_ct_lb;

	ALBPIIBase();
	~ALBPIIBase();
};
#endif


#ifndef __SALBProblemII__
#define __SALBProblemII__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
#include "PseudoRandom.h"
class SALBProblemII :public ALBPIIBase {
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

	SALBProblemII(std::string file_path, std::string filename);
	~SALBProblemII();	
	void __read_instance_from_file(std::string file_path, std::string filename);
	void obtain_low_bound();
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


#ifndef __FloatSALBPII__
#define __FloatSALBPII__
#include <string>
#include "Solution.h"
class FloatSALBPII :public SALBProblemII {
public:
	FloatSALBPII(std::string file_path, std::string filename);
	~FloatSALBPII();
	Solution* create_solution();
	Variable** create_variables();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationSALBPII__
#define __PermutationSALBPII__
#include <string>
#include "Solution.h"
class PermutationSALBPII :public SALBProblemII {
public:
	PermutationSALBPII(std::string file_path, std::string filename);
	~PermutationSALBPII();
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	std::string get_name();
};
#endif


#ifndef __AntSALBPII__
#define __AntSALBPII__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class AntSALBPII :public SALBProblemII {
public:
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	std::vector<std::vector<double>>task_station_prob;

	AntSALBPII(std::string file_path, std::string filename);
	void initialize_decoding();
	void probability_decoding1();
	void probability_decoding2();
	void obtain_scores();
	Solution* create_solution1(std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(std::vector<std::vector<double>>task_station_prob_copy);
	Solution* create_solution1(Solution* g_best, std::vector<double>first_task_prob_copy, std::vector<std::vector<double>>task_task_prob_copy);
	Solution* create_solution2(Solution* g_best, std::vector<std::vector<double>>task_station_prob_copy);
	Variable** create_variables();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	void evaluate_solution(Solution* g_best, Solution* solution);
	std::string get_name();
};
#endif