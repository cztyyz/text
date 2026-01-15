#ifndef __Problem__
#define __Problem__
#include <string>
#include "Solution.h"
class Solution;
class Problem {
private:
	static const int DEFAULT_PRECISSION;
public:
	int number_of_variables_;
	int number_of_objectives_;
	int number_of_constraints_;
	double* lower_bound_;
	double* upper_bound_;
	int* precision_;
	int* length_;
	std::string problem_name_;
	std::string file_path_;
	std::string solution_type_;
	bool optimality_found;
	Solution* g_best_;
	PseudoRandom* random_;

	Problem();
	virtual ~Problem() = 0;
	int get_number_of_variables();
	int get_number_of_objectives();
	int get_number_of_constraints();
	virtual Variable** create_variables();
	virtual Solution* create_solution();
	virtual void evaluate_solution(Solution* solution);
	virtual void evaluate_constraints(Solution* solution);
	virtual bool evaluate_stop_constraints(Solution* solution);
	virtual int get_number_of_bits();
	virtual void remedy_solution(Solution* solution);
	virtual void check_solution(Solution* solution);
	virtual std::string get_name();
};
#endif


#ifndef __FloatProblem__
#define __FloatProblem__
#include <string>
#include "Solution.h"
class Solution;
class FloatProblem :public Problem {
public:
	FloatProblem();
	virtual ~FloatProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __PermutationProblem__
#define __PermutationProblem__
#include <string>
#include "Solution.h"
class Solution;
class PermutationProblem :public Problem {
public:
	PermutationProblem();
	virtual ~PermutationProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	std::string get_name();
};
#endif


#ifndef __IntegerProblem__
#define __IntegerProblem__
#include <string>
#include "Solution.h"
class Solution;
class IntegerProblem :public Problem {
public:
	IntegerProblem();
	virtual ~IntegerProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	void remedy_solution(Solution* solution);
	std::string get_name();
};
#endif


#ifndef __BinaryArrayProblem__
#define __BinaryArrayProblem__
#include <string>
#include "Solution.h"
class Solution;
class BinaryArrayProblem :public Problem {
public:
	BinaryArrayProblem();
	virtual ~BinaryArrayProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	std::string get_name();
};
#endif


#ifndef __RealArrayProblem__
#define __RealArrayProblem__
#include <string>
#include "Solution.h"
class Solution;
class RealArrayProblem :public Problem {
public:
	RealArrayProblem();
	virtual ~RealArrayProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	std::string get_name();
};
#endif


#ifndef __BinaryRealArrayProblem__
#define __BinaryRealArrayProblem__
#include <string>
#include "Solution.h"
class Solution;
class BinaryRealArrayProblem :public Problem {
public:
	BinaryRealArrayProblem();
	virtual ~BinaryRealArrayProblem() = 0;
	Variable** create_variables();
	Solution* create_solution();
	std::string get_name();
};
#endif