// CEC2005Problem.h
#ifndef __CEC_2005_PROBLEM__
#define __CEC_2005_PROBLEM__
#include "Solution.h"
#include "Problem.h"
#include "Benchmark.h"
#include <math.h>
class CEC2005Problem : public FloatProblem {
private:
	TestFunc* test_function_;
	static const double PI;
public:
	CEC2005Problem(int problem_id, int number_of_variables = 10);
	~CEC2005Problem();
	void evaluate_solution(Solution* solution);
};
#endif