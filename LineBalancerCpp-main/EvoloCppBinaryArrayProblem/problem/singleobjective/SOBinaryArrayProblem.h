// SingleObjectiveBinaryArrayProblems.h
#ifndef __OneMax__
#define __OneMax__
#include "Solution.h"
#include "Problem.h"
class OneMax : public BinaryArrayProblem {
public:
	OneMax(int number_of_bits, int number_of_strings = 1);
	~OneMax();
	void evaluate_solution(Solution* solution);
};
#endif