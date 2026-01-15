#ifndef __ZDT5_H__
#define __ZDT5_H__
#include <math.h>
#include <cmath>
#include "Solution.h"
#include "Problem.h"
class ZDT5 : public BinaryArrayProblem {
private:
	double evalG(Solution* x);
	double evalH(double f, double g);
	double evalV(double);
	double* fx_;
public:
	ZDT5(int number_of_variables = 11);
	void evaluate_solution(Solution* solution);
	virtual ~ZDT5();
};
#endif