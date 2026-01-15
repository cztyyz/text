// DTLZ1.h
#ifndef __DTLZ1_H__
#define __DTLZ1_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ1 : public FloatProblem {
public:
	DTLZ1(int number_of_variables = 7, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ1();
private:
	double* fx_;
	double* x_;
	static const double PI;
};
#endif


#ifndef __DTLZ2_H__
#define __DTLZ2_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ2 : public FloatProblem {
public:
	DTLZ2(int number_of_variables = 12, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ2();
private:
	double* fx_;
	double* x_;
	static const double PI;
};
#endif


#ifndef __DTLZ3_H__
#define __DTLZ3_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ3 : public FloatProblem {
public:
	DTLZ3(int number_of_variables = 12, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ3();
private:
	double* fx_;
	double* x_;
	static const double PI;
};
#endif


#ifndef __DTLZ4_H__
#define __DTLZ4_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ4 : public FloatProblem {
public:
	DTLZ4(int number_of_variables = 12, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ4();
private:
	double* fx_;
	double* x_;
	static const double PI;
};
#endif


#ifndef __DTLZ5_H__
#define __DTLZ5_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ5 : public FloatProblem {
public:
	DTLZ5(int number_of_variables = 12, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ5();
private:
	double* fx_;
	double* x_;
	double* theta_;
private:
	static const double PI;
};
#endif


#ifndef __DTLZ6_H__
#define __DTLZ6_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ6 : public FloatProblem {
public:
	DTLZ6(int number_of_variables = 12, int number_of_objectives = 2);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ6();
private:
	double* fx_;
	double* x_;
	double* theta_;
	static const double PI;
};
#endif


#ifndef __DTLZ7_H__
#define __DTLZ7_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class DTLZ7 : public FloatProblem {
public:
	DTLZ7(int number_of_variables = 12, int number_of_objectives = 3);
	void evaluate_solution(Solution* solution);
	virtual ~DTLZ7();
private:
	double* fx_;
	double* x_;
	static const double PI;
};
#endif