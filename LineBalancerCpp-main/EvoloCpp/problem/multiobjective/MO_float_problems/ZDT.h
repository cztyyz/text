// ZDT.h
#ifndef __ZDT1_H__
#define __ZDT1_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class ZDT1 : public FloatProblem {
private:
	double evalG(Solution* solution);
	double evalH(double f, double g);
	double* fx_;
public:
	ZDT1(int number_of_variables = 30);
	void evaluate_solution(Solution* solution);
	~ZDT1();
};
#endif


#ifndef __ZDT2_H__
#define __ZDT2_H__
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class ZDT2 : public FloatProblem {
private:
	double evalG(Solution* solution);
	double evalH(double f, double g);
	double* fx_;
public:
	ZDT2(int number_of_variables = 30);
	void evaluate_solution(Solution* solution);
	virtual ~ZDT2();
};
#endif


#ifndef __ZDT3_H__
#define __ZDT3_H__
#include <math.h>
#include <cmath>
#include "Solution.h"
#include "Problem.h"
class ZDT3 : public FloatProblem {
private:
	double evalG(Solution* solution);
	double evalH(double f, double g);
	double* fx_;
	static const double PI;
public:
	ZDT3(int number_of_variables = 30);
	void evaluate_solution(Solution* solution);
	virtual ~ZDT3();
};
#endif


#ifndef __ZDT4_H__
#define __ZDT4_H__
#include <math.h>
#include <cmath>
#include "Solution.h"
#include "Problem.h"
class ZDT4 : public FloatProblem {
private:
	double evalG(Solution* solution);
	double evalH(double f, double g);
	double* fx_;
	static const double PI;
public:
	ZDT4(int number_of_variables = 10);
	void evaluate_solution(Solution* solution);
	virtual ~ZDT4();
};
#endif


#ifndef __ZDT6_H__
#define __ZDT6_H__
#include <math.h>
#include <cmath>
#include "Solution.h"
#include "Problem.h"
class ZDT6 : public FloatProblem {
private:
	double evalG(Solution* solution);
	double evalH(double f, double g);
	double* fx_;
	static const double PI;
public:
	ZDT6(int number_of_variables = 10);
	void evaluate_solution(Solution* solution);
	virtual ~ZDT6();
};
#endif