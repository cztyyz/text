// LZ09.h
#ifndef __LZ09_H__
#define __LZ09_H__
#include <vector>
#include <math.h>
#include <cstdlib>
class LZ09 {
private:
	int nvar_;
	int n_obj_;
	int ltype_;
	int dtype_;
	int ptype_;
public:
	LZ09(int nvar, int n_obj, int ptype, int dtype, int ltype);
	void alphaFunction(double* alpha, std::vector<double>* x, int dim, int type);
	double betaFunction(std::vector<double>* x, int type);
	double psfunc2(double x, double t1, int dim, int type, int css);
	double psfunc3(double x, double t1, double t2, int dim, int type);
	void objective(std::vector<double>* x_var, std::vector<double>* y_obj);
};
#endif


#ifndef __LZ09_F1_H__
#define __LZ09_F1_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F1 : public FloatProblem {
public:
	LZ09_F1(int ptype = 21, int dtype = 1, int ltype = 21);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F1();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F2_H__
#define __LZ09_F2_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F2 : public FloatProblem {
public:
	LZ09_F2(int ptype = 21, int dtype = 1, int ltype = 22);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F2();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F3_H__
#define __LZ09_F3_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F3 : public FloatProblem {
public:
	LZ09_F3(int ptype = 21, int dtype = 1, int ltype = 23);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F3();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F4_H__
#define __LZ09_F4_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F4 : public FloatProblem {
public:
	LZ09_F4(int ptype = 21, int dtype = 1, int ltype = 24);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F4();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F5_H__
#define __LZ09_F5_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F5 : public FloatProblem {
public:
	LZ09_F5(int ptype = 21, int dtype = 1, int ltype = 26);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F5();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F6_H__
#define __LZ09_F6_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F6 : public FloatProblem {
public:
	LZ09_F6(int ptype = 31, int dtype = 1, int ltype = 32);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F6();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F7_H__
#define __LZ09_F7_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F7 : public FloatProblem {
public:
	LZ09_F7(int ptype = 21, int dtype = 3, int ltype = 21);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F7();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F8_H__
#define __LZ09_F8_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F8 : public FloatProblem {
public:
	LZ09_F8(int ptype = 21, int dtype = 4, int ltype = 21);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F8();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif


#ifndef __LZ09_F9_H__
#define __LZ09_F9_H__
#include <string>
#include <math.h>
#include "Solution.h"
#include "Problem.h"
class LZ09_F9 : public FloatProblem {
public:
	LZ09_F9(int ptype = 22, int dtype = 1, int ltype = 22);
	void evaluate_solution(Solution* solution);
	virtual ~LZ09_F9();
private:
	LZ09* LZ09_;
	double* fx_;
	double* x_;
};
#endif