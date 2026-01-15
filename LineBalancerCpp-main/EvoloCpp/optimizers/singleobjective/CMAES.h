#ifndef __CMAESUtil__
#define __CMAESUtil__
#include <string>
#include <iostream>
#include <sstream>
#include <math.h>
class CMAESUtil {
public:
	static void tred2(int n, double** V, double* d, double* e);
	static void tql2(int n, double* d, double* e, double** V);
	static int check_eigen_system(int N, double** C, double* diag, double** Q);
	static double hypot(double a, double b);
	static void min_fast_sort(double* x, int* idx, int size);
};
#endif


/*
* Module: Basic covariance matrix adaptation evolution strategy
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
*/
#ifndef __CMAES__
#define __CMAES__
#include <math.h>
#include <random>
#include "Algorithm.h"
#include "Comparator.h"
/*
* Basic covariance matrix adaptation evolution strategy
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Hansen, Nikolaus, and Andreas Ostermeier. 2001.
* "Completely Derandomized Self-Adaptation in Evolution Strategies." Evolutionary Computation 9 (2):159-95.
* doi: 10.1162/106365601750190398.
*/
class CMAES : public SwarmRoot {
private:
	double sigma;
	double* xmean;
	double* xold;
	int mu;
	double* weights;
	double mueff;
	double cc;
	double cs;
	double c1;
	double cmu;
	double damps;
	double* pc;
	double* ps;
	double** B;
	double* diag_d;
	double** C;
	double** invsqrtC;
	int eigeneval;
	double chiN;
	double** arx;
public:
	CMAES(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~CMAES();
	Solution* create_solution(double* x);
	std::vector<Solution*>create_initial_solutions(double** popx);
	void initialization();
	std::vector<Solution*>reproduction();
	void update_distribution();
	void evolve();
};
#endif