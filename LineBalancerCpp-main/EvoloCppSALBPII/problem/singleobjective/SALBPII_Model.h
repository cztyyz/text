/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIIMPModel__
#define __SALBPIIMPModel__
#include "Solution.h"
#include "Algorithm.h"
#include "SALBPII_problems.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class SALBPIIMPModel :public SwarmRoot {
public:
	double max_seconds_;
	SALBProblemII* problem_;
	int n_tasks;
	int max_n_stations;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	SALBPIIMPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Basic constraint programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIICPModel__
#define __SALBPIICPModel__
#include "Solution.h"
#include "Algorithm.h"
#include "SALBPII_problems.h"
/*
* Basic constraint programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class SALBPIICPModel :public SwarmRoot {
public:
	double max_seconds_;
	SALBProblemII* problem_;
	int n_tasks;
	int max_n_stations;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	SALBPIICPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif