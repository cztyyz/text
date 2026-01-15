/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIMPModel__
#define __SALBPIMPModel__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class SALBPIMPModel :public SwarmRoot {
public:
	double max_seconds_;
	SALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	SALBPIMPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __UALBPIMPModel1__
#define __UALBPIMPModel1__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class UALBPIMPModel1 :public SwarmRoot {
public:
	double max_seconds_;
	UALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	UALBPIMPModel1(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __UALBPIMPModel2__
#define __UALBPIMPModel2__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class UALBPIMPModel2 :public SwarmRoot {
public:
	double max_seconds_;
	UALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	UALBPIMPModel2(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __UALBPIMPModel3__
#define __UALBPIMPModel3__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class UALBPIMPModel3 :public SwarmRoot {
public:
	double max_seconds_;
	UALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	UALBPIMPModel3(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Mixed-integer programming model
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __UALBPIMPModel4__
#define __UALBPIMPModel4__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Mixed-integer programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class UALBPIMPModel4 :public SwarmRoot {
public:
	double max_seconds_;
	UALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	UALBPIMPModel4(Problem* problem, double max_seconds = 10);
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
#ifndef __SALBPICPModel__
#define __SALBPICPModel__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Basic constraint programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class SALBPICPModel :public SwarmRoot {
public:
	double max_seconds_;
	SALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	SALBPICPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Improved constraint programming model in Bukchin and Raviv 2018
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPICPModelNew__
#define __SALBPICPModelNew__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Improved constraint programming model in Bukchin and Raviv 2018
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class SALBPICPModelNew :public SwarmRoot {
public:
	double max_seconds_;
	SALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<int>positional_weight;
	std::vector<int>rev_positional_weight;
	std::vector<short>earliest_task_station, latest_task_station;
	std::vector<std::vector<int>>task_distance;
	bool optimality_verified_;
	SALBPICPModelNew(Problem* problem, double max_seconds = 10);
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
#ifndef __UALBPICPModel__
#define __UALBPICPModel__
#include <SALBPI_problems.h>
#include "Solution.h"
#include "Algorithm.h"
/*
* Basic constraint programming model
* References:
* [1] Bukchin, Yossi, and Tal Raviv. 2018. "Constraint programming for solving various assembly line balancing problems."
* Omega 78:57-68. doi: 10.1016/j.omega.2017.06.008.
*/
class UALBPICPModel :public SwarmRoot {
public:
	double max_seconds_;
	UALBProblemI* problem_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	UALBPICPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif