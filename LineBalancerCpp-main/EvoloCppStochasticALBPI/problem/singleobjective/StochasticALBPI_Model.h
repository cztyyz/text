/*
* Module: Linear approach for chance-constrained model of stochastic assembly line balancing problem
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticALBPIMPModelLinearApproach__
#define __StochasticALBPIMPModelLinearApproach__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Linear approach for chance-constrained model of stochastic assembly line balancing problem
* References:
* [1] Ağpak, Kürşad, and Hadi Gökçen. 2007. "A chance-constrained approach to stochastic line balancing problem."
* European Journal of Operational Research 180 (3):1098-115. doi: http://dx.doi.org/10.1016/j.ejor.2006.04.042.
*/
class StochasticALBPIMPModelLinearApproach :public SwarmRoot {
public:
	double max_seconds_;
	StochasticALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	StochasticALBPIMPModelLinearApproach(Problem* problem,double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Pure linear transformation for chance-constrained model of stochastic assembly line balancing problem
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticALBPIMPModelPureLinearTransformation__
#define __StochasticALBPIMPModelPureLinearTransformation__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Pure linear transformation for chance-constrained model of stochastic assembly line balancing problem
* References:
* [1] Ağpak, Kürşad, and Hadi Gökçen. 2007. "A chance-constrained approach to stochastic line balancing problem."
* European Journal of Operational Research 180 (3):1098-115. doi: http://dx.doi.org/10.1016/j.ejor.2006.04.042.
*/
class StochasticALBPIMPModelPureLinearTransformation :public SwarmRoot {
public:
	double max_seconds_;
	StochasticALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	StochasticALBPIMPModelPureLinearTransformation(Problem* problem, double max_seconds = 10);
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
#ifndef __StochasticUALBPIMPModelLinearApproach__
#define __StochasticUALBPIMPModelLinearApproach__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Linear approach for chance-constrained model of stochastic U-shaped assembly line balancing problem
* References:
* [1] Ağpak, Kürşad, and Hadi Gökçen. 2007. "A chance-constrained approach to stochastic line balancing problem."
* European Journal of Operational Research 180 (3):1098-115. doi: http://dx.doi.org/10.1016/j.ejor.2006.04.042.
*/
class StochasticUALBPIMPModelLinearApproach :public SwarmRoot {
public:
	double max_seconds_;
	StochasticUALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	StochasticUALBPIMPModelLinearApproach(Problem* problem, double max_seconds = 10);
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
#ifndef __StochasticUALBPIMPModelPureLinearTransformation__
#define __StochasticUALBPIMPModelPureLinearTransformation__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Pure linear transformation for chance-constrained model of stochastic U-shaped assembly line balancing problem
* References:
* [1] Ağpak, Kürşad, and Hadi Gökçen. 2007. "A chance-constrained approach to stochastic line balancing problem."
* European Journal of Operational Research 180 (3):1098-115. doi: http://dx.doi.org/10.1016/j.ejor.2006.04.042.
*/
class StochasticUALBPIMPModelPureLinearTransformation :public SwarmRoot {
public:
	double max_seconds_;
	StochasticUALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	int rows_number;
	int all_vars_number;
	int bin_vars_number;
	bool optimality_verified_;
	StochasticUALBPIMPModelPureLinearTransformation(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Constraint programming model of stochastic assembly line balancing problem
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticALBPICPModel__
#define __StochasticALBPICPModel__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Constraint programming model of stochastic assembly line balancing problem
* References:
* [1] Pınarbaşı, Mehmet. 2021. "New chance-constrained models for U-type stochastic assembly line balancing problem."
* Soft Computing 25 (14):9559-73. doi: 10.1007/s00500-021-05921-z.
*/
class StochasticALBPICPModel :public SwarmRoot {
public:
	double max_seconds_;
	StochasticALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	StochasticALBPICPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif


/*
* Module: Constraint programming model of stochastic U-shaped assembly line balancing problem
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticUALBPICPModel__
#define __StochasticUALBPICPModel__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Constraint programming model of stochastic U-shaped assembly line balancing problem
* References:
* [1] Pınarbaşı, Mehmet. 2021. "New chance-constrained models for U-type stochastic assembly line balancing problem."
* Soft Computing 25 (14):9559-73. doi: 10.1007/s00500-021-05921-z.
*/
class StochasticUALBPICPModel :public SwarmRoot {
public:
	double max_seconds_;
	StochasticUALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	StochasticUALBPICPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif







/*
* Module: Mixed-integer programming model
*/
#ifndef __StochasticUALBPIMIPModel__
#define __StochasticUALBPIMIPModel__
#include "Solution.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Constraint programming model of stochastic assembly line balancing problem
* References:
* [1] Pınarbaşı, Mehmet. 2021. "New chance-constrained models for U-type stochastic assembly line balancing problem."
* Soft Computing 25 (14):9559-73. doi: 10.1007/s00500-021-05921-z.
*/
class StochasticUALBPIMIPModel :public SwarmRoot {
public:
	double max_seconds_;
	StochasticUALBProblemI* problem_;
	int n_tasks;
	int ct;
	double z_alpha;
	char variance_type;
	std::vector<int>t;
	std::vector<double>variance;
	std::vector<std::vector<char>>imm_precedence_matrix;
	bool optimality_verified_;
	StochasticUALBPIMIPModel(Problem* problem, double max_seconds = 10);
	void solve_problem();
	void run();
};
#endif