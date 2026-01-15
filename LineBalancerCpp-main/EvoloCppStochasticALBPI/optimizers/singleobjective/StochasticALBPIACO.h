/*
* Module: Basic ant colony optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticALBPIPermutationACO__
#define __StochasticALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class StochasticALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	AntStochasticALBPI* ant_stochastic_ALB_problem_;
	StochasticALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~StochasticALBPIPermutationACO();
	void initialization();
	void create_initial_solutions();
	void update_probability_matrix();
	void evolve();
};
#endif


/*
* Module: Basic ant colony optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticALBPIIntergerACO__
#define __StochasticALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class StochasticALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	AntStochasticALBPI* ant_stochastic_ALB_problem_;
	StochasticALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~StochasticALBPIIntergerACO();
	void initialization();
	void create_initial_solutions();
	void update_probability_matrix();
	void evolve();
};
#endif


/*
* Module: Basic ant colony optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticUALBPIPermutationACO__
#define __StochasticUALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class StochasticUALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	AntStochasticUALBPI* ant_stochastic_UALB_problem_;
	StochasticUALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~StochasticUALBPIPermutationACO();
	void initialization();
	void create_initial_solutions();
	void update_probability_matrix();
	void evolve();
};
#endif


/*
* Module: Basic ant colony optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __StochasticUALBPIIntergerACO__
#define __StochasticUALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "StochasticALBPI_problems.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class StochasticUALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	AntStochasticUALBPI* ant_stochastic_UALB_problem_;
	StochasticUALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~StochasticUALBPIIntergerACO();
	void initialization();
	void create_initial_solutions();
	void update_probability_matrix();
	void evolve();
};
#endif