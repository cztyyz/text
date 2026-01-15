/*
* Module: Basic ant colony optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIPermutationACO__
#define __SALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class SALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	AntSALBPI* ant_SALB_problem_;
	SALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIPermutationACO();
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
#ifndef __SALBPIIntergerACO__
#define __SALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Bautista, Joaquín, and Jordi Pereira. 2007. "Ant algorithms for a time and space constrained assembly line balancing problem."
* European Journal of Operational Research 177 (3):2016-32. doi: http://dx.doi.org/10.1016/j.ejor.2005.12.017.
*/
class SALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	AntSALBPI* ant_SALB_problem_;
	SALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIIntergerACO();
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
#ifndef __PointerSALBPIPermutationACO__
#define __PointerSALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class PointerSALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	PointerAntSALBPI* ant_SALB_problem_;
	PointerSALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIPermutationACO();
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
#ifndef __PointerSALBPIIntergerACO__
#define __PointerSALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Bautista, Joaquín, and Jordi Pereira. 2007. "Ant algorithms for a time and space constrained assembly line balancing problem."
* European Journal of Operational Research 177 (3):2016-32. doi: http://dx.doi.org/10.1016/j.ejor.2005.12.017.
*/
class PointerSALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	PointerAntSALBPI* ant_SALB_problem_;
	PointerSALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIIntergerACO();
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
#ifndef __UALBPIPermutationACO__
#define __UALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class UALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	AntUALBPI* ant_UALB_problem_;
	UALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~UALBPIPermutationACO();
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
#ifndef __UALBPIIntergerACO__
#define __UALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class UALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	AntUALBPI* ant_UALB_problem_;
	UALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~UALBPIIntergerACO();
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
#ifndef __PointerUALBPIPermutationACO__
#define __PointerUALBPIPermutationACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class PointerUALBPIPermutationACO : public SwarmRoot {
public:
	double t0_;
	double Q_;
	double rho_;
	std::vector<double>first_task_prob;
	std::vector<std::vector<double>>task_task_prob;
	PointerAntUALBPI* ant_UALB_problem_;
	PointerUALBPIPermutationACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerUALBPIPermutationACO();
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
#ifndef __PointerUALBPIIntergerACO__
#define __PointerUALBPIIntergerACO__
#include <math.h>
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic ant colony optimization
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Qiuhua Tang. 2017. "New MILP model and station-oriented ant colony optimization algorithm for balancing U-type assembly lines."
* Computers & Industrial Engineering 112:107-21. doi: http://dx.doi.org/10.1016/j.cie.2017.07.005.
*/
class PointerUALBPIIntergerACO : public SwarmRoot {
public:
	double tau_min_;
	double tau_max_;
	double rho_;
	std::vector<std::vector<double>>task_station_prob;
	PointerAntUALBPI* ant_UALB_problem_;
	PointerUALBPIIntergerACO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerUALBPIIntergerACO();
	void initialization();
	void create_initial_solutions();
	void update_probability_matrix();
	void evolve();
};
#endif