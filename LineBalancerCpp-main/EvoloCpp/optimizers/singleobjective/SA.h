/*
* Module: Basic simulated annealing
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SABase__
#define __SABase__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic simulated annealing
* References:
* [1] Initial code built based on https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [2] van Laarhoven, Peter J. M., and Emile H. L. Aarts. 1987. "Simulated annealing."
* In Simulated Annealing: Theory and Applications,
* edited by Peter J. M. van Laarhoven and Emile H. L. Aarts, 7-15. Dordrecht: Springer Netherlands.
*/
class SABase : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	Solution* solution_;
	Mutation* mutation_operator_;
	SABase(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SABase();
	virtual void initialization();
	virtual void init_progress();
	virtual void evolve();
	virtual double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	virtual void after_initialization();
	virtual void after_evolve();
};
#endif


/*
* Module: Restarted simulated annealing
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __RSA__
#define __RSA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Restarted simulated annealing
* References:
* [1] Li, Zixiang, Mukund Nilakantan Janardhanan, Peter Nielsen, and Qiuhua Tang. 2018. "Mathematical models and simulated annealing algorithms for the robotic assembly line balancing problem."
* Assembly Automation 38 (4):420-36. doi: 10.1108/Aa-09-2017-115..
*/
class RSA : public SABase {
public:
	double temperature_restart_ = 0.001;
	int non_improvement_time_limit_ = 100;
	int non_improvement_time_ = 0;
	RSA(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~RSA();
	void evolve();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void after_evolve();
};
#endif


/*
* Module: Population simulated annealing
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SAPopulation__
#define __SAPopulation__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Population simulated annealing
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [3] van Laarhoven, Peter J. M., and Emile H. L. Aarts. 1987. "Simulated annealing."
* In Simulated Annealing: Theory and Applications,
* edited by Peter J. M. van Laarhoven and Emile H. L. Aarts, 7-15. Dordrecht: Springer Netherlands.
*/
class SAPopulation : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	int neighbor_num_;
	Mutation* mutation_operator_;
	SAPopulation(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SAPopulation();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void evolve();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
};
#endif


#ifndef __QLearningSA__
#define __QLearningSA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
class QLearningSA : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	Solution* solution_;
	Mutation* mutation_operator_;

	int non_improvement_time_;
	std::vector<Solution*>g_best_list_;
	QLearning* qlearning_;

	QLearningSA(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~QLearningSA();
	void initialization();
	void init_progress();
	void evolve();
	float compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void after_initialization();
	void after_evolve();
};
#endif