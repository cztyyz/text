/*
* Module: Variable neighborhood search
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __VNSBase__
#define __VNSBase__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Variable neighborhood search
*/
class VNSBase : public SwarmRoot {
public:
	int sub_max_iteration_;
	Solution* solution_;
	std::vector<Mutation*>mutation_operator_list_;
	VNSBase(Problem* problem,
		std::vector<Mutation*>mutation_operator_list,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~VNSBase();
	void initialization();
	void init_progress();
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif


/*
* Module: Variable neighborhood search with simulated annealing_based acceptance
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __VNSSA__
#define __VNSSA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Variable neighborhood search with simulated annealing_based acceptance
*/
class VNSSA : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	Solution* solution_;
	std::vector<Mutation*>mutation_operator_list_;
	VNSSA(Problem* problem,
		std::vector<Mutation*>mutation_operator_list,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~VNSSA();
	void initialization();
	void init_progress();
	void evolve();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void after_initialization();
	void after_evolve();
};
#endif