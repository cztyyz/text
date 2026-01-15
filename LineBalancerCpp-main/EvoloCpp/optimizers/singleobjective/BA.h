/*
* Module: Basic bee algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __BABase__
#define __BABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic bee algorithm
* References:
* [1] Çil, Zeynel Abidin, Zixiang Li, Suleyman Mete, and Eren Özceylan. 2020. "Mathematical model and bee algorithms for mixed-model assembly line balancing problem with physical human–robot collaboration."
* Applied Soft Computing 93:106394. doi: https://doi.org/10.1016/j.asoc.2020.106394.
*/
class BABase : public SwarmRoot {
public:
	int num_of_elite_bees_;
	int num_of_selected_bees_;
	int neighbor_size_of_elite_bee_;
	int neighbor_size_of_selected_bee_;
	Mutation* mutation_operator_;
	BABase(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~BABase();
	void onlooker_phase();
	void scout_phase();
	void evolve();
};
#endif


/*
* Module: Improved bee algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IBA__
#define __IBA__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved bee algorithm
* References:
* [1] Çil, Zeynel Abidin, Zixiang Li, Suleyman Mete, and Eren Özceylan. 2020. "Mathematical model and bee algorithms for mixed-model assembly line balancing problem with physical human–robot collaboration."
* Applied Soft Computing 93:106394. doi: https://doi.org/10.1016/j.asoc.2020.106394.
*/
class IBA : public SwarmRoot {
public:
	int num_of_elite_bees_;
	int num_of_selected_bees_;
	int neighbor_size_of_elite_bee_;
	int neighbor_size_of_selected_bee_;
	int scout_time_;
	int neighbour_size_;
	Mutation* mutation_operator_;
	IBA(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IBA();
	void onlooker_phase();
	void scout_phase();
	void evolve();
	void after_evolve();
};
#endif