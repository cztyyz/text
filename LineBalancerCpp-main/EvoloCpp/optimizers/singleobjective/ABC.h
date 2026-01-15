/*
* Module: Basic artificial bee colony
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __ABCBase__
#define __ABCBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic artificial bee colony
* References:
* [1] Karaboga, Dervis. 2005. "An idea based on honey bee swarm for numerical optimization."
* In.: Technical report-tr06, Erciyes university, engineering faculty, computer engineering department.
* [2] Karaboga, D., and B. Basturk. 2008. "On the performance of artificial bee colony (ABC) algorithm."
* Applied Soft Computing 8 (1):687-97. doi: https://doi.org/10.1016/j.asoc.2007.05.007.
*/
class ABCBase : public SwarmRoot {
public:
	int scout_time_;
	Selection* selection_operator_;
	Mutation* mutation_operator_;
	ABCBase(Problem* problem,
		int population_size,
		Selection* selection,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~ABCBase();
	virtual std::vector<Solution*>employed_bee_selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>employed_bee_reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>employed_bee_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual std::vector<Solution*>onlooker_reproduction(std::vector<Solution*>population);
	virtual void scout_phase();
	virtual void evolve();
};
#endif


/*
* Module: Artificial bee colony 1 [see Section 3.3. Swarm intelligence algorithms in Li et al. 2019]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __ABC1__
#define __ABC1__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Artificial bee colony 1 [see Section 3.3. Swarm intelligence algorithms in Li et al. 2019]
* References:
* [1] Li, Zixiang, Mukund Nilakantan Janardhanan, Qiuhua Tang, and S. G. Ponnambalam. 2019.
* "Model and metaheuristics for robotic two-sided assembly line balancing problems with setup times."
* Swarm and Evolutionary Computation 50:100567. doi: 10.1016/j.swevo.2019.100567.
*/
class ABC1 : public ABCBase {
public:
	ABC1(Problem* problem,
		int population_size,
		Selection* selection,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~ABC1();
	void scout_phase();
	void after_evolve();
};
#endif


/*
* Module: Artificial bee colony 2 [see Section 3.3. Swarm intelligence algorithms in Li et al. 2019]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __ABC2__
#define __ABC2__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Artificial bee colony 2 [see Section 3.3. Swarm intelligence algorithms in Li et al. 2019]
* References:
* [1] Li, Zixiang, Mukund Nilakantan Janardhanan, Qiuhua Tang, and S. G. Ponnambalam. 2019.
* "Model and metaheuristics for robotic two-sided assembly line balancing problems with setup times."
* Swarm and Evolutionary Computation 50:100567. doi: 10.1016/j.swevo.2019.100567.
*/
class ABC2 : public ABCBase {
public:
	ABC2(Problem* problem,
		int population_size,
		Selection* selection,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~ABC2();
	void scout_phase();
	void after_evolve();
};
#endif


/*
* Module: Improved artificial bee colony algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IABC__
#define __IABC__
#include <math.h>
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved artificial bee colony algorithm
* References:
* [1] Çil, Zeynel Abidin, Zixiang Li, Suleyman Mete, and Eren Özceylan. 2020.
* "Mathematical model and bee algorithms for mixed-model assembly line balancing problem with physical human–robot collaboration."
* Applied Soft Computing 93:106394. doi: https://doi.org/10.1016/j.asoc.2020.106394.
*/
class IABC : public ABCBase {
public:
	int neighbour_size_;
	double local_search_probability_;
	Replacement* join_population_selection_replacement_;
	IABC(Problem* problem,
		int population_size,
		Selection* selection,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IABC();
	std::vector<Solution*>onlooker_reproduction(std::vector<Solution*>population);
	std::vector<Solution*>onlooker_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void scout_phase();
	void local_search();
	void evolve();
	void after_evolve();
};
#endif
