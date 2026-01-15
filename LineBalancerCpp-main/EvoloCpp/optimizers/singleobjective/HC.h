/*
* Module: Hill climbing algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __HCBase__
#define __HCBase__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Hill climbing algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] Mitchell, Melanie, John H. Holland, and Stephanie Forrest. 1993. "When will a genetic algorithm outperform hill climbing?"
* In Proceedings of the 6th International Conference on Neural Information Processing Systems, 51¨C8. Denver, Colorado: Morgan Kaufmann Publishers Inc.
*/
class HCBase : public SwarmRoot {
public:
	Solution* solution_;
	int neighbour_size_;
	std::vector<Solution*>neighbours_;
	Mutation* mutation_operator_;
	HCBase(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	virtual ~HCBase();
	virtual void initialization();
	virtual void init_progress();
	virtual void evolve();
	virtual void after_initialization();
	virtual void after_evolve();
};
#endif


/*
* Module: Late acceptance hill climbing algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __LAHCBase__
#define __LAHCBase__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Late acceptance hill climbing algorithm
* References:
* [1] Yuan, Biao, Chaoyong Zhang, and Xinyu Shao. 2015. "A late acceptance hill-climbing algorithm for balancing two-sided assembly lines with multiple constraints."
* Journal of Intelligent Manufacturing 26 (1):159-68. doi: 10.1007/s10845-013-0770-x.
*/
class LAHCBase : public HCBase {
public:
	LAHCBase(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~LAHCBase();
	void initialization();
	void evolve();
};
#endif