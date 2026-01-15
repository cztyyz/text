/*
* Module: Random search algorithm (Simple random search algorithms)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __RSBase__
#define __RSBase__
#include "Algorithm.h"
/*
* Random search algorithm
* References:
* [1] Initial code built based on https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
*/
class RSBase : public SwarmRoot {
public:
	Solution* solution_;
	RSBase(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~RSBase();
	virtual void initialization();
	virtual void init_progress();
	virtual void evolve();
	virtual void after_initialization();
	virtual void after_evolve();
};
#endif