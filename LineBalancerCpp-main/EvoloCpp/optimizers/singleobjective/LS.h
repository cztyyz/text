/*
* Module: Local search algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __LSBase__
#define __LSBase__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Local search algorithm
* References:
* [1] Initial code built based on https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
*/
class LSBase : public SwarmRoot {
public:
	Solution* solution_;
	Mutation* mutation_operator_;
	LSBase(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~LSBase();
	void initialization();
	void init_progress();
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif