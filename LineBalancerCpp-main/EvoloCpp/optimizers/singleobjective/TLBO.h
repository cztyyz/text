/*
* Module: Basic teaching¨Clearning-based optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __TLBOBase__
#define __TLBOBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic teaching¨Clearning-based optimization
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/andaviaco/tblo
* [3] Rao, R. V., V. J. Savsani, and D. P. Vakharia. 2011. "Teaching¨Clearning-based optimization: A novel method
* for constrained mechanical design optimization problems."
* Computer-Aided Design 43 (3):303-15. doi: https://doi.org/10.1016/j.cad.2010.12.015.
*/
class TLBOBase : public SwarmRoot {
public:
	TLBOBase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~TLBOBase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>teacher_phase_reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>learner_phase_reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif