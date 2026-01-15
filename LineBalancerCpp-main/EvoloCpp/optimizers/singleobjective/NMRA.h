/*
* Module: Basic naked mole-rat algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __NMRABase__
#define __NMRABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic naked mole-rat algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/rohitsalgotra/Naked-Mole-Rat-Algorithm
* [3] Salgotra, Rohit, and Urvinder Singh. 2019. "The naked mole-rat algorithm."
* Neural Computing and Applications 31 (12):8837-57. doi: 10.1007/s00521-019-04464-7.
*/
class NMRABase : public SwarmRoot {
public:
	int breeder_size_;
	double pb_;
	NMRABase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~NMRABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif