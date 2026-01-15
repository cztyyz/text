/*
* Module: Basic salp swarm optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SSOBase__
#define __SSOBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic salp swarm optimization
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [3] Mirjalili, Seyedali, Amir H. Gandomi, Seyedeh Zahra Mirjalili, Shahrzad Saremi, Hossam Faris, and Seyed Mohammad Mirjalili. 2017.
* "Salp Swarm Algorithm: A bio-inspired optimizer for engineering design problems."  Advances in Engineering Software 114:163-91.
* doi: https://doi.org/10.1016/j.advengsoft.2017.07.002.
*/
class SSOBase : public SwarmRoot {
public:
	SSOBase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SSOBase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif