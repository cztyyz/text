/*
* Module: Basic sine cosine algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SCABase__
#define __SCABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic sine cosine algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [3] https://www.mathworks.com/matlabcentral/fileexchange/54948-sca-a-sine-cosine-algorithm
* [4] Mirjalili, Seyedali. 2016. "SCA: A Sine Cosine Algorithm for solving optimization problems."
* Knowledge-Based Systems 96:120-33. doi: https://doi.org/10.1016/j.knosys.2015.12.022.
*/
class SCABase : public SwarmRoot {
public:
	SCABase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SCABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif