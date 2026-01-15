/*
* Module: Basic Jaya algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __JAYABase__
#define __JAYABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic Jaya algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [3] Venkata Rao, R. 2016. "Jaya: A simple and new optimization algorithm for solving constrained and unconstrained
* optimization problems."
* International Journal of Industrial Engineering Computations 7:19-34. doi: 10.5267/j.ijiec.2015.8.004.
*/
class JAYABase : public SwarmRoot {
public:
	Solution* p_worst_;
	JAYABase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~JAYABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void after_initialization();
	virtual void after_evolve();
};
#endif