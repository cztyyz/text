/*
* Module: Basic arithmetic optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __AOABase__
#define __AOABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic arithmetic optimization algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://www.mathworks.com/matlabcentral/fileexchange/84742-the-arithmetic-optimization-algorithm-aoa
* [3] https://seyedalimirjalili.com/projects
* [4] Abualigah, Laith, Ali Diabat, Seyedali Mirjalili, Mohamed Abd Elaziz, and Amir H. Gandomi. 2021. "The Arithmetic Optimization Algorithm."
* Computer Methods in Applied Mechanics and Engineering 376:113609. doi: https://doi.org/10.1016/j.cma.2020.113609.
*/
class AOABase : public SwarmRoot {
public:
	double __EPS_;
	int alpha_;
	double miu_;
	double moa_min_;
	double moa_max_;
	AOABase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~AOABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
};
#endif

