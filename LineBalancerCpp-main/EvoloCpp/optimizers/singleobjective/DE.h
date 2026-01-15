/*
* Module: Basic differential evolution
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __DEBase__
#define __DEBase__
#include "Algorithm.h"
#include "Crossover.h"
/*
* Basic differential evolution
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [4] Storn, Rainer, and Kenneth Price. 1997. "Differential Evolution ¨C A Simple and Efficient Heuristic for global
* Optimization over Continuous Spaces."  Journal of Global Optimization 11 (4):341-59. doi: 10.1023/A:1008202821328.
*/
class DEBase : public SwarmRoot {
public:
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	DEBase(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~DEBase();
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif