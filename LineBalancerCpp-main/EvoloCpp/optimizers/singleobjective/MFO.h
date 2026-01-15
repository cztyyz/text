/*
* Module: Basic moth-flame optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MFOBase__
#define __MFOBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic moth-flame optimization algorithm
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [4] Mirjalili, Seyedali. 2015. "Moth-flame optimization algorithm: A novel nature-inspired heuristic paradigm."
* Knowledge-Based Systems 89:228-49. doi: https://doi.org/10.1016/j.knosys.2015.07.006.
*/
class MFOBase : public SwarmRoot {
public:
	std::vector<Solution*>local_best_solutions_;
	MFOBase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MFOBase();
	virtual void init_progress();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif