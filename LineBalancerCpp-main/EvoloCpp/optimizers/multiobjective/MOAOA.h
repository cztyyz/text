/*
* Module: Multi-objective arithmetic optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __MOAOA__
#define __MOAOA__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "AOA.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective arithmetic optimization algorithm
* References:
* [1] Abualigah, Laith, Ali Diabat, Seyedali Mirjalili, Mohamed Abd Elaziz, and Amir H. Gandomi. 2021. "The Arithmetic Optimization Algorithm."
* Computer Methods in Applied Mechanics and Engineering 376:113609. doi: https://doi.org/10.1016/j.cma.2020.113609.
*/
class MOAOA : public AOABase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOAOA(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOAOA();
	void init_progress();
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	Solution* select_global_best();
	void evolve();
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif