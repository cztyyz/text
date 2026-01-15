/*
* Module: Multi-objective whale optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __MOWOA__
#define __MOWOA__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "WOA.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective whale optimization algorithm
* References:
* [1] Mirjalili, Seyedali, and Andrew Lewis. 2016. "The Whale Optimization Algorithm."
* Advances in Engineering Software 95:51-67. doi: https://doi.org/10.1016/j.advengsoft.2016.01.008.
*/
class MOWOA : public WOABase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOWOA(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOWOA();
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