/*
* Module: Multi-objective sine cosine algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOSCA__
#define __MOSCA__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "SCA.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective sine cosine algorithm
* References:
* [1] Mirjalili, Seyedali. 2016. "SCA: A Sine Cosine Algorithm for solving optimization problems."
* Knowledge-Based Systems 96:120-33. doi: https://doi.org/10.1016/j.knosys.2015.12.022.
*/
class MOSCA : public SCABase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOSCA(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOSCA();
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