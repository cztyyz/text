/*
* Module: Multi-objective salp swarm optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOSSO__
#define __MOSSO__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "SSO.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective salp swarm optimization
* References:
* [1] Mirjalili, Seyedali, Amir H. Gandomi, Seyedeh Zahra Mirjalili, Shahrzad Saremi, Hossam Faris, and Seyed Mohammad Mirjalili. 2017.
* "Salp Swarm Algorithm: A bio-inspired optimizer for engineering design problems."  Advances in Engineering Software 114:163-91.
* doi: https://doi.org/10.1016/j.advengsoft.2017.07.002.
*/
class MOSSO : public SSOBase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOSSO(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOSSO();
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