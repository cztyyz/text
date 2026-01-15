/*
* Module: Multi-objective Jaya algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOJAYA__
#define __MOJAYA__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "JAYA.h"
/*
* Multi-objective Jaya algorithm
* References:
* [1] Venkata Rao, R. 2016. "Jaya: A simple and new optimization algorithm for solving constrained and unconstrained optimization problems."
* International Journal of Industrial Engineering Computations 7:19-34. doi: 10.5267/j.ijiec.2015.8.004.
*/
class MOJAYA : public JAYABase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOJAYA(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOJAYA();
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