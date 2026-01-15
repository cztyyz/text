/*
* Module: Multi-objective moth-flame optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOMFO__
#define __MOMFO__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "MFO.h"
/*
* Multi-objective moth-flame optimization algorithm
* References:
* [1] Mirjalili, Seyedali. 2015. "Moth-flame optimization algorithm: A novel nature-inspired heuristic paradigm."
* Knowledge-Based Systems 89:228-49. doi: https://doi.org/10.1016/j.knosys.2015.07.006.
*/
class MOMFO : public MFOBase {
private:
	Comparator* dominance_comparator_;
public:
	MOMFO(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOMFO();
	void init_progress();
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif