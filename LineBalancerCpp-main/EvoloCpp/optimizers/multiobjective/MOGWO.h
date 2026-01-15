/*
* Module: Multi-objective grey wolf optimizer
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOGWO__
#define __MOGWO__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "GWO.h"
/*
* Multi-objective grey wolf optimizer
* References:
* [1] Mirjalili, Seyedali, Seyed Mohammad Mirjalili, and Andrew Lewis. 2014. "Grey Wolf Optimizer."
* Advances in Engineering Software 69:46-61. doi: https://doi.org/10.1016/j.advengsoft.2013.12.007.
*/
class MOGWO : public GWOBase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOGWO(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOGWO();
	void init_progress();
	void update_leaders();
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	void evolve();
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif