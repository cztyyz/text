/*
* Module: Multi-objective teaching¨Clearning-based optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOTLBO__
#define __MOTLBO__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "TLBO.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective teaching¨Clearning-based optimization
* References:
* [1] Rao, R. V., V. J. Savsani, and D. P. Vakharia. 2011. "Teaching¨Clearning-based optimization: A novel method
* for constrained mechanical design optimization problems."
* Computer-Aided Design 43 (3):303-15. doi: https://doi.org/10.1016/j.cad.2010.12.015.
*/
class MOTLBO : public TLBOBase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MOTLBO(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOTLBO();
	void init_progress();
	std::vector<Solution*>teacher_phase_reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void evolve();
	Solution* select_global_best();
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif