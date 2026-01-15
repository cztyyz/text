/*
* Module: Multi-objective naked mole-rat algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __MONMRA__
#define __MONMRA__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
#include "NMRA.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective naked mole-rat algorithm
* References:
* [1] Salgotra, Rohit, and Urvinder Singh. 2019. "The naked mole-rat algorithm."
* Neural Computing and Applications 31 (12):8837-57. doi: 10.1007/s00521-019-04464-7.
*/
class MONMRA : public NMRABase {
private:
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;
public:
	MONMRA(Problem* problem,
		int population_size,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MONMRA();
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