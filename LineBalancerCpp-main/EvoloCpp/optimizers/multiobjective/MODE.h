/*
* Module: GDE3(Generalized differential evolution algorithm)
* Creator :
* Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me(zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __GDE3__
#define __GDE3__
#include "DE.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* GDE3 (Generalized differential evolution algorithm)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [3] Kukkonen, S., and J. Lampinen. 2005. GDE3: The third evolution step of generalized differential evolution.
* Paper presented at the 2005 IEEE Congress on Evolutionary Computation, 2-5 Sept. 2005.
*/
class GDE3 : public DEBase {
private:
	Comparator* dominance_comparator_;
public:
	GDE3(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		Comparator* dominance_comparator = new DominanceWithConstraintsComparator(),
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~GDE3();
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif