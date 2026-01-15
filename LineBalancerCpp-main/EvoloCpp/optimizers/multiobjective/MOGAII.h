/*
* Module: NSGA-II (Fast and elitist multiobjective genetic algorithm)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __NSGAII__
#define __NSGAII__
#include "GA.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* NSGA-II (Fast and elitist multiobjective genetic algorithm)
* Note: NSGA-II is a genetic algorithm (GA), i.e. it belongs to the evolutionary algorithms (EAs) family.
* Note: A steady-state version of this algorithm can be run by setting the offspring size to 1.
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy;
* Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [3] Deb, Kalyanmoy, Amrit Pratap, Sameer Agarwal, and TAMT Meyarivan. 2002.
* "A fast and elitist multiobjective genetic algorithm: NSGA-II."
* IEEE transactions on evolutionary computation 6 (2):182-97.
*/
class NSGAII : public GABase {
private:
	Comparator* dominance_comparator_;
public:
	NSGAII(Problem* problem,
		int population_size,
		int offspring_population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		Comparator* dominance_comparator = new DominanceWithConstraintsComparator(),
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~NSGAII();
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif