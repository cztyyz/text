/*
* Module: SMSEMOAFast(Multiobjective selection based on dominated hypervolume with FastHyperVolume)
* Creator :
* Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me(zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SMSEMOAFast__
#define __SMSEMOAFast__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "QualityIndicator.h"
#include "Ranking.h"
#include "Archive.h"
/*
* SMSEMOAFast (Multiobjective selection based on dominated hypervolume with FastHyperVolume)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Beume, Nicola, Boris Naujoks, and Michael Emmerich. 2007.
* "SMS-EMOA: Multiobjective selection based on dominated hypervolume."
* European Journal of Operational Research 181 (3):1653-69. doi: https://doi.org/10.1016/j.ejor.2006.08.008.
*/
class SMSEMOAFast : public SwarmRoot {
private:
	FastHyperVolume* fast_hyper_volume_;
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
public:
	SMSEMOAFast(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		double offset,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SMSEMOAFast();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif


/*
* Module: SMSEMOA(Multiobjective selection based on dominated hypervolume)
* Creator :
* Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me(zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Scienceand Technology,
* https ://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SMSEMOA__
#define __SMSEMOA__
#include "PseudoRandom.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "QualityIndicator.h"
#include "Ranking.h"
#include "Archive.h"
/*
* SMSEMOA (Multiobjective selection based on dominated hypervolume)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Beume, Nicola, Boris Naujoks, and Michael Emmerich. 2007.
* "SMS-EMOA: Multiobjective selection based on dominated hypervolume."
* European Journal of Operational Research 181 (3):1653-69. doi: https://doi.org/10.1016/j.ejor.2006.08.008.
*/
class SMSEMOA : public SwarmRoot {
private:
	double offset_;
	QualityIndicator* quality_indicator_;
	HyperVolume* hyper_volume_;
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
public:
	SMSEMOA(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		double offset,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SMSEMOA();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	std::vector<double>hv_contributions(std::vector<std::vector<double>>front);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif