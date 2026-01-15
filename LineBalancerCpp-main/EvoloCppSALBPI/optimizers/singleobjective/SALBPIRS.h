
/*
* Module: Random search[see 2.13. Random Search in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIRandSearch__
#define __SALBPIRandSearch__
#include "Algorithm.h"
#include "RS.h"
#include <SALBPI_problems.h>
/*
* Random search[see 2.13. Random Search in Pape 2015];
* Random Search assigns the next task from the list of available tasks randomly;
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class SALBPIRandSearch : public RSBase {
public:
	PermutationSALBPI* permutation_SALBP_;
	SALBPIRandSearch(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIRandSearch();
	void initialization();
	void evolve();
};
#endif


/*
* Module: Random task priority search[see 2.14. Random Task Priority Search in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIRandomPriority__
#define __SALBPIRandomPriority__
#include "Algorithm.h"
#include <SALBPI_problems.h>
/*
* Random task priority search[see 2.14. Random Task Priority Search in Pape 2015];
* Random Task Priority Search apply a roulette wheel selection according to the task priorities raised to the power;
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class SALBPIRandomPriority : public RSBase {
public:
	PermutationSALBPI* permutation_SALBP_;
	SALBPIRandomPriority(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIRandomPriority();
	void initialization();
	void evolve();
};
#endif


/*
* Module: Random search[see 2.13. Random Search in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PointerSALBPIRandSearch__
#define __PointerSALBPIRandSearch__
#include "Algorithm.h"
#include <SALBPI_problems.h>
/*
* Random search[see 2.13. Random Search in Pape 2015];
* Random Search assigns the next task from the list of available tasks randomly;
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class PointerSALBPIRandSearch : public RSBase {
public:
	PointerPermutationSALBPI* permutation_SALBP_;
	PointerSALBPIRandSearch(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIRandSearch();
	void initialization();
	void evolve();
};
#endif


/*
* Module: Random task priority search[see 2.14. Random Task Priority Search in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PointerSALBPIRandomPriority__
#define __PointerSALBPIRandomPriority__
#include "Algorithm.h"
#include <SALBPI_problems.h>
/*
* Random task priority search[see 2.14. Random Task Priority Search in Pape 2015];
* Random Task Priority Search apply a roulette wheel selection according to the task priorities raised to the power;
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class PointerSALBPIRandomPriority : public RSBase {
public:
	PointerPermutationSALBPI* permutation_SALBP_;
	PointerSALBPIRandomPriority(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIRandomPriority();
	void initialization();
	void evolve();
};
#endif