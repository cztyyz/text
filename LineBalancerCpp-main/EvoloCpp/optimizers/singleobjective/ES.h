/*
* Module: Evolution strategies
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __ESBase__
#define __ESBase__
#include "Mutation.h"
#include "Algorithm.h"
/*
* Evolution strategies
* References:
* [1] Initial code built based on https://github.com/jMetal/jMetalPy,
* Antonio J. Nebro <antonio@lcc.uma.es>, Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>
* [2] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] Schwefel, H. P. 1984. "Evolution strategies:
* A family of non-linear optimization techniques based on imitating some principles of organic evolution."
* Annals of Operations Research 1 (2):165-7. doi: 10.1007/BF01876146.
* [4] Beyer, Hans-Georg, and Hans-Paul Schwefel. 2002. "Evolution strategies ¨C A comprehensive introduction."
* Natural Computing 1 (1):3-52. doi: 10.1023/A:1015059928466.
*/
class ESBase : public SwarmRoot {
public:
	bool elitist_;
	Mutation* mutation_operator_;
	ESBase(Problem* problem,
		int population_size,
		int offspring_population_size,
		Mutation* mutation,
		bool elitist,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~ESBase();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
};
#endif