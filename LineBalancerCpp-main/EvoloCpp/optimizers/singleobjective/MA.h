/*
* Module: Basic memetic algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MABase__
#define __MABase__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic memetic algorithm
* References:
* [1] Moscato, Pablo. 1989. "On evolution, search, optimization, genetic algorithms and martial arts: Towards memetic algorithms."
* Caltech concurrent computation program, C3P Report 826:1989.
*/
class MABase : public SwarmRoot {
public:
	int mating_pool_size_;
	int neighbour_size_;
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
	MABase(Problem* problem,
		int population_size,
		int offspring_population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MABase();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void local_search();
	void evolve();
};
#endif