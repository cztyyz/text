#ifndef __MOCHC__
#define __MOCHC__
#include <cmath>
#include <iostream>
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "DensityEstimator.h"
#include "Ranking.h"
#include "Archive.h"
/*A.J. Nebro, E. Alba, G. Molina, F. Chicano, F. Luna, J.J. Durillo ¡°Optimal antenna placement using a new multi-objective chc algorithm¡±. GECCO ¡®07: Proceedings of the 9th annual conference on Genetic and evolutionary computation. London, England. July 2007.
*/
class MOCHC : public SwarmRoot {
private:
	int convergence_value;
	int minimum_distance;
	double preserved_population;
	double initial_convergence_count;
	int variable_size;
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
	Comparator* crowding_comparator;
public:
	MOCHC(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOCHC();
	bool equals_solutions(Solution* solution1, Solution* solution2);
	bool exist(Solution* solution1, std::vector<Solution*>population2);
	bool equals(std::vector<Solution*>population1, std::vector<Solution*>population2);
	int hamming_distance(Solution* solution1, Solution* solution2);
	void init_progress();
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void evolve();
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif