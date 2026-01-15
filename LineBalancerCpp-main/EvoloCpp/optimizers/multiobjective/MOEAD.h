#ifndef __Permutation__
#define __Permutation__
class Permutation {
public:
	int length_;
	int counter_;
	int* permutation;
	Permutation();
	Permutation(int length);
	~Permutation();
	int get_next_value();
	void random_permutation(int length);
	int* get_permutation();
};
#endif


/*
* Module: MOEAD (Multi-objective evolutionary algorithm based on decomposition)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOEAD__
#define __MOEAD__
#include "PseudoRandom.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Point.h"
#include "Ranking.h"
#include "AggregationFunction.h"
#include "Neighborhood.h"
#include "Archive.h"
/*
* MOEAD (Multi-objective evolutionary algorithm based on decomposition)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy; Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [2] Zhang, Q., and H. Li. 2007. "MOEA/D: A Multiobjective Evolutionary Algorithm Based on Decomposition."
* IEEE transactions on evolutionary computation 11 (6):712-31. doi: 10.1109/TEVC.2007.892759.
*/
class MOEAD : public SwarmRoot {
private:
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
	AggregationFunction* objective_function_;
	int neighbor_size_;
	double neighbourhood_selection_probability_;
	int max_number_of_replaced_solutions_;
	int current_solution_id;
	Permutation* permutation_;
	std::string neighbor_type_;
	Neighborhood* neighbourhood_;
public:
	MOEAD(Problem* problem,
		int population_size,
		Crossover* crossover,
		Mutation* mutation,
		AggregationFunction* aggregation_function,
		int neighbor_size,
		double neighbourhood_selection_probability,
		int max_number_of_replaced_solutions,
		std::string weight_files_path,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOEAD();
	void init_progress();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	std::vector<Solution*>update_current_subproblem_neighborhood(Solution* new_solution, std::vector<Solution*>population);
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif