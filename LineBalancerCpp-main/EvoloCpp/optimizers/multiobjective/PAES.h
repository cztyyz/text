#ifndef __ADAPTIVEGRID__
#define __ADAPTIVEGRID__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Comparator.h"
#include <limits.h>
class AdaptiveGrid {
private:
	int bisections_;
	int number_of_objectives_;
	int* hypercubes_;
	int size_hypercubes_;
	double* objective_lb_;
	double* objective_ub_;
	double* division_size_;
	int most_populated_;
	int* occupied_;
	int occupied_size_;
public:
	AdaptiveGrid(int bisections, int number_of_objectives);
	void update_limits(std::vector<Solution*>population);
	void add_population(std::vector<Solution*>population);
	void update_grid(std::vector<Solution*>population);
	void update_grid(Solution* solution, std::vector<Solution*>population, int evaluations);
	int location(Solution* solution);
	int get_most_populated();
	int get_location_density(int location);
	void remove_solution(int location);
	void add_solution(int location);
	int get_bisections();
	int roulette_wheel();
	int calculate_occupied();
	int occupied_hypercubes();
	int random_occupied_hypercube();
};
#endif


#ifndef ADAPTIVEGRIDARCHIVE_H_
#define ADAPTIVEGRIDARCHIVE_H_
#include <iostream>
#include "Comparator.h"
#include "Archive.h"
class AdaptiveGridArchive : public Archive {
private:
	int maximum_size_;
	AdaptiveGrid* grid_;
public:
	Comparator* dominance_;
	AdaptiveGridArchive(int maximum_size, int bisections, int objectives);
	bool add(Solution* solution, int evaluations);
	AdaptiveGrid* get_grid();
};
#endif


#ifndef __PAES__
#define __PAES__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Comparator.h"
#include "Archive.h"
class PAES : public SwarmRoot {
private:
	int bisections;
	int archive_size;
	Mutation* mutation_operator_;
	Comparator* dominance_comparator;
public:
	Solution* solution_;
	AdaptiveGridArchive* archive;
	PAES(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PAES();
	void initialization();
	void init_progress();
	Solution* test(Solution* solution, Solution* mutated_solution, AdaptiveGridArchive* archive);
	void evolve();
	void after_initialization();
	void after_evolve();
	std::vector<Solution*>get_result();
};
#endif