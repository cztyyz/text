/*
* Module: Basic genetic algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
/*
* Module: Steady-State genetic algorithm(offspring_population_size_=1)
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __GABase__
#define __GABase__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic genetic algorithm
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy,
* Antonio J. Nebro <antonio@lcc.uma.es>, Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>
* [3] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [4] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [5] Whitley, Darrell. 1994. "A genetic algorithm tutorial."  Statistics and Computing 4 (2):65-85.
* doi: 10.1007/BF00175354.
*/
/*
* Steady-State genetic algorithm(offspring_population_size_=1)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy,
* Antonio J. Nebro <antonio@lcc.uma.es>, Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>
* [3] Durillo, Juan J., Antonio J. Nebro, Francisco Luna, and Enrique Alba. 2009.
* On the Effect of the Steady-State Selection Scheme in Multi-Objective Genetic Algorithms.
* Paper presented at the Evolutionary Multi-Criterion Optimization, Berlin, Heidelberg, 2009.
*/
class GABase : public SwarmRoot {
public:
	int mating_pool_size_;
	Selection* selection_operator_;
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
	GABase(Problem* problem,
		int population_size,
		int offspring_population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~GABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
};
#endif


/*
* Module: Elite genetic algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef ___GAElite__
#define ___GAElite__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Elite genetic algorithm
* References:
* [1] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [3] Whitley, Darrell. 1994. "A genetic algorithm tutorial."  Statistics and Computing 4 (2):65-85. doi: 10.1007/BF00175354.
*/
class GAElite : public GABase {
public:
	GAElite(Problem* problem,
		int population_size,
		int offspring_population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~GAElite();
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
};
#endif


/*
* Module: Improved genetic algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef ___IGA__
#define ___IGA__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved genetic algorithm
*/
class IGA : public GABase {
public:
	int scout_time_;
	int neighbour_size_;
	double local_search_probability_;
	IGA(Problem* problem,
		int population_size,
		int offspring_population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IGA();
	void scout_phase();
	void local_search();
	void evolve();
	void after_evolve();
};
#endif