/*
* Module: Basic migrating birds optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MBOBase__
#define __MBOBase__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic migrating birds optimization
* References:
* [1] Duman, Ekrem, Mitat Uysal, and Ali Fuat Alkaya. 2012. "Migrating Birds Optimization: A new metaheuristic approach and its performance on quadratic assignment problem."
* Information Sciences 217:65-77. doi: http://dx.doi.org/10.1016/j.ins.2012.06.032.
*/
class MBOBase : public SwarmRoot {
public:
	Mutation* mutation_operator_;
	int para_k_;
	int para_x_;
	int para_m_;
	std::vector<Solution*>leader_neighbors_;
	std::vector<Solution*>previous_neighbors_;
	std::vector<Solution*>individual_neighbors_;
	MBOBase(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MBOBase();
	void leader_improvement();
	void population_improvement();
	void move_leader();
	void evolve();
};
#endif


/*
* Module: Improved migrating birds optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IMBO__
#define __IMBO__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved migrating birds optimization
* References:
* [1] Janardhanan, Mukund Nilakantan, Zixiang Li, Grzegorz Bocewicz, Zbigniew Banaszak, and Peter Nielsen. 2019.
* "Metaheuristic algorithms for balancing robotic assembly lines with sequence-dependent robot setup times."
* Applied Mathematical Modelling 65:256-70. doi: 10.1016/j.apm.2018.08.016.
*/
class IMBO : public SwarmRoot {
public:
	Mutation* mutation_operator_;
	int para_k_;
	int para_x_;
	int para_m_;
	int scout_time_;
	int neighbour_size_;
	std::vector<Solution*>leader_neighbors_;
	std::vector<Solution*>previous_neighbors_;
	std::vector<Solution*>individual_neighbors_;
	IMBO(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IMBO();
	void leader_improvement();
	void population_improvement();
	void move_leader();
	void evolve();
	void scout_phase();
};
#endif


/*
* Module: Migrating birds optimization with simulated annealing-based acceptance
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MBOSA__
#define __MBOSA__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Migrating birds optimization with simulated annealing-based acceptance
* References:
* [1] Janardhanan, Mukund Nilakantan, Zixiang Li, and Peter Nielsen. 2019. "Model and migrating birds optimization algorithm for two-sided assembly line worker assignment and balancing problem."
* Soft Computing 23 (21):11263-76. doi: 10.1007/s00500-018-03684-8.
*/
class MBOSA : public SwarmRoot {
public:
	Mutation* mutation_operator_;
	int para_k_;
	int para_x_;
	int para_m_;
	double temperature_start_;
	double temperature_;
	double minimum_temperature_;
	double cooling_rate_;
	std::vector<Solution*>leader_neighbors_;
	std::vector<Solution*>previous_neighbors_;
	std::vector<Solution*>individual_neighbors_;
	MBOSA(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MBOSA();
	void leader_improvement();
	void population_improvement();
	void move_leader();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void evolve();
};
#endif