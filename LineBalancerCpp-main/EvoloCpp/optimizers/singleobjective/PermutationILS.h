/*
* Module: Iterated greedy algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PermutationIG__
#define __PermutationIG__
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Iterated greedy algorithm
* References:
* [1] Li, Zixiang, Qiuhua Tang, and LiPing Zhang. 2017. "Two-sided assembly line balancing problem of type I: Improvements, a simple algorithm and a comprehensive study."
* Computers & Operations Research 79:78-93. doi: 10.1016/j.cor.2016.10.006.
*/
class PermutationIG : public SwarmRoot {
public:
	int number_of_variables_;
	double temperature_;
	int perturbation_num_;
	Solution* solution_;
	Mutation* mutation_operator_;
	PermutationIG(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PermutationIG();
	void initialization();
	void init_progress();
	Solution* destruction_construction(Solution* parent);
	Solution* strong_local_search(Solution* parent);
	void evolve();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void after_initialization();
	void after_evolve();
};
#endif


/*
* Module: Iterated local search
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PermutationILS__
#define __PermutationILS__
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Iterated local search
* References:
* [1] Li, Zixiang, Ibrahim Kucukkoc, and Zikai Zhang. 2019. "Iterated local search method and mathematical model for sequence-dependent U-shaped disassembly line balancing problem."
* Computers & Industrial Engineering 137:106056. doi: 10.1016/j.cie.2019.106056.
*/
class PermutationILS : public SwarmRoot {
public:
	int number_of_variables_;
	int neighbour_size_;
	int perturbation_num;
	Solution* solution_;
	Mutation* mutation_operator_;
	PermutationILS(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PermutationILS();
	void initialization();
	void init_progress();
	Solution* strong_local_search(Solution* parent);
	Solution* perturbation_phase(Solution* parent);
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif