/*
* Module: Basic tabu search algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PermutationTS__
#define __PermutationTS__
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic tabu search algorithm
* References:
* [1] Özcan, Uğur, and Bilal Toklu. 2009. "A tabu search algorithm for two-sided assembly line balancing."
* The International Journal of Advanced Manufacturing Technology 43 (7):822-9. doi: 10.1007/s00170-008-1753-5.
*/
class PermutationTS : public SwarmRoot {
public:
	int tabu_length_;
	int neighbor_size_;
	std::vector<std::vector<int>>swap_tabu_list;
	std::vector<std::vector<int>>insert_tabu_list;
	Solution* solution_;
	PermutationTS(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PermutationTS();
	void initialization();
	void init_progress();
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif