/*
* Module: Basic fruit fly optimization algorithm
* Creator:
* Chenyu Zheng, Wuhan University of Science and Technology, z173570209@163.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __FOABase__
#define __FOABase__
#include "Mutation.h"
#include "Algorithm.h"
/*
* Basic fruit fly optimization algorithm
* References:
* [1]Pan, Wen-Tsao. 2012. "A new Fruit Fly Optimization Algorithm: Taking the financial distress model as an example."
* Knowledge-Based Systems 26:69-74. doi: https://doi.org/10.1016/j.knosys.2011.07.001.
*/
class FOABase :public SwarmRoot {
public:
	int para_k_;
	Mutation* mutation_operator_;
	std::vector<std::vector<Solution*>>leader_neighbors_;
	FOABase(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~FOABase();
	void olfactory_phase();
	void visual_phase();
	void evolve();
};
#endif


/*
* Module: Improved friuit fly optimization
* Creator:
* Chenyu Zheng, Wuhan University of Science and Technology, z173570209@163.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IFOA__
#define __IFOA__
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved friuit fly optimization
* References:
* [1]Pan, Wen-Tsao. 2012. "A new Fruit Fly Optimization Algorithm: Taking the financial distress model as an example."
* Knowledge-Based Systems 26:69-74. doi: https://doi.org/10.1016/j.knosys.2011.07.001.
*/
class IFOA :public  SwarmRoot {
public:
	int para_k_;
	int scout_time_;
	int neighbour_size_;
	double temperature_start_;
	double temperature_;
	double minimum_temperature_;
	double cooling_rate_;
	Mutation* mutation_operator_;
	std::vector<std::vector<Solution*>>leader_neighbors_;
	IFOA(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IFOA();
	void olfactory_phase();
	void visual_phase();
	double compute_acceptance_probability(double current_score, double new_objective, double temperature);
	void scout_phase();
	void evolve();
};
#endif


#ifndef __QLearningFOA__
#define __QLearningFOA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
class QLearningFOA :public  SwarmRoot {
public:
	int para_k_;
	CompositeMutation* mutation_operator_;
	std::vector<std::vector<Mutation*>>mutation_operator_matrix_;
	std::vector<std::vector<Solution*>>leader_neighbors_;

	QLearningFOA(Problem* problem,
		int population_size,
		std::vector<std::vector<Mutation*>>mutation_matrix,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~QLearningFOA();
	void olfactory_phase();
	void visual_phase();
	void evolve();
	double obtain_dispersion_degree(std::vector<Solution*> solution_list);
	void after_initialization();
	void after_evolve();
		void run();
};
#endif