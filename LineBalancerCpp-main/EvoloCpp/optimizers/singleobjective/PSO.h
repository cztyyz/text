/*
* Module: Particle swarm optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PSOBase__
#define __PSOBase__
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Particle swarm optimization
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] https://github.com/jMetal/jMetalPy,
* Antonio J. Nebro <antonio@lcc.uma.es>, Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>
* [4] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [5] Kennedy, J., and R. Eberhart. 1995. Particle swarm optimization.
* Paper presented at the Proceedings of ICNN'95 - International Conference on Neural Networks, 27 Nov.-1 Dec. 1995.
*/
class PSOBase : public SwarmRoot {
private:
	double c1;
	double c2;
	double r1_min_;
	double r1_max_;
	double r2_min_;
	double r2_max_;
	double w_min_;
	double w_max_;
	double* v_max_;
	double* v_min_;
	double** velocity_;
	std::vector<Solution*>local_best_solutions_;
public:
	PSOBase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	virtual ~PSOBase();
	virtual void init_progress();
	virtual std::vector<Solution*>update_position(std::vector<Solution*>population);
	virtual void update_local_best(std::vector<Solution*>population);
	virtual void evolve();
};
#endif


#ifndef __AdaptiveRandomNeighborhood__
#define __AdaptiveRandomNeighborhood__
#include <vector>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Neighborhood.h"
class AdaptiveRandomNeighborhood :public Neighborhood {
public:
	int number_of_neighborhood_vectors_;
	AdaptiveRandomNeighborhood(int number_of_neighborhood_vectors, int neighborhood_size);
	std::vector<Solution*>get_neighbors(int index, std::vector<Solution*>solution_list);
	std::vector<Solution*>get_best_neighbors(Comparator* comparator, std::vector<Solution*>solution_list);
	void recompute();
	std::vector<std::vector<int>>get_neighborhood();
};
#endif


/*
* Module: Standard particle swarm optimization in 2007
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
*/
#ifndef __PSO2007__
#define __PSO2007__
#include "Algorithm.h"
#include "Comparator.h"
/*
* Standard particle swarm optimization in 2007
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Bratton, D., and J. Kennedy. 2007. Defining a Standard for Particle Swarm Optimization.
* Paper presented at the 2007 IEEE Swarm Intelligence Symposium, 1-5 April 2007.
*/
class PSO2007 : public SwarmRoot {
private:
	double W_;
	double C_;
	int neighborhood_size_;
	double** velocity_;
	std::vector<Solution*>local_best_solutions_;
	std::vector<Solution*>best_neighbor_solutions_;
	AdaptiveRandomNeighborhood* adaptive_random_neighborhood_;
public:
	PSO2007(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PSO2007();
	void init_progress();
	Solution* get_best_neighbor(int index);
	std::vector<Solution*>update_position(std::vector<Solution*>population);
	void update_local_best(std::vector<Solution*>population);
	void evolve();
	void after_evolve();
};
#endif


/*
* Module: Standard particle swarm optimization in 2011
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
*/
#ifndef __PSO2011__
#define __PSO2011__
#include "Algorithm.h"
#include "Comparator.h"
#include "DensityEstimator.h"
/*
* Standard particle swarm optimization in 2011
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Clerc, M. (2011). Standard particle swarm optimisation. Technical Report.
* http://clerc.maurice.free.fr/pso/SPSO_descriptions.pdf
*/
class PSO2011 : public SwarmRoot {
private:
	double W_;
	double C_;
	double ChVel_;
	int neighborhood_size_;
	double** velocity_;
	std::vector<Solution*>local_best_solutions_;
	std::vector<Solution*>best_neighbor_solutions_;
	AdaptiveRandomNeighborhood* adaptive_random_neighborhood_;
public:
	PSO2011(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PSO2011();
	void init_progress();
	Solution* get_best_neighbor(int index);
	std::vector<Solution*>update_position(std::vector<Solution*>population);
	void update_local_best(std::vector<Solution*>population);
	void evolve();
	void after_evolve();
};
#endif


/*
* Module: Phasor particle swarm optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PSOPhasor__
#define __PSOPhasor__
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Phasor particle swarm optimization
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] Code by Nguyen Van Thieu is converted from matlab code (sent from author: Ebrahim Akbari)
* [3] Ghasemi, Mojtaba, Ebrahim Akbari, Abolfazl Rahimnejad, Seyed Ehsan Razavi, Sahand Ghavidel, and Li Li. 2019.
* "Phasor particle swarm optimization: a simple and efficient variant of PSO."
* Soft Computing 23 (19):9701-18. doi: 10.1007/s00500-018-3536-8.
*/
class PSOPhasor : public PSOBase {
private:
	double* delta_list_;
	double** velocity_;
	double** v_max_list_;
	double** v_min_list_;
	std::vector<Solution*>local_best_solutions_;
public:
	PSOPhasor(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PSOPhasor();
	void init_progress();
	std::vector<Solution*>update_position(std::vector<Solution*>population);
	void update_local_best(std::vector<Solution*>population);
};
#endif


/*
* Module: Discrete particle swarm optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __DiscretePSO__
#define __DiscretePSO__
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Discrete particle swarm optimization
* References:
* [1] Li, Zixiang, Mukund Nilakantan Janardhanan, Qiuhua Tang, and Peter Nielsen. 2016.
* "Co-evolutionary particle swarm optimization algorithm for two-sided robotic assembly line balancing problem."
* Advances in Mechanical Engineering 8 (9):1-14. doi: 10.1177/1687814016667907.
*/
class DiscretePSO : public SwarmRoot {
private:
	Crossover* crossover_operator_;
	Mutation* mutation_operator_;
	std::vector<Solution*>local_best_solutions_;
public:
	double w_k_;
	double c1_;
	DiscretePSO(Problem* problem,
		int population_size,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~DiscretePSO();
	void init_progress();
	std::vector<Solution*>update_position(std::vector<Solution*>population);
	void update_local_best(std::vector<Solution*>population);
	void evolve();
};
#endif