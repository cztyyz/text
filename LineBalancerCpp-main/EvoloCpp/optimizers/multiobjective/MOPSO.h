/*
* Module: OMOPSO (Multi-objective particle swarm optimization)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __OMOPSO__
#define __OMOPSO__
#include "PseudoRandom.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* OMOPSO (Multi-objective particle swarm optimization)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy; Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [3] Coello, C. A. C., G. T. Pulido, and M. S. Lechuga. 2004. "Handling multiple objectives with particle swarm
* optimization."IEEE transactions on evolutionary computation 8 (3):256-79. doi: 10.1109/TEVC.2004.826067.
*/
class OMOPSO : public SwarmRoot {
private:
	double r1_max_;
	double r1_min_;
	double r2_max_;
	double r2_min_;
	double c1_max_;
	double c1_min_;
	double c2_max_;
	double c2_min_;
	double w_max_;
	double w_min_;
	double change_velocity1_;
	double change_velocity2_;
	double** velocity_;
	std::vector<Solution*>local_best_solutions_;

	Mutation* uniform_mutation_;
	Mutation* non_uniform_mutation_;
	BoundedArchive* leaders_archive_;
	NonDominatedSolutionsArchive* epsilon_archive_;
	Comparator* dominance_comparator_;
public:
	OMOPSO(Problem* problem,
		int population_size,
		Mutation* uniform_mutation,
		Mutation* non_uniform_mutation,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~OMOPSO();
	void init_progress();
	std::vector<Solution*>update_position(std::vector<Solution*>population);
	void update_local_best(std::vector<Solution*>population);
	std::vector<Solution*> perturbation(std::vector<Solution*>population);
	Solution* select_global_best();
	void evolve();
	void after_initialization();
	void after_evolve();
	void update_progress();
	std::vector<Solution*>get_result();
};
#endif


/*
* Module: SMPSO (A new PSO-based metaheuristic)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SMPSO__
#define __SMPSO__
#include "PseudoRandom.h"
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* SMPSO (A new PSO-based metaheuristic)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/jMetal/jMetalPy; Antonio Ben¨ªtez-Hidalgo <antonio.b@uma.es>, Julian Blank <blankjul@egr.msu.edu>
* [3] Nebro, A. J., J. J. Durillo, J. Garcia-Nieto, C. A. Coello Coello, F. Luna, and E. Alba. 2009.
* SMPSO: A new PSO-based metaheuristic for multi-objective optimization. Paper presented at the 2009 IEEE Symposium on
* Computational Intelligence in Multi-Criteria Decision-Making(MCDM), 30 March-2 April 2009.
*/
class SMPSO : public SwarmRoot {
public:
	double r1_max_;
	double r1_min_;
	double r2_max_;
	double r2_min_;
	double c1_max_;
	double c1_min_;
	double c2_max_;
	double c2_min_;
	double w_max_;
	double w_min_;
	double change_velocity1_;
	double change_velocity2_;
	double* v_max_;
	double* v_min_;
	double** velocity_;
	std::vector<Solution*>local_best_solutions_;

	Mutation* mutation_operator_;
	BoundedArchive* leaders_archive_;
	Comparator* dominance_comparator_;

	SMPSO(Problem* problem,
		int population_size,
		Mutation* mutation,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SMPSO();
	virtual void init_progress();
	virtual double __inertia_weight(double wmax);
	virtual double __constriction_coefficient(double c1, double c2);
	virtual double __velocity_constriction(double value, double* v_max, double* v_min, int variable_index);
	virtual std::vector<Solution*>update_position(std::vector<Solution*>population);
	virtual void update_local_best(std::vector<Solution*>population);
	virtual std::vector<Solution*> perturbation(std::vector<Solution*>population);
	virtual Solution* select_global_best();
	virtual void evolve();
	virtual void after_initialization();
	virtual void after_evolve();
	virtual void update_progress();
	virtual std::vector<Solution*>get_result();
};
#endif


/*
* Module: SMPSOhv (leader selection strategies in a multi-objective Particle Swarm Optimizer)
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SMPSOhv__
#define __SMPSOhv__
#include "Crossover.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "DensityEstimator.h"
#include "QualityIndicator.h"
#include "Archive.h"
/*
* SMPSOhv (leader selection strategies in a multi-objective particle swarm optimizer)
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Nebro, A. J., J. J. Durillo, and C. A. C. Coello. 2013. Analysis of leader selection strategies in a multi-objective
* Particle Swarm Optimizer. Paper presented at the 2013 IEEE Congress on Evolutionary Computation, 20-23 June 2013.
*/
class SMPSOhv : public SMPSO {
public:
	SMPSOhv(Problem* problem,
		int population_size,
		Mutation* mutation,
		BoundedArchive* leaders_archive,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SMPSOhv();
};
#endif