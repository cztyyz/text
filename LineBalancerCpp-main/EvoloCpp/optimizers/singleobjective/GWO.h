/*
* Module: Basic grey wolf optimizer
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __GWOBase__
#define __GWOBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic grey wolf optimizer
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [4] https://www.mathworks.com/matlabcentral/fileexchange/44974-grey-wolf-optimizer-gwo?s_tid=FX_rc3_behav
* [5] Mirjalili, Seyedali, Seyed Mohammad Mirjalili, and Andrew Lewis. 2014. "Grey Wolf Optimizer."
* Advances in Engineering Software 69:46-61. doi: https://doi.org/10.1016/j.advengsoft.2013.12.007.
*/
class GWOBase : public SwarmRoot {
public:
	Solution* alpha_solution_;
	Solution* beta_solution_;
	Solution* delta_solution_;
	GWOBase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~GWOBase();
	virtual void init_progress();
	virtual void update_leaders();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
};
#endif


/*
* Module: Random walk grey wolf optimizer
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __GWORW__
#define __GWORW__
#include <string>
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Random walk grey wolf optimizer
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] Gupta, Shubham, and Kusum Deep. 2019. "A novel Random Walk Grey Wolf Optimizer."
* Swarm and Evolutionary Computation 44:101-12. doi: https://doi.org/10.1016/j.swevo.2018.01.001.
*/
class GWORW : public GWOBase {
public:
	GWORW(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~GWORW();
	std::vector<Solution*>random_walk();
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void evolve();
};
#endif