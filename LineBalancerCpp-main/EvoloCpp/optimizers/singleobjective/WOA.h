/*
* Module: Basic whale optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __WOABase__
#define __WOABase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic whale optimization algorithm
* References:
* [1] Initial code built based on https:// github.com/adajani/jMetalCpp by Antonio J. Nebro <antonio@lcc.uma.es>,
* Juan J. Durillo <durillo@lcc.uma.es>,Esteban L¨®pez-Camacho <esteban@lcc.uma.es>
* [2] https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [3] https://github.com/7ossam81/EvoloPy, Hossam Faris etc., hossam.faris@ju.edu.jo (H. Faris)
* [3] Mirjalili, Seyedali, and Andrew Lewis. 2016. "The Whale Optimization Algorithm."
* Advances in Engineering Software 95:51-67. doi: https://doi.org/10.1016/j.advengsoft.2016.01.008.
*/
class WOABase : public SwarmRoot {
public:
	WOABase(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	virtual ~WOABase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
};
#endif


/*
* Module: Hybrid improved whale optimization algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __WOAHI__
#define __WOAHI__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Hybrid improved whale optimization algorithm
* References:
* [1] Initial code built based on https://github.com/thieu1995/mealpy, Nguyen Van Thieu,nguyenthieu2102@gmail.com
* [2] Tang, C., W. Sun, W. Wu, and M. Xue. 2019. A hybrid improved whale optimization algorithm.
* Paper presented at the 2019 IEEE 15th International Conference on Control and Automation (ICCA), 16-19 July 2019.
*/
class WOAHI : public WOABase {
public:
	int non_improvement_time_limit_;
	int non_improvement_time_;
	int number_of_new_solutions_;
	WOAHI(Problem* problem,
		int population_size,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~WOAHI();
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	void restart();
	void evolve();
	void after_evolve();
};
#endif