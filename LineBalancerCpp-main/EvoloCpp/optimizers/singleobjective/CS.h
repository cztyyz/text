/*
* Module: Basic cuckoo search algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology,
* https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __CSBase__
#define __CSBase__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Basic cuckoo search algorithm
* References:
* [1] Li, Zixiang, Nilanjan Dey, Amira S. Ashour, and Qiuhua Tang. 2018. "Discrete cuckoo search algorithms for two-sided robotic assembly line balancing problem."
* Neural Computing & Applications 30 (9):2685-96. doi: 10.1007/s00521-017-2855-5.
*/
class CSBase : public SwarmRoot {
public:
	Mutation* mutation_operator_;
	double abandon_rate_;
	CSBase(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~CSBase();
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void abandon_phase();
	virtual void evolve();
};
#endif


/*
* Module: Discrete cuckoo search algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology,
* https://www.researchgate.net/profile/Zixiang-Li-2,  zixiangliwust@gmail.com;
*/
#ifndef __DCS__
#define __DCS__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Discrete cuckoo search algorithm
* References:
* [1] Li, Zixiang, Nilanjan Dey, Amira S. Ashour, and Qiuhua Tang. 2018. "Discrete cuckoo search algorithms for two-sided robotic assembly line balancing problem."
* Neural Computing & Applications 30 (9):2685-96. doi: 10.1007/s00521-017-2855-5.
*/
class DCS : public CSBase {
public:
	DCS(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~DCS();
	void abandon_phase();
};
#endif


/*
* Module: Improved cuckoo search algorithm
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __ICS__
#define __ICS__
#include <math.h>
#include "PseudoRandom.h"
#include "Algorithm.h"
/*
* Improved cuckoo search algorithm
* References:
* [1] Li, Zixiang, and Mukund Nilakantan Janardhanan. 2021. "Modelling and solving profit-oriented U-shaped partial disassembly line balancing problem."
* Expert Systems with Applications 183:115431. doi: https://doi.org/10.1016/j.eswa.2021.115431.
*/
class ICS : public CSBase {
public:
	int neighbour_size_;
	double local_search_probability_;
	int scout_time_;
	ICS(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~ICS();
	std::vector<Solution*>selection(std::vector<Solution*>population);
	std::vector<Solution*>reproduction(std::vector<Solution*>population);
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void abandon_phase();
	void local_search();
	void evolve();
	void after_evolve();
};
#endif