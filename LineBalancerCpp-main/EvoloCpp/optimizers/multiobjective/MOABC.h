/*
* Module: Multi-objective artificial bee colony
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOABC__
#define __MOABC__
#include "ABC.h"
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Multi-objective artificial bee colony
* References:
* [1] Saif, Ullah, Zailin Guan, Weiqi Liu, Baoxi Wang, and Chaoyong Zhang. 2014.
* "Multi-objective artificial bee colony algorithm for simultaneous sequencing and balancing of mixed model assembly line."
* The International Journal of Advanced Manufacturing Technology 75 (9-12):1809-27.
*/
class MOABC : public ABCBase {
public:
	Replacement* employed_bee_replacement_operator_;
	Replacement* onlooker_replacement_operator_;
	MOABC(Problem* problem,
		int population_size,
		Selection* selection,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	virtual ~MOABC();
	virtual std::vector<Solution*>employed_bee_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual std::vector<Solution*>onlooker_selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>onlooker_reproduction(std::vector<Solution*>population);
	virtual std::vector<Solution*>onlooker_replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	virtual void evolve();
	virtual void after_initialization();
	virtual void after_evolve();
	virtual std::vector<Solution*>get_result();
};
#endif


/*
* Module: Improved multi-objective artificial bee colony
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IMOABC__
#define __IMOABC__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
/*
* Improved multi-objective artificial bee colony
* References:
* [1] Li, Zixiang, Mukund Nilakantan Janardhanan, and S. G. Ponnambalam. 2021. "Cost-oriented robotic assembly line balancing problem with setup times: multi-objective algorithms."
* Journal of Intelligent Manufacturing 32 (4):989-1007. doi: 10.1007/s10845-020-01598-7.
*/
class IMOABC : public MOABC {
public:
	Crossover* crossover_operator_;
	Archive* leaders_archive_;
	IMOABC(Problem* problem,
		int population_size,
		Selection* selection,
		Crossover* crossover,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IMOABC();
	void init_progress();
	std::vector<Solution*>employed_bee_reproduction(std::vector<Solution*>population);
	void scout_phase();
	void evolve();
};
#endif