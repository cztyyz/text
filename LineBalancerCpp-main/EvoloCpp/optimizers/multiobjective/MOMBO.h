/*
* Module: Multi-objective migrating bird optimization
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MOMBO__
#define __MOMBO__
#include "MBO.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"

/*
* Multi-objective migrating bird optimization
* References:
* [1] Zixiang Li, Mukund Nilakantan Janardhanan, Qiuhua Tang. 2021.
* "Multi-objective migrating bird optimization algorithm for cost-oriented assembly line balancing problem with collaborative robots."
* Neural Computing and Applications, 33(14):8575-8596.
*/
class MOMBO : public MBOBase {
private:
	DensityEstimator* density_estimator_;
public:
	int scout_time_;
	std::vector<Solution*>offsprings_;
	Archive* leaders_archive_;
	MOMBO(Problem* problem,
		int population_size,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MOMBO();
	void init_progress();
	void leader_improvement();
	void population_improvement();
	std::vector<Solution*>replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings);
	void scout_phase();
	void evolve();
	void after_initialization();
	void after_evolve();	
	std::vector<Solution*>get_result();
};
#endif