/*
* Module: Multi-objective simulated annealing
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MSAA__
#define __MSAA__
#include "SA.h"
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Multi-objective simulated annealing
* References:
* [1] Cakir, Burcin, Fulya Altiparmak, and Berna Dengiz. 2011. "Multi-objective optimization of a stochastic assembly line balancing: A hybrid simulated annealing algorithm."
* Computers & Industrial Engineering 60 (3):376-84. doi: http://dx.doi.org/10.1016/j.cie.2010.08.013.
*/
class MSAA : public SABase {
public:
	int non_improvement_time_limit_;
	int non_improvement_time_;
	Archive* leaders_archive_;
public:
	MSAA(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MSAA();
	virtual void init_progress();
	virtual void evolve();
	virtual void restart();
	virtual void after_initialization();
	virtual void after_evolve();
	virtual std::vector<Solution*>get_result();
};
#endif


/*
* Module: Restarted simulated annealing
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __MRSA__
#define __MRSA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Restarted simulated annealing
* References:
* [1] Li, Zixiang, Qiuhua Tang, and LiPing Zhang. 2016. "Minimizing energy consumption and cycle time in two-sided robotic assembly line systems using restarted simulated annealing algorithm."
* Journal of Cleaner Production 135:508-22. doi: http://dx.doi.org/10.1016/j.jclepro.2016.06.131.
*/
class MRSA : public MSAA {
private:
	DensityEstimator* density_estimator_;
public:
	MRSA(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~MRSA();
	void restart();
};
#endif


/*
* Module: Improved restarted simulated annealing
* Creator:
* Chenyu Zheng, Wuhan University of Science and Technology, z173570209@163.com;
* Please contact me (z173570209@163.com) freely if you find some mistakes or verify that this module is correct;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Chenyu Zheng, Wuhan University of Science and Technology, z173570209@163.com;
* [2] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __IMRSA__
#define __IMRSA__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "Ranking.h"
#include "DensityEstimator.h"
#include "Archive.h"
/*
* Improved restarted simulated annealing
* References:
* [1] Zheng Chenyu, Li, Zixiang, Zhang, Zikai, LiPing Zhang and Tang, Qiuhua. 2024. "Multi-objective restarted simulated annealing algorithm for assembly line balancing problem with collaborative robots considering ergonomics risks."
* Flexible Service  and Manufacturing Journal, under review.
*/
class IMRSA : public MSAA {
private:
	DensityEstimator* density_estimator_;
public:
	IMRSA(Problem* problem,
		Mutation* mutation,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~IMRSA();
	void evolve();
	void restart();
};
#endif