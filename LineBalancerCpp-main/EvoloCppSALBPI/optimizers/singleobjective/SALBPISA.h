/*
* Module: Simulated annealing utilizing station-oriented encoding
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIIntergerSA__
#define __SALBPIIntergerSA__
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Simulated annealing utilizing station-oriented encoding
* References:
* [1] Otto, Alena, and Armin Scholl. 2011. "Incorporating ergonomic risks into assembly line balancing."
* European Journal of Operational Research 212 (2):277-86. doi: http://dx.doi.org/10.1016/j.ejor.2011.01.056.
*/
class SALBPIIntergerSA : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	Solution* solution_;
	int n_tasks;
	int ct;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<std::vector<short>>predecessors;
	std::vector<std::vector<short>>successors;
	int n_stations;
	int current_ct;
	std::vector<int>current_station_time;
	std::vector<int>new_station_time;
	std::vector<short>current_task_station;
	std::vector<short>new_task_station;
	std::vector<short>earliest_task_station;
	std::vector<short>latest_task_station;
	SALBPIIntergerSA(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIIntergerSA();
	void initialization();
	void init_progress();
	void reduce_station();
	int check_assignment(std::vector<short>task_station, int n_stations, int max_cycle_time);
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif


/*
* Module: Simulated annealing utilizing station-oriented encoding
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PointerSALBPIIntergerSA__
#define __PointerSALBPIIntergerSA__
#include "PseudoRandom.h"
#include <SALBPI_problems.h>
#include "Mutation.h"
#include "Algorithm.h"
/*
* Simulated annealing utilizing station-oriented encoding
* References:
* [1] Otto, Alena, and Armin Scholl. 2011. "Incorporating ergonomic risks into assembly line balancing."
* European Journal of Operational Research 212 (2):277-86. doi: http://dx.doi.org/10.1016/j.ejor.2011.01.056.
*/
class PointerSALBPIIntergerSA : public SwarmRoot {
public:
	double temperature_start_;
	double temperature_;
	int sub_max_iteration_;
	double minimum_temperature_;
	double cooling_rate_;
	Solution* solution_;
	int n_tasks;
	int ct;
	int* t;
	char** imm_precedence_matrix;
	char** all_precedence_matrix;
	short** predecessors;
	short** successors;
	int n_stations;
	int current_ct;
	int* current_station_time;
	int* new_station_time;
	short* current_task_station;
	short* new_task_station;
	short* earliest_task_station;
	short* latest_task_station;
	PointerSALBPIIntergerSA(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIIntergerSA();
	void initialization();
	void init_progress();
	void reduce_station();
	int check_assignment(short* task_station, int n_stations, int max_cycle_time);
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif