/*
* Module: Tabu search utilizing station-oriented encoding [see 2.6. Simple-Tabu in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __PointerSALBPIIIntergerTS__
#define __PointerSALBPIIIntergerTS__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "SALBPII_problems.h"
/*
* Tabu search utilizing station-oriented encoding [see 2.6. Simple-Tabu in Pape 2015]
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class PointerSALBPIIIntergerTS : public SwarmRoot {
public:
	int tabu_length;
	std::vector<std::vector<int>>tabu_list;
	Solution* solution_;
	int n_tasks;
	int max_n_stations;
	int* t;
	char** imm_precedence_matrix;
	char** all_precedence_matrix;
	short** predecessors;
	short** successors;
	int root_ct_lb;
	int current_ct;
	int current_score;
	int* current_station_time;
	int* new_station_time;
	short* current_task_station;
	short* new_task_station;
	short* earliest_task_station;
	short* latest_task_station;
	RouletteWheelSelection* roulette_wheel_selection_;
	PointerSALBPIIIntergerTS(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~PointerSALBPIIIntergerTS();
	void initialization();
	void init_progress();
	int check_assignment(short* task_station, int n_stations, int max_cycle_time);
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif


/*
* Module: Tabu search utilizing station-oriented encoding [see 2.6. Simple-Tabu in Pape 2015]
* Creator:
* Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
* Please contact me (zixiangliwust@gmail.com) freely if you find some mistakes or verify that this module is correct;
* Modified or confirmed by the researchers listed as follows[Hoping for 10 researchers to confirm the codes]:
* [1] Zixiang Li, Wuhan University of Science and Technology, https://www.researchgate.net/profile/Zixiang-Li-2, zixiangliwust@gmail.com;
*/
#ifndef __SALBPIIIntergerTS__
#define __SALBPIIIntergerTS__
#include "PseudoRandom.h"
#include "Mutation.h"
#include "Algorithm.h"
#include "SALBPII_problems.h"
/*
* Tabu search utilizing station-oriented encoding [see 2.6. Simple-Tabu in Pape 2015]
* References:
* [1] Pape, Tom. 2015. "Heuristics and lower bounds for the simple assembly line balancing problem type 1: Overview, computational tests and improvements."
* European Journal of Operational Research 240 (1):32-42. doi: http://dx.doi.org/10.1016/j.ejor.2014.06.023.
*/
class SALBPIIIntergerTS : public SwarmRoot {
public:
	int tabu_length;
	std::vector<std::vector<int>>tabu_list;
	Solution* solution_;
	int n_tasks;
	int max_n_stations;
	std::vector<int>t;
	std::vector<std::vector<char>>imm_precedence_matrix;
	std::vector<std::vector<char>>all_precedence_matrix;
	std::vector<std::vector<short>>predecessors;
	std::vector<std::vector<short>>successors;
	int root_ct_lb;
	int current_ct;
	int current_score;
	std::vector<int>current_station_time;
	std::vector<int>new_station_time;
	std::vector<short>current_task_station;
	std::vector<short>new_task_station;
	std::vector<short>earliest_task_station;
	std::vector<short>latest_task_station;
	RouletteWheelSelection* roulette_wheel_selection_;
	SALBPIIIntergerTS(Problem* problem,
		TerminationCriterion* termination_criterion = new StoppingByEvaluations(10000)
	);
	~SALBPIIIntergerTS();
	void initialization();
	void init_progress();
	int check_assignment(std::vector<short>task_station, int n_stations, int max_cycle_time);
	void evolve();
	void after_initialization();
	void after_evolve();
};
#endif