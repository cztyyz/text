#ifndef __Algorithm__
#define __Algorithm__
#include <string>
#include <vector>
#include "Solution.h"
#include "Problem.h"
#include "Operator.h"
#include "TerminationCriterion.h"
class Algorithm {
public:
	Algorithm(Problem* problem);
	virtual ~Algorithm() = 0;

	unsigned int population_size_;
	unsigned int offspring_population_size_;
	Problem* problem_;
	std::vector<Solution*>solutions_;
	std::vector<std::vector<Solution*>>sub_solutions_;
	unsigned int evaluations_;
	unsigned int iterations_;
	clock_t start_computing_time_;
	double total_computing_time_;
	std::map<std::string, Operator*>operators_;
	std::map<std::string, void*>input_parameters_;
	std::map<std::string, void*>observable_data_;
	std::string algorithm_name_;
	PseudoRandom* random_;

	void add_operator(std::string name, Operator* operator_);
	Operator* get_operator(std::string name);
	void set_input_parameter(std::string name, void* value);
	void* get_input_parameter(std::string name);
	void* get_input_parameter(std::string name, void* defaultValue);
	virtual Solution* create_solution() = 0;
	virtual void evaluate_solution(Solution* solution) = 0;
	virtual std::vector<Solution*>create_initial_solutions(int population_size = 0) = 0;
	virtual void evaluate(std::vector<Solution*>solution_list) = 0;
	virtual void initialization() = 0;
	virtual void init_progress() = 0;
	virtual void evolve() = 0;
	virtual void update_progress() = 0;
	virtual bool stopping_condition_is_met() = 0;
	virtual void run() = 0;
	virtual std::vector<Solution*>get_result() = 0;
	virtual void after_initialization() = 0;
	virtual void after_evolve() = 0;
	std::string get_name();
};
#endif 


#ifndef __SwarmRoot__
#define __SwarmRoot__
#include "PointerOperator.h"
#include "Problem.h"
#include "Operator.h"
#include "Selection.h"
#include "Comparator.h"
#include "Replacement.h"
#include "Restart.h"
#include "SortPopulation.h"
#include "Archive.h"
class SwarmRoot :public Algorithm {
public:
	Solution* p_best_;
	Solution* g_best_;
	unsigned int max_evaluations_;
	unsigned int max_iterations_;
	Comparator* comparator_;
	Comparator* identical_solutions_comparator_;
	Selection* best_solution_selection_;
	Selection* worst_solution_selection_;
	SortPopulation* sort_population_;
	Replacement* replacement_operator_;
	Restart* restart_operator_;
	TerminationCriterion* termination_criterion_;
	NonDominatedSolutionsArchive* result_archive_;
	SwarmRoot(Problem* problem, int population_size = 100);
	~SwarmRoot();
	Solution* create_solution();
	void evaluate_solution(Solution* solution);
	std::vector<Solution*>create_initial_solutions(int population_size = 0);
	void evaluate(std::vector<Solution*>solution_list);
	virtual std::vector<Solution*>selection(std::vector<Solution*>population);
	virtual std::vector<Solution*>reproduction(std::vector<Solution*>solution_set);
	virtual std::vector<Solution*>replacement(std::vector<Solution*>solution_set, std::vector<Solution*>offsprings);
	virtual void initialization();
	virtual void init_progress();
	virtual void evolve();
	virtual void update_progress();
	virtual bool stopping_condition_is_met();
	virtual void run();
	virtual void after_initialization();
	virtual void after_evolve();
	virtual std::vector<Solution*>get_result();
};
#endif


#ifndef __QLearning__
#define __QLearning__
class QLearning {
public:
	double e_greedy_;
	double learning_rate_;
	double reward_decay_;
	int current_state_index;
	int next_state_index;
	int selected_action_index;
	double reward_value;
	std::vector<double>current_state;
	std::vector<std::vector<double>>action_set_;
	std::vector<std::vector<double>>state_set_;
	std::vector<std::vector<double>>q_table_;
	PseudoRandom* random_;

	QLearning(std::vector<std::vector<double>>action_set, std::vector<std::vector<double>>state_set);
	~QLearning();
	int select_action_and_return_index(int state_index);
	void update_q_table(int selected_action_index, int  current_state_index, int next_state_index, double reward_value);
};
#endif
