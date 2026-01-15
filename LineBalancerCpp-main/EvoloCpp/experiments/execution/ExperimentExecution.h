#ifndef __ExperimentIndividual__
#define __ExperimentIndividual__
#include "Algorithm.h"
class ExperimentIndividual {
private:
	int algorithm_index_;
	int problem_index_;
	int num_run_;
	Algorithm* algorithm_;
public:
	ExperimentIndividual(Algorithm* algorithm, int algorithm_index, int problem_index, int num_run);
	~ExperimentIndividual();
	int get_algorithm_index();
	int get_problem_index();
	int get_num_run();
	Algorithm* get_algorithm();
};
#endif


#ifndef __ExperimentExecution__
#define __ExperimentExecution__
#include <string>
#include <vector>
#include <mutex>
#include <thread>
#include "Algorithm.h"
#include "RunExperiment.h"
#include "Experiment.h"
class ExperimentExecution : public Experiment {
public:
	std::vector<ExperimentIndividual*>experiment_individual_list_;
	int experiment_individual_list_index_;
	ExperimentExecution();
	void run_experiment(int number_of_threads);
	void run_experiment();
	virtual Algorithm* algorithm_settings(std::string problem_name, std::string algorithm_name) = 0;
};
#endif