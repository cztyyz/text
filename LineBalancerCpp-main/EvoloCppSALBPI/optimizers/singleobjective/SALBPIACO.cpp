#include "SALBPIACO.h"

SALBPIPermutationACO::SALBPIPermutationACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_SALB_problem_ = (AntSALBPI*)problem;
	termination_criterion_ = termination_criterion;
	t0_ = 5.0;
	Q_ = 50;
	rho_ = 0.1;	
}
SALBPIPermutationACO::~SALBPIPermutationACO() {
	first_task_prob.clear();
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].clear();
	}
	task_task_prob.clear();
}
void SALBPIPermutationACO::initialization() {
	first_task_prob.resize(ant_SALB_problem_->number_of_variables_, t0_);	
	task_task_prob.resize(ant_SALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].resize(ant_SALB_problem_->number_of_variables_, t0_);
	}
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void SALBPIPermutationACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void SALBPIPermutationACO::update_probability_matrix() {
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		first_task_prob[i] = (1 - rho_) * first_task_prob[i] + rho_ * t0_;
	}
	int m = (int)g_best_->get_value(0);
	first_task_prob[m] = (1 - rho_) * first_task_prob[m] + rho_ * Q_ / g_best_->objectives_[1];
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int h = 0; h < ant_SALB_problem_->number_of_variables_; h++) {
			if (i != h) {
				task_task_prob[i][h] = (1 - rho_) * task_task_prob[i][h] + rho_ * t0_;
			}
		}
	}
	for (int i = 1; i < ant_SALB_problem_->number_of_variables_; i++) {
		int m = (int)g_best_->get_value(i - 1);
		int n = (int)g_best_->get_value(i);
		task_task_prob[m][n] = (1 - rho_) * task_task_prob[m][n] + rho_ * Q_ / g_best_->objectives_[1];
	}
}
void SALBPIPermutationACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


SALBPIIntergerACO::SALBPIIntergerACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_SALB_problem_ = (AntSALBPI*)problem;
	termination_criterion_ = termination_criterion;
	tau_min_ = 0.01;
	tau_max_ = 0.99;
	rho_ = 0.1;
	task_station_prob.resize(ant_SALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].resize(ant_SALB_problem_->number_of_variables_, 0.5);
	}
}
SALBPIIntergerACO::~SALBPIIntergerACO() {
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].clear();
	}
	task_station_prob.clear();
	task_station_prob.resize(ant_SALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].resize(ant_SALB_problem_->number_of_variables_, 0.5);
	}
}
void SALBPIIntergerACO::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void SALBPIIntergerACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void SALBPIIntergerACO::update_probability_matrix() {
	if (solutions_.size() >0) {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	}
	else {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = g_best_->__copy__();
	}
	int n_stations = (int)p_best_->objectives_[0];
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			if (p_best_->get_value(i) == j) {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] + rho_ * (1 - task_station_prob[i][j])), tau_max_);
			}
			else {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] - rho_ * task_station_prob[i][j]), tau_max_);
			}
		}
	}
	double convergence_factor = 0.0;
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			convergence_factor += min(tau_max_ - task_station_prob[i][j], task_station_prob[i][j] - tau_min_);
		}
	}
	convergence_factor = 2 * convergence_factor / (ant_SALB_problem_->number_of_variables_ * n_stations * (tau_max_ - tau_min_));
	if (convergence_factor < 0.05) {
		for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
			for (int j = 0; j < n_stations; j++) {
				task_station_prob[i][j] = 0.5;
			}
		}
	}
}
void SALBPIIntergerACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


PointerSALBPIPermutationACO::PointerSALBPIPermutationACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_SALB_problem_ = (PointerAntSALBPI*)problem;
	termination_criterion_ = termination_criterion;
	t0_ = 5.0;
	Q_ = 50;
	rho_ = 0.1;	
}
PointerSALBPIPermutationACO::~PointerSALBPIPermutationACO() {
	first_task_prob.clear();
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].clear();
	}
	task_task_prob.clear();
}
void PointerSALBPIPermutationACO::initialization() {
	first_task_prob.resize(ant_SALB_problem_->number_of_variables_, t0_);
	task_task_prob.resize(ant_SALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].resize(ant_SALB_problem_->number_of_variables_, t0_);
	}
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void PointerSALBPIPermutationACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void PointerSALBPIPermutationACO::update_probability_matrix() {
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		first_task_prob[i] = (1 - rho_) * first_task_prob[i] + rho_ * t0_;
	}
	int m = (int)g_best_->get_value(0);
	first_task_prob[m] = (1 - rho_) * first_task_prob[m] + rho_ * Q_ / g_best_->objectives_[1];
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int h = 0; h < ant_SALB_problem_->number_of_variables_; h++) {
			if (i != h) {
				task_task_prob[i][h] = (1 - rho_) * task_task_prob[i][h] + rho_ * t0_;
			}
		}
	}
	for (int i = 1; i < ant_SALB_problem_->number_of_variables_; i++) {
		int m = (int)g_best_->get_value(i - 1);
		int n = (int)g_best_->get_value(i);
		task_task_prob[m][n] = (1 - rho_) * task_task_prob[m][n] + rho_ * Q_ / g_best_->objectives_[1];
	}
}
void PointerSALBPIPermutationACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


PointerSALBPIIntergerACO::PointerSALBPIIntergerACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_SALB_problem_ = (PointerAntSALBPI*)problem;
	termination_criterion_ = termination_criterion;
	tau_min_ = 0.01;
	tau_max_ = 0.99;
	rho_ = 0.1;	
	task_station_prob.resize(ant_SALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].resize(ant_SALB_problem_->number_of_variables_, 0.5);
	}
}
PointerSALBPIIntergerACO::~PointerSALBPIIntergerACO() {
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].clear();
	}
	task_station_prob.clear();
}
void PointerSALBPIIntergerACO::initialization() {	
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void PointerSALBPIIntergerACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_SALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void PointerSALBPIIntergerACO::update_probability_matrix() {
	if (solutions_.size() >0) {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	}
	else {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = g_best_->__copy__();
	}
	int n_stations = (int)p_best_->objectives_[0];
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			if (p_best_->get_value(i) == j) {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] + rho_ * (1 - task_station_prob[i][j])), tau_max_);
			}
			else {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] - rho_ * task_station_prob[i][j]), tau_max_);
			}
		}
	}
	double convergence_factor = 0.0;
	for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			convergence_factor += min(tau_max_ - task_station_prob[i][j], task_station_prob[i][j] - tau_min_);
		}
	}
	convergence_factor = 2 * convergence_factor / (ant_SALB_problem_->number_of_variables_ * n_stations * (tau_max_ - tau_min_));
	if (convergence_factor < 0.05) {
		for (int i = 0; i < ant_SALB_problem_->number_of_variables_; i++) {
			for (int j = 0; j < n_stations; j++) {
				task_station_prob[i][j] = 0.5;
			}
		}
	}
}
void PointerSALBPIIntergerACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


UALBPIPermutationACO::UALBPIPermutationACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_UALB_problem_ = (AntUALBPI*)problem;
	termination_criterion_ = termination_criterion;
	t0_ = 5.0;
	Q_ = 50;
	rho_ = 0.1;	
}
UALBPIPermutationACO::~UALBPIPermutationACO() {
	first_task_prob.clear();
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].clear();
	}
	task_task_prob.clear();
}
void UALBPIPermutationACO::initialization() {
	first_task_prob.resize(ant_UALB_problem_->number_of_variables_, t0_);
	task_task_prob.resize(ant_UALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].resize(ant_UALB_problem_->number_of_variables_, t0_);
	}
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void UALBPIPermutationACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void UALBPIPermutationACO::update_probability_matrix() {
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		first_task_prob[i] = (1 - rho_) * first_task_prob[i] + rho_ * t0_;
	}
	int m = (int)g_best_->get_value(0);
	first_task_prob[m] = (1 - rho_) * first_task_prob[m] + rho_ * Q_ / g_best_->objectives_[1];
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int h = 0; h < ant_UALB_problem_->number_of_variables_; h++) {
			if (i != h) {
				task_task_prob[i][h] = (1 - rho_) * task_task_prob[i][h] + rho_ * t0_;
			}
		}
	}
	for (int i = 1; i < ant_UALB_problem_->number_of_variables_; i++) {
		int m = (int)g_best_->get_value(i - 1);
		int n = (int)g_best_->get_value(i);
		task_task_prob[m][n] = (1 - rho_) * task_task_prob[m][n] + rho_ * Q_ / g_best_->objectives_[1];
	}
}
void UALBPIPermutationACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


UALBPIIntergerACO::UALBPIIntergerACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_UALB_problem_ = (AntUALBPI*)problem;
	termination_criterion_ = termination_criterion;
	tau_min_ = 0.01;
	tau_max_ = 0.99;
	rho_ = 0.1;	
	task_station_prob.resize(ant_UALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].resize(ant_UALB_problem_->number_of_variables_, 0.5);
	}
}
UALBPIIntergerACO::~UALBPIIntergerACO() {
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].clear();
	}
	task_station_prob.clear();
}
void UALBPIIntergerACO::initialization() {	
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void UALBPIIntergerACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void UALBPIIntergerACO::update_probability_matrix() {
	if (solutions_.size() >0) {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	}
	else {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = g_best_->__copy__();
	}
	int n_stations = (int)p_best_->objectives_[0];
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			if (p_best_->get_value(i) == j) {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] + rho_ * (1 - task_station_prob[i][j])), tau_max_);
			}
			else {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] - rho_ * task_station_prob[i][j]), tau_max_);
			}
		}
	}
	double convergence_factor = 0.0;
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			convergence_factor += min(tau_max_ - task_station_prob[i][j], task_station_prob[i][j] - tau_min_);
		}
	}
	convergence_factor = 2 * convergence_factor / (ant_UALB_problem_->number_of_variables_ * n_stations * (tau_max_ - tau_min_));
	if (convergence_factor < 0.05) {
		for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
			for (int j = 0; j < n_stations; j++) {
				task_station_prob[i][j] = 0.5;
			}
		}
	}
}
void UALBPIIntergerACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


PointerUALBPIPermutationACO::PointerUALBPIPermutationACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_UALB_problem_ = (PointerAntUALBPI*)problem;
	termination_criterion_ = termination_criterion;
	t0_ = 5.0;
	Q_ = 50;
	rho_ = 0.1;	
}
PointerUALBPIPermutationACO::~PointerUALBPIPermutationACO() {
	first_task_prob.clear();
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].clear();
	}
	task_task_prob.clear();
}
void PointerUALBPIPermutationACO::initialization() {
	first_task_prob.resize(ant_UALB_problem_->number_of_variables_, t0_);
	task_task_prob.resize(ant_UALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_task_prob[i].resize(ant_UALB_problem_->number_of_variables_, t0_);
	}
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void PointerUALBPIPermutationACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution1(first_task_prob, task_task_prob);
		solutions_.push_back(solution);
	}
}
void PointerUALBPIPermutationACO::update_probability_matrix() {
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		first_task_prob[i] = (1 - rho_) * first_task_prob[i] + rho_ * t0_;
	}
	int m = (int)g_best_->get_value(0);
	first_task_prob[m] = (1 - rho_) * first_task_prob[m] + rho_ * Q_ / g_best_->objectives_[1];
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int h = 0; h < ant_UALB_problem_->number_of_variables_; h++) {
			if (i != h) {
				task_task_prob[i][h] = (1 - rho_) * task_task_prob[i][h] + rho_ * t0_;
			}
		}
	}
	for (int i = 1; i < ant_UALB_problem_->number_of_variables_; i++) {
		int m = (int)g_best_->get_value(i - 1);
		int n = (int)g_best_->get_value(i);
		task_task_prob[m][n] = (1 - rho_) * task_task_prob[m][n] + rho_ * Q_ / g_best_->objectives_[1];
	}
}
void PointerUALBPIPermutationACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


PointerUALBPIIntergerACO::PointerUALBPIIntergerACO(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Ant colony optimization";
	ant_UALB_problem_ = (PointerAntUALBPI*)problem;
	termination_criterion_ = termination_criterion;
	tau_min_ = 0.01;
	tau_max_ = 0.99;
	rho_ = 0.1;	
	task_station_prob.resize(ant_UALB_problem_->number_of_variables_);
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].resize(ant_UALB_problem_->number_of_variables_, 0.5);
	}
}
PointerUALBPIIntergerACO::~PointerUALBPIIntergerACO() {
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		task_station_prob[i].clear();
	}
	task_station_prob.clear();
}
void PointerUALBPIIntergerACO::initialization() {	
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void PointerUALBPIIntergerACO::create_initial_solutions() {
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < population_size_; j++) {
		Solution* solution = ant_UALB_problem_->create_solution2(task_station_prob);
		solutions_.push_back(solution);
	}
}
void PointerUALBPIIntergerACO::update_probability_matrix() {
	if (solutions_.size() >0) {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	}
	else {
		if (p_best_ != NULL) {
			delete p_best_;
		}
		p_best_ = g_best_->__copy__();
	}
	int n_stations = (int)p_best_->objectives_[0];
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			if (p_best_->get_value(i) == j) {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] + rho_ * (1 - task_station_prob[i][j])), tau_max_);
			}
			else {
				task_station_prob[i][j] = min(max(tau_min_, task_station_prob[i][j] - rho_ * task_station_prob[i][j]), tau_max_);
			}
		}
	}
	double convergence_factor = 0.0;
	for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
		for (int j = 0; j < n_stations; j++) {
			convergence_factor += min(tau_max_ - task_station_prob[i][j], task_station_prob[i][j] - tau_min_);
		}
	}
	convergence_factor = 2 * convergence_factor / (ant_UALB_problem_->number_of_variables_ * n_stations * (tau_max_ - tau_min_));
	if (convergence_factor < 0.05) {
		for (int i = 0; i < ant_UALB_problem_->number_of_variables_; i++) {
			for (int j = 0; j < n_stations; j++) {
				task_station_prob[i][j] = 0.5;
			}
		}
	}
}
void PointerUALBPIIntergerACO::evolve() {
	update_probability_matrix();
	create_initial_solutions();
}


