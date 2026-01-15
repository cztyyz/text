#include "MOPSO.h"

OMOPSO::OMOPSO(Problem* problem, int population_size, Mutation* uniform_mutation, Mutation* non_uniform_mutation, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "OMOPSO";
	this->uniform_mutation_ = uniform_mutation;
	this->non_uniform_mutation_ = non_uniform_mutation;
	leaders_archive_ = leaders_archive;
	termination_criterion_ = termination_criterion;
	epsilon_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	dominance_comparator_ = new DominanceWithConstraintsComparator();
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	r1_max_ = 1.0;
	r1_min_ = 0.0;
	r2_max_ = 1.0;
	r2_min_ = 0.0;
	c1_max_ = 2.5;
	c1_min_ = 1.5;
	c2_max_ = 2.5;
	c2_min_ = 1.5;
	w_max_ = 0.5;
	w_min_ = 0.1;
	change_velocity1_ = -1;
	change_velocity2_ = -1;
}
OMOPSO::~OMOPSO() {
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}
	for (int i = 0; i < population_size_; i++) {
		delete local_best_solutions_[i];
		local_best_solutions_[i] = NULL;
	}
	local_best_solutions_.clear();
	if (uniform_mutation_ != NULL) {
		delete uniform_mutation_;
		uniform_mutation_ = NULL;
	}
	if (non_uniform_mutation_ != NULL) {
		delete non_uniform_mutation_;
		non_uniform_mutation_ = NULL;
	}
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
	if (epsilon_archive_ != NULL) {
		delete epsilon_archive_;
		epsilon_archive_ = NULL;
	}
}
void OMOPSO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	velocity_ = new double* [population_size_];
	for (int j = 0; j < population_size_; j++) {
		velocity_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			velocity_[j][i] = 0.0;
		}
	}
	for (int j = 0; j < solutions_.size(); j++) {
		if (leaders_archive_->add(solutions_[j])) {
			epsilon_archive_->add(solutions_[j]);
		}
	}
	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
	leaders_archive_->compute_density_estimator();
}
std::vector<Solution*>OMOPSO::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double r1, r2, w, c1, c2;
	for (int j = 0; j < population_size_; j++) {
		Solution* g_best = select_global_best();
		r1 = random_->rand_double(r1_min_, r1_max_);
		r2 = random_->rand_double(r2_min_, r2_max_);
		c1 = random_->rand_double(c1_min_, c1_max_);
		c2 = random_->rand_double(c2_min_, c2_max_);
		w = random_->rand_double(w_min_, w_max_);
		for (int i = 0; i < population[j]->number_of_variables_; i++) {
			velocity_[j][i] = w * velocity_[j][i] + c1 * r1 * (local_best_solutions_[j]->get_value(i) -
				population[j]->get_value(i)) +
				c2 * r2 * (g_best->get_value(i) - population[j]->get_value(i));
		}
		delete g_best;
		g_best = NULL;
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, population[j]->get_value(i) + velocity_[j][i]);
			if (offsprings[j]->get_value(i) < problem_->lower_bound_[i]) {
				offsprings[j]->set_value(i, problem_->lower_bound_[i]);
				velocity_[j][i] = velocity_[j][i] * -1.0;
			}
			if (offsprings[j]->get_value(i) > problem_->upper_bound_[i]) {
				offsprings[j]->set_value(i, problem_->upper_bound_[i]);
				velocity_[j][i] = velocity_[j][i] * -1.0;
			}
		}
		problem_->remedy_solution(offsprings[j]);
	}
	return offsprings;
}
void OMOPSO::update_local_best(std::vector<Solution*>population) {
	for (int i = 0; i < population.size(); i++) {
		int flag = dominance_comparator_->compare(population[i], local_best_solutions_[i]);
		if (flag != 1) {
			delete local_best_solutions_[i];
			local_best_solutions_[i] = population[i]->__copy__();
		}
	}
}
std::vector<Solution*> OMOPSO::perturbation(std::vector<Solution*>population) {
	non_uniform_mutation_->set_parameter("current_iteration", &iterations_);
	for (int i = 0; i < population.size(); i++) {
		if (i % 3 == 0) {
			Solution* new_solution = non_uniform_mutation_->execute(population[i]);
			delete population[i];
			population[i] = new_solution;
		}
		else if (i % 3 == 1) {
			Solution* new_solution = uniform_mutation_->execute(population[i]);
			delete population[i];
			population[i] = new_solution;
		}
	}
	return population;
}
Solution* OMOPSO::select_global_best() {
	Solution* g_best;
	if (leaders_archive_->solution_list_.size() > 2) {
		int idx1 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		int idx2 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		Solution* solution1 = leaders_archive_->solution_list_[idx1];
		Solution* solution2 = leaders_archive_->solution_list_[idx2];
		if (leaders_archive_->comparator_->compare(solution1, solution2) < 1) {
			g_best = solution1->__copy__();
		}
		else {
			g_best = solution2->__copy__();
		}
	}
	else {
		g_best = leaders_archive_->solution_list_[0]->__copy__();
	}
	return g_best;
}
void OMOPSO::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	offsprings = perturbation(offsprings);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(offsprings);
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}
void OMOPSO::update_progress() {
	evaluations_ += offspring_population_size_;
	iterations_ += 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / CLOCKS_PER_SEC;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	//std::cout << "Evaluations number = " << evaluations_ << std::endl;

	for (int j = 0; j < solutions_.size(); j++) {
		if (leaders_archive_->add(solutions_[j])) {
			epsilon_archive_->add(solutions_[j]);
		}
	}
	leaders_archive_->compute_density_estimator();
}
void OMOPSO::after_initialization() {
	// Optional: Implementation if needed
}
void OMOPSO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>OMOPSO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}


SMPSO::SMPSO(Problem* problem, int population_size, Mutation* mutation, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "SMPSO";
	leaders_archive_ = leaders_archive;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	dominance_comparator_ = new DominanceWithConstraintsComparator();
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	r1_max_ = 1.0;
	r1_min_ = 0.0;
	r2_max_ = 1.0;
	r2_min_ = 0.0;
	c1_max_ = 2.5;
	c1_min_ = 1.5;
	c2_max_ = 2.5;
	c2_min_ = 1.5;
	w_max_ = 0.1;
	w_min_ = 0.1;
	change_velocity1_ = -1;
	change_velocity2_ = -1;	
}
SMPSO::~SMPSO() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
	if (v_max_ != NULL) {
		delete[] v_max_;
		v_max_ = NULL;
	}
	if (v_min_ != NULL) {
		delete[] v_min_;
		v_min_ = NULL;
	}
	for (int i = 0; i < population_size_; i++) {
		delete local_best_solutions_[i];
		local_best_solutions_[i] = NULL;
	}
	local_best_solutions_.clear();
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
}
void SMPSO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	v_max_ = new double[problem_->number_of_variables_];
	v_min_ = new double[problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		v_max_[i] = (problem_->upper_bound_[i] - problem_->lower_bound_[i]) / 2.0;
		v_min_[i] = -v_max_[i];
	}
	velocity_ = new double* [population_size_];
	for (int j = 0; j < population_size_; j++) {
		velocity_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			velocity_[j][i] = 0.0;
		}
	}
	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
	for (int j = 0; j < solutions_.size(); j++) {
		leaders_archive_->add(solutions_[j]);
	}
	leaders_archive_->compute_density_estimator();
}
double SMPSO::__inertia_weight(double wmax) {
	return wmax;
}
double SMPSO::__constriction_coefficient(double c1, double c2) {
	double rho = c1 + c2;
	if (rho <= 4) {
		return 1.0;
	}
	else {
		return 2 / (2 - rho - sqrt(pow(rho, 2.0) - 4.0 * rho));
	}
}
double SMPSO::__velocity_constriction(double value, double* v_max, double* v_min, int variable_index) {
	double result = value;
	if (value > v_max[variable_index]) {
		result = v_max[variable_index];
	}
	if (value < v_min[variable_index]) {
		result = v_min[variable_index];
	}
	return result;
}
std::vector<Solution*>SMPSO::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double r1, r2, w, c1, c2;
	for (int j = 0; j < population_size_; j++) {
		Solution* g_best = select_global_best();
		r1 = random_->rand_double(r1_min_, r1_max_);
		r2 = random_->rand_double(r2_min_, r2_max_);
		c1 = random_->rand_double(c1_min_, c1_max_);
		c2 = random_->rand_double(c2_min_, c2_max_);
		w = random_->rand_double(w_min_, w_max_);
		for (int i = 0; i < population[j]->number_of_variables_; i++) {
			velocity_[j][i] = __velocity_constriction(__constriction_coefficient(c1, c2) * (__inertia_weight(w_max_) * velocity_[j][i] + c1 * r1 * (local_best_solutions_[j]->get_value(i) - population[j]->get_value(i)) + c2 * r2 * (g_best->get_value(i) - population[j]->get_value(i))), v_max_, v_min_, i);
		}
		delete g_best;
		g_best = NULL;
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, population[j]->get_value(i) + velocity_[j][i]);
			if (offsprings[j]->get_value(i) < problem_->lower_bound_[i]) {
				offsprings[j]->set_value(i, problem_->lower_bound_[i]);
				velocity_[j][i] = velocity_[j][i] * change_velocity1_;
			}
			if (offsprings[j]->get_value(i) > problem_->upper_bound_[i]) {
				offsprings[j]->set_value(i, problem_->upper_bound_[i]);
				velocity_[j][i] = velocity_[j][i] * change_velocity2_;
			}
		}
	}
	return offsprings;
}
void SMPSO::update_local_best(std::vector<Solution*>population) {
	for (int i = 0; i < population.size(); i++) {
		int flag = dominance_comparator_->compare(population[i], local_best_solutions_[i]);
		if (flag != 1) {
			Solution* solution = population[i]->__copy__();
			delete local_best_solutions_[i];
			local_best_solutions_[i] = solution;
		}
	}
}
std::vector<Solution*> SMPSO::perturbation(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		if ((j % 6) == 0) {
			Solution* new_solution = mutation_operator_->execute(population[j]);
			delete population[j];
			population[j] = new_solution;
		}
	}
	return population;
}
Solution* SMPSO::select_global_best() {
	Solution* g_best;
	if (leaders_archive_->solution_list_.size() > 2) {
		int idx1 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		int idx2 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		Solution* solution1 = leaders_archive_->solution_list_[idx1];
		Solution* solution2 = leaders_archive_->solution_list_[idx2];
		if (leaders_archive_->comparator_->compare(solution1, solution2) < 1) {
			g_best = solution1->__copy__();
		}
		else {
			g_best = solution2->__copy__();
		}
	}
	else {
		g_best = leaders_archive_->solution_list_[0]->__copy__();
	}
	return g_best;
}
void SMPSO::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	offsprings = perturbation(offsprings);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(offsprings);
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}
void SMPSO::update_progress() {
	evaluations_ += offspring_population_size_;
	iterations_ += 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / CLOCKS_PER_SEC;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	for (int j = 0; j < solutions_.size(); j++) {
		leaders_archive_->add(solutions_[j]);
	}
	leaders_archive_->compute_density_estimator();
}
void SMPSO::after_initialization() {
	// Optional: Implementation if needed
}
void SMPSO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>SMPSO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}


SMPSOhv::SMPSOhv(Problem* problem, int population_size, Mutation* mutation, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : SMPSO(problem, population_size, mutation, leaders_archive, termination_criterion) {
	algorithm_name_ = "SMPSOhv";
}
SMPSOhv::~SMPSOhv() {
}