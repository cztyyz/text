#include "PSO.h"
#define _USE_MATH_DEFINES
#include <math.h>

PSOBase::PSOBase(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "PSOBase";
	termination_criterion_ = termination_criterion;
	c1 = 1.0;
	c2 = 2.0;
	r1_min_ = 0.0;
	r1_max_ = 1.0;
	r2_min_ = 0.0;
	r2_max_ = 1.0;
	w_min_ = 0.1;
	w_max_ = 0.9;
	velocity_ = NULL;
	v_max_ = NULL;
	v_min_ = NULL;
}
PSOBase::~PSOBase() {
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}
	if (v_max_ != NULL) {
		delete[] v_max_;
		v_max_ = NULL;
	}
	if (v_min_ != NULL) {
		delete[] v_min_;
		v_min_ = NULL;
	}
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
}
void  PSOBase::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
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
			velocity_[j][i] = random_->rand_double(v_min_[i], v_max_[i]);
		}
	}
}
std::vector<Solution*>PSOBase::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double wk = w_max_ - iterations_ * ((w_max_ - w_min_) / max_iterations_);
	for (int j = 0; j < population_size_; j++) {
		double r1 = random_->rand_double(r1_min_, r1_max_);
		double r2 = random_->rand_double(r2_min_, r2_max_);
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			velocity_[j][i] = wk * velocity_[j][i] + c1 * r1 * (local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i)) + c2 * r2 * (g_best_->get_value(i) -
				offsprings[j]->get_value(i));
			if (velocity_[j][i] < v_min_[i]) {
				velocity_[j][i] = v_min_[i];
			}
			if (velocity_[j][i] > v_max_[i]) {
				velocity_[j][i] = v_max_[i];
			}
		}
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, offsprings[j]->get_value(i) + velocity_[j][i]);
		}
	}
	return offsprings;
}
void PSOBase::update_local_best(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		int flag = comparator_->compare(population[j], local_best_solutions_[j]);
		if (flag != 1) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = population[j]->__copy__();
		}
	}
}
void PSOBase::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < offsprings.size(); j++) {
		solutions_.push_back(offsprings[j]->__copy__());
	}
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}


AdaptiveRandomNeighborhood::AdaptiveRandomNeighborhood(int number_of_neighborhood_vectors, int neighborhood_size) {
	number_of_neighborhood_vectors_ = number_of_neighborhood_vectors;
	neighborhood_size_ = neighborhood_size;
	for (int i = 0; i < number_of_neighborhood_vectors_; i++) {
		std::vector<int>idx_list;
		idx_list.push_back(i);
		neighborhood_.push_back(idx_list);
	}
	for (int i = 0; i < number_of_neighborhood_vectors_; i++) {
		for (int j = 0; j < neighborhood_size_; j++) {
			int random = PseudoRandom::rand_int(0, number_of_neighborhood_vectors_ - 1);
			if (find(neighborhood_[random].begin(), neighborhood_[random].end(), i) == neighborhood_[random].end()) {
				neighborhood_[random].push_back(i);
			}
		}
	}
}
std::vector<Solution*>AdaptiveRandomNeighborhood::get_neighbors(int index, std::vector<Solution*>solution_list) {
	std::vector<int>neighbors_indexes = neighborhood_[index];
	std::vector<Solution*>selected_solutions;
	for (int i = 0; i < neighborhood_size_; i++) {
		selected_solutions.push_back(solution_list[neighbors_indexes[i]]);
	}
	return selected_solutions;
}
std::vector<Solution*>AdaptiveRandomNeighborhood::get_best_neighbors(Comparator* comparator, std::vector<Solution*>solution_list) {
	std::vector<Solution*>result;
	for (int i = 0; i < neighborhood_.size(); i++) {
		Solution* best_solution = solution_list[neighborhood_[i][0]];
		for (int j = 1; j < neighborhood_[i].size(); j++) {
			if (comparator->compare(best_solution, solution_list[neighborhood_[i][j]]) == 1) {
				best_solution = solution_list[neighborhood_[i][j]];
			}
		}
		result.push_back(best_solution);
	}
	return result;
}
void AdaptiveRandomNeighborhood::recompute() {
	neighborhood_.clear();
	for (int i = 0; i < number_of_neighborhood_vectors_; i++) {
		std::vector<int>idx_list;
		idx_list.push_back(i);
		neighborhood_.push_back(idx_list);
	}
	for (int i = 0; i < number_of_neighborhood_vectors_; i++) {
		for (int j = 0; j < neighborhood_size_; j++) {
			int random = PseudoRandom::rand_int(0, number_of_neighborhood_vectors_ - 1);
			if (find(neighborhood_[random].begin(), neighborhood_[random].end(), i) == neighborhood_[random].end()) {
				neighborhood_[random].push_back(i);
			}
		}
	}
}
std::vector<std::vector<int>>AdaptiveRandomNeighborhood::get_neighborhood() {
	return neighborhood_;
}


PSO2007::PSO2007(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Particle swarm optimization 2007";
	termination_criterion_ = termination_criterion;
	W_ = 1.0 / (2.0 * log(2));
	C_ = 1.0 / 2.0 + log(2);
	neighborhood_size_ = 3;
	adaptive_random_neighborhood_ = new AdaptiveRandomNeighborhood(population_size_, neighborhood_size_);
}
PSO2007::~PSO2007() {
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
	best_neighbor_solutions_.clear();
	if (adaptive_random_neighborhood_ != NULL) {
		delete adaptive_random_neighborhood_;
		adaptive_random_neighborhood_ = NULL;
	}
}
void PSO2007::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	//std::cout << "Evaluations number = " << evaluations_ << std::endl;

	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
	for (int j = 0; j < population_size_; j++) {
		best_neighbor_solutions_.push_back(get_best_neighbor(j));
	}
	velocity_ = new double* [population_size_];
	for (int j = 0; j < population_size_; j++) {
		velocity_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			velocity_[j][i] = (random_->rand_double(solutions_[j]->get_lower_bound(i), solutions_[j]->get_upper_bound(i))
				- solutions_[j]->get_value(i)) / 2.0;
		}
	}
}
Solution* PSO2007::get_best_neighbor(int index) {
	Solution* best_local_best_solution = NULL;
	for (int i : adaptive_random_neighborhood_->neighborhood_[index]) {
		if ((best_local_best_solution == NULL) || (comparator_->compare(best_local_best_solution, local_best_solutions_[i]) == 1)) {
			best_local_best_solution = local_best_solutions_[i];
		}
	}
	return best_local_best_solution;
}
std::vector<Solution*>PSO2007::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		double r1 = random_->rand_double(0, C_);
		double r2 = random_->rand_double(0, C_);
		if (local_best_solutions_[j] != best_neighbor_solutions_[j]) {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				velocity_[j][i] = W_ * velocity_[j][i] + r1 * (local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i)) + r2 * (best_neighbor_solutions_[j]->get_value(i) - offsprings[j]->get_value(i));
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				velocity_[j][i] = W_ * velocity_[j][i] + r1 * (local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i));
			}
		}
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, offsprings[j]->get_value(i) + velocity_[j][i]);
			if (offsprings[j]->get_value(i) < problem_->lower_bound_[i]) {
				offsprings[j]->set_value(i, problem_->lower_bound_[i]);
				velocity_[j][i] = 0;
			}
			if (offsprings[j]->get_value(i) > problem_->upper_bound_[i]) {
				offsprings[j]->set_value(i, problem_->upper_bound_[i]);
				velocity_[j][i] = 0;
			}
		}
	}
	return offsprings;
}
void PSO2007::update_local_best(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		int flag = comparator_->compare(population[j], local_best_solutions_[j]);
		if (flag != 1) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = population[j]->__copy__();
		}
	}
}
void PSO2007::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < offsprings.size(); j++) {
		solutions_.push_back(offsprings[j]->__copy__());
	}
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}
void PSO2007::after_evolve() {
	for (int j = 0; j < population_size_; j++) {
		best_neighbor_solutions_[j] = get_best_neighbor(j);
	}
	if (comparator_->compare(p_best_, g_best_) == 0) {
		adaptive_random_neighborhood_->recompute();
	}
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}


PSO2011::PSO2011(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Particle swarm optimization 2011";
	termination_criterion_ = termination_criterion;
	W_ = 1.0 / (2.0 * log(2));
	C_ = 1.0 / 2.0 + log(2);
	ChVel_ = -0.5;
	neighborhood_size_ = 3;
	adaptive_random_neighborhood_ = new AdaptiveRandomNeighborhood(population_size_, neighborhood_size_);
}
PSO2011::~PSO2011() {
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
	best_neighbor_solutions_.clear();
	if (adaptive_random_neighborhood_ != NULL) {
		delete adaptive_random_neighborhood_;
		adaptive_random_neighborhood_ = NULL;
	}
}
void PSO2011::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	//std::cout << "Evaluations number = " << evaluations_ << std::endl;

	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
	for (int j = 0; j < population_size_; j++) {
		best_neighbor_solutions_.push_back(get_best_neighbor(j));
	}
	velocity_ = new double* [population_size_];
	for (int j = 0; j < population_size_; j++) {
		velocity_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			velocity_[j][i] = random_->rand_double(
				solutions_[j]->get_lower_bound(i) - solutions_[j]->get_value(i),
				solutions_[j]->get_upper_bound(i) - solutions_[j]->get_value(i));
		}
	}
}
Solution* PSO2011::get_best_neighbor(int index) {
	Solution* best_local_best_solution = NULL;
	for (int i : adaptive_random_neighborhood_->neighborhood_[index]) {
		if ((best_local_best_solution == NULL) || (comparator_->compare(best_local_best_solution, local_best_solutions_[i]) == 1)) {
			best_local_best_solution = local_best_solutions_[i];
		}
	}
	return best_local_best_solution;
}
std::vector<Solution*>PSO2011::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		Solution* gravity_center_solution = create_solution();
		Solution* random_solution = offsprings[j]->__copy__();
		if (local_best_solutions_[j] != best_neighbor_solutions_[j]) {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				double G = offsprings[j]->get_value(i) +
					C_ * (local_best_solutions_[j]->get_value(i) + best_neighbor_solutions_[j]->get_value(i) - 2 * offsprings[j]->get_value(i)) / 3.0;
				gravity_center_solution->set_value(i, G);
			}
		}
		else {
			for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
				double G = offsprings[j]->get_value(i) +
					C_ * (local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i)) / 2.0;
				gravity_center_solution->set_value(i, G);
			}
		}
		CrowdingDistance* distance = new CrowdingDistance();
		double radius = distance->distance_between_solutions(gravity_center_solution, offsprings[j]);
		delete distance;
		double* random_list = random_->rand_sphere(problem_->number_of_variables_);
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			random_solution->set_value(i, gravity_center_solution->get_value(i) + radius * random_list[i]);
		}
		delete[] random_list;
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			velocity_[j][i] = W_ * velocity_[j][i] + random_solution->get_value(i) - offsprings[j]->get_value(i);
		}
		delete gravity_center_solution;
		delete random_solution;
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, offsprings[j]->get_value(i) + velocity_[j][i]);
			if (offsprings[j]->get_value(i) < problem_->lower_bound_[i]) {
				offsprings[j]->set_value(i, problem_->lower_bound_[i]);
				velocity_[j][i] = ChVel_ * velocity_[j][i];
			}
			if (offsprings[j]->get_value(i) > problem_->upper_bound_[i]) {
				offsprings[j]->set_value(i, problem_->upper_bound_[i]);
				velocity_[j][i] = ChVel_ * velocity_[j][i];
			}
		}
	}
	return offsprings;
}
void PSO2011::update_local_best(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		int flag = comparator_->compare(population[j], local_best_solutions_[j]);
		if (flag != 1) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = population[j]->__copy__();
		}
	}
}
void PSO2011::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < offsprings.size(); j++) {
		solutions_.push_back(offsprings[j]->__copy__());
	}
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}
void PSO2011::after_evolve() {
	for (int j = 0; j < population_size_; j++) {
		best_neighbor_solutions_[j] = get_best_neighbor(j);
	}
	if (comparator_->compare(p_best_, g_best_) == 0) {
		adaptive_random_neighborhood_->recompute();
	}
	delete p_best_;
	p_best_ = best_solution_selection_->execute(solutions_)[0]->__copy__();
	if (comparator_->compare(p_best_, g_best_) == -1) {
		delete g_best_;
		g_best_ = p_best_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}


PSOPhasor::PSOPhasor(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : PSOBase(problem, population_size, termination_criterion) {
	algorithm_name_ = "PSOPhasor";
}
PSOPhasor::~PSOPhasor() {
	if (velocity_ != NULL) {
		for (int j = 0; j < population_size_; j++) {
			delete[] velocity_[j];
			velocity_[j] = NULL;
		}
		delete[] velocity_;
		velocity_ = NULL;
	}

	for (int j = 0; j < population_size_; j++) {
		delete[] v_max_list_[j];
		delete[] v_min_list_[j];
	}
	delete[] v_max_list_;
	delete[] v_min_list_;
	delete[] delta_list_;
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
}
void  PSOPhasor::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
	v_max_list_ = new double* [population_size_];
	v_min_list_ = new double* [population_size_];
	velocity_ = new double* [population_size_];
	for (int j = 0; j < population_size_; j++) {
		v_max_list_[j] = new double[problem_->number_of_variables_];
		v_min_list_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			v_max_list_[j][i] = (problem_->upper_bound_[i] - problem_->lower_bound_[i]) / 2.0;
			v_min_list_[j][i] = -v_max_list_[j][i];
		}
	}
	for (int j = 0; j < population_size_; j++) {
		velocity_[j] = new double[problem_->number_of_variables_];
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			velocity_[j][i] = random_->rand_double(v_min_list_[j][i], v_max_list_[j][i]);
		}
	}
	delta_list_ = new double[population_size_];
	for (int j = 0; j < population_size_; j++) {
		delta_list_[j] = random_->rand_double(0, 2.0 * M_PI);
	}
}
std::vector<Solution*>PSOPhasor::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		double p_delta = pow(abs(cos(delta_list_[j])), 2 * (sin(delta_list_[j])));
		double g_delta = pow(abs(sin(delta_list_[j])), 2 * (cos(delta_list_[j])));
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			velocity_[j][i] = p_delta * (local_best_solutions_[j]->get_value(i) - offsprings[j]->get_value(i)) + g_delta * (g_best_->get_value(i) -
				offsprings[j]->get_value(i));
		}
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			if (velocity_[j][i] < v_min_list_[j][i]) {
				velocity_[j][i] = v_min_list_[j][i];
			}
			if (velocity_[j][i] > v_max_list_[j][i]) {
				velocity_[j][i] = v_max_list_[j][i];
			}
		}
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			offsprings[j]->set_value(i, offsprings[j]->get_value(i) + velocity_[j][i]);
		}
	}
	for (int j = 0; j < population_size_; j++) {
		delta_list_[j] += abs(cos(delta_list_[j]) + sin(delta_list_[j])) * 2.0 * M_PI;
		for (int i = 0; i < offsprings[j]->number_of_variables_; i++) {
			v_max_list_[j][i] = pow(abs(cos(delta_list_[j])), 2) * (problem_->upper_bound_[i] - problem_->lower_bound_[i]);
			v_min_list_[j][i] = -v_max_list_[j][i];
		}
	}
	return offsprings;
}
void PSOPhasor::update_local_best(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		int flag = comparator_->compare(population[j], local_best_solutions_[j]);
		if (flag != 1) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = population[j]->__copy__();
		}
	}
}


DiscretePSO::DiscretePSO(Problem* problem, int population_size, Crossover* crossover, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "Discrete particle swarm optimization";
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	w_k_ = 0.2;
	c1_ = 0.4;
}
DiscretePSO::~DiscretePSO() {
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	for (int j = 0; j < local_best_solutions_.size(); j++) {
		if (local_best_solutions_[j] != NULL) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = NULL;
		}
	}
	local_best_solutions_.clear();
}
void  DiscretePSO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	local_best_solutions_ = PointerOperator::deep_copy(solutions_);
}
std::vector<Solution*>DiscretePSO::update_position(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	for (int j = 0; j < population_size_; j++) {
		std::vector<Solution*>new_solutions;
		if (random_->rand_double(0.0, 1.0) < w_k_) {
			new_solutions = crossover_operator_->execute({ population[j], g_best_ });
		}
		else {
			new_solutions = crossover_operator_->execute({ population[j], local_best_solutions_[j] });
		}
		if (random_->rand_double(0.0, 1.0) < c1_) {
			offsprings.push_back(mutation_operator_->execute(new_solutions[0]));
		}
		else {
			offsprings.push_back(new_solutions[0]->__copy__());
		}
		PointerOperator::clear(new_solutions);
		new_solutions.clear();
	}
	return offsprings;
}
void DiscretePSO::update_local_best(std::vector<Solution*>population) {
	for (int j = 0; j < population.size(); j++) {
		int flag = comparator_->compare(population[j], local_best_solutions_[j]);
		if (flag != 1) {
			delete local_best_solutions_[j];
			local_best_solutions_[j] = population[j]->__copy__();
		}
	}
}
void DiscretePSO::evolve() {
	std::vector<Solution*>offsprings = update_position(solutions_);
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < offsprings.size(); j++) {
		solutions_.push_back(offsprings[j]->__copy__());
	}
	update_local_best(solutions_);
	PointerOperator::clear(offsprings);
	offsprings.clear();
}