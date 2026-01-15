#include "PermutationILS.h"

PermutationIG::PermutationIG(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Iterated greedy algorithm";
	number_of_variables_ = problem->number_of_variables_;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	perturbation_num_ = 2;
	temperature_ = 0.001;
	perturbation_num_ = min(perturbation_num_, number_of_variables_ - 1);
}
PermutationIG::~PermutationIG() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void PermutationIG::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	if (problem_->problem_name_ == "SimpleALBPI") {
		PermutationSALBPI* permutation_SALBP_ = (PermutationSALBPI*)problem_;
		solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_solution();
	}
	else {
		solution_ = create_solution();
		evaluate_solution(solution_);
	}
	g_best_ = solution_->__copy__();
	problem_->g_best_ = g_best_;
	offspring_population_size_ = 0;
	solution_ = strong_local_search(solution_);
}
void PermutationIG::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1 + offspring_population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
Solution* PermutationIG::destruction_construction(Solution* parent) {
	Solution* new_solution = parent->__copy__();
	std::vector<int>permutation;
	for (int i = 0; i < number_of_variables_; i++) {
		permutation.push_back((int)new_solution->get_value(i));
	}
	std::vector<int>removed_task;
	for (int i = 0; i < perturbation_num_; i++) {
		int idx = rand() % (int)permutation.size();
		removed_task.push_back(permutation[idx]);
		permutation.erase(find(permutation.begin(), permutation.end(), permutation[idx]));
	}
	permutation.insert(permutation.end(), removed_task.begin(), removed_task.end());
	for (int i = 0; i < permutation.size(); i++) {
		new_solution->set_value(i, permutation[i]);
	}
	evaluate_solution(new_solution);
	permutation.clear();
	for (int i = 0; i < perturbation_num_; i++) {
		for (int insert_index = 0; insert_index < number_of_variables_; insert_index++) {
			Solution* neighbor = new_solution->__copy__();
			std::vector<int>permutation;
			for (int h = 0; h < number_of_variables_; h++) {
				permutation.push_back((int)neighbor->get_value(h));
			}
			int selected_index = 0;
			for (int h = 0; h < number_of_variables_; h++) {
				if (removed_task[i] == permutation[h]) {
					selected_index = h;
					break;
				}
			}
			permutation.insert(permutation.begin() + insert_index, permutation[selected_index]);
			if (selected_index < insert_index) {
				permutation.erase(permutation.begin() + selected_index);
			}
			else {
				permutation.erase(permutation.begin() + selected_index + 1);
			}
			for (int i = 0; i < permutation.size(); i++) {
				neighbor->set_value(i, permutation[i]);
			}
			evaluate_solution(neighbor);
			if (comparator_->compare(neighbor, new_solution) == -1) {
				delete new_solution;
				new_solution = neighbor->__copy__();
			}
			delete neighbor;
			neighbor = NULL;
			offspring_population_size_ += 1;
		}
	}
	return new_solution;
}
Solution* PermutationIG::strong_local_search(Solution* parent) {
	Solution* new_solution = parent->__copy__();
	std::vector<int>best_permutation;
	for (int i = 0; i < number_of_variables_; i++) {
		best_permutation.push_back((int)g_best_->get_value(i));
	}
	int non_improve_time = 0, para_a = 20, para_b = 4;
	int task_index = 0, selected_index, swap_index, last_swap_index, insert_index, last_insert_index;
	while (non_improve_time < number_of_variables_ * para_a) {
		last_swap_index = -1;
		last_insert_index = -1;
		for (int j = 0; j < para_b; j++) {
			Solution* neighbor = new_solution->__copy__();
			std::vector<int>permutation;
			for (int i = 0; i < number_of_variables_; i++) {
				permutation.push_back((int)neighbor->get_value(i));
			}
			if (random_->rand_double(0.0, 1.0) < 0.5) {
				for (int i = 0; i < number_of_variables_; i++) {
					if (best_permutation[task_index] == permutation[i]) {
						selected_index = i;
						break;
					}
				}
				swap_index = random_->rand_int(0, number_of_variables_ - 1);
				while ((selected_index == swap_index) || (swap_index == last_swap_index)) {
					swap_index = random_->rand_int(0, number_of_variables_ - 1);
				}
				std::swap(permutation[selected_index], permutation[swap_index]);
				last_swap_index = swap_index;
			}
			else {
				for (int i = 0; i < number_of_variables_; i++) {
					if (best_permutation[task_index] == permutation[i]) {
						selected_index = i;
						break;
					}
				}
				insert_index = random_->rand_int(0, number_of_variables_ - 1);
				while ((selected_index == insert_index) || (insert_index == last_insert_index)) {
					insert_index = random_->rand_int(0, number_of_variables_ - 1);
				}
				permutation.insert(permutation.begin() + insert_index, permutation[selected_index]);
				if (selected_index < insert_index) {
					permutation.erase(permutation.begin() + selected_index);
				}
				else {
					permutation.erase(permutation.begin() + selected_index + 1);
				}
				last_insert_index = insert_index;
			}
			for (int i = 0; i < permutation.size(); i++) {
				neighbor->set_value(i, permutation[i]);
			}
			evaluate_solution(neighbor);
			if (comparator_->compare(neighbor, new_solution) == -1) {
				delete new_solution;
				new_solution = neighbor->__copy__();
				non_improve_time = 0;
			}
			else if (comparator_->compare(neighbor, new_solution) == 0) {
				delete new_solution;
				new_solution = neighbor->__copy__();
			}
			non_improve_time += 1;
			delete neighbor;
			neighbor = NULL;
			offspring_population_size_ += 1;
		}
		task_index += 1;
		task_index = task_index % number_of_variables_;
	}
	best_permutation.clear();
	return new_solution;
}
void PermutationIG::evolve() {
	offspring_population_size_ = 0;
	Solution* new_solution = destruction_construction(g_best_);
	double acceptance_probability = compute_acceptance_probability(
		solution_->objectives_[0], new_solution->objectives_[0], temperature_
	);
	if (comparator_->compare(new_solution, solution_) == -1) {
		delete solution_;
		solution_ = new_solution->__copy__();
	}
	else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
		delete solution_;
		solution_ = new_solution->__copy__();
	}
	delete new_solution;
	new_solution = strong_local_search(solution_);
	delete solution_;
	solution_ = new_solution;
}
double PermutationIG::compute_acceptance_probability(double current_score, double new_objective, double temperature) {
	if (new_objective <= current_score) {
		return 1.0;
	}
	else {
		double t = temperature;
		if (current_score == 0.0) {
			current_score += 1.0e-14;
		}
		double value = (new_objective - current_score) / (t * current_score);
		return exp(-1.0 * value);
	}
}
void PermutationIG::after_initialization() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}
void PermutationIG::after_evolve() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}


PermutationILS::PermutationILS(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Iterated local search";
	number_of_variables_ = problem->number_of_variables_;
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	perturbation_num = 4;
	neighbour_size_ = 50;
}
PermutationILS::~PermutationILS() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void PermutationILS::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	if (problem_->problem_name_ == "SimpleALBPI") {
		PermutationSALBPI* permutation_SALBP_ = (PermutationSALBPI*)problem_;
		solution_ = permutation_SALBP_->create_evaluate_ranked_positional_weight_heuristic_solution();
	}
	else {
		solution_ = create_solution();
		evaluate_solution(solution_);
	}
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
	offspring_population_size_ = 0;
	solution_ = strong_local_search(solution_);
}
void PermutationILS::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1 + offspring_population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
Solution* PermutationILS::strong_local_search(Solution* parent) {
	Solution* new_solution = parent->__copy__();
	std::vector<int>best_permutation;
	for (int i = 0; i < number_of_variables_; i++) {
		best_permutation.push_back((int)g_best_->get_value(i));
	}
	int non_improve_time = 0, para_a = 20, para_b = 4;
	int task_index = 0, selected_index, swap_index, last_swap_index, insert_index, last_insert_index;
	while (non_improve_time < number_of_variables_ * para_a) {
		last_swap_index = -1;
		last_insert_index = -1;
		for (int j = 0; j < para_b; j++) {
			Solution* neighbor = new_solution->__copy__();
			std::vector<int>permutation;
			for (int i = 0; i < number_of_variables_; i++) {
				permutation.push_back((int)neighbor->get_value(i));
			}
			if (random_->rand_double(0.0, 1.0) < 0.5) {
				for (int i = 0; i < number_of_variables_; i++) {
					if (best_permutation[task_index] == permutation[i]) {
						selected_index = i;
						break;
					}
				}
				swap_index = random_->rand_int(0, number_of_variables_ - 1);
				while ((selected_index == swap_index) || (swap_index == last_swap_index)) {
					swap_index = random_->rand_int(0, number_of_variables_ - 1);
				}
				std::swap(permutation[selected_index], permutation[swap_index]);
				last_swap_index = swap_index;
			}
			else {
				for (int i = 0; i < number_of_variables_; i++) {
					if (best_permutation[task_index] == permutation[i]) {
						selected_index = i;
						break;
					}
				}
				insert_index = random_->rand_int(0, number_of_variables_ - 1);
				while ((selected_index == insert_index) || (insert_index == last_insert_index)) {
					insert_index = random_->rand_int(0, number_of_variables_ - 1);
				}
				permutation.insert(permutation.begin() + insert_index, permutation[selected_index]);
				if (selected_index < insert_index) {
					permutation.erase(permutation.begin() + selected_index);
				}
				else {
					permutation.erase(permutation.begin() + selected_index + 1);
				}
				last_insert_index = insert_index;
			}
			for (int i = 0; i < permutation.size(); i++) {
				neighbor->set_value(i, permutation[i]);
			}
			evaluate_solution(neighbor);
			if (comparator_->compare(neighbor, new_solution) == -1) {
				delete new_solution;
				new_solution = neighbor->__copy__();
				non_improve_time = 0;
			}
			else if (comparator_->compare(neighbor, new_solution) == 0) {
				delete new_solution;
				new_solution = neighbor->__copy__();
			}
			non_improve_time += 1;
			delete neighbor;
			neighbor = NULL;
			offspring_population_size_ += 1;
		}
		task_index += 1;
		task_index = task_index % number_of_variables_;
	}
	best_permutation.clear();
	return new_solution;
}
Solution* PermutationILS::perturbation_phase(Solution* parent) {
	Solution* new_solution = parent->__copy__();
	std::vector<Solution*>neighbors;
	for (int i = 0; i < neighbour_size_; i++) {
		neighbors.push_back(parent->__copy__());
	}
	for (int h = 0; h < perturbation_num; h++) {
		for (int i = 0; i < neighbour_size_; i++) {
			Solution* neighbor = mutation_operator_->execute(neighbors[i]);
			delete neighbors[i];
			neighbors[i] = neighbor;
		}
	}
	evaluate(neighbors);
	neighbors = sort_population_->execute(neighbors);
	for (int i = 0; i < neighbour_size_; i++) {
		if (identical_solutions_comparator_->compare(neighbors[i], parent) != 0) {
			delete new_solution;
			new_solution = neighbors[i]->__copy__();
			break;
		}
	}
	PointerOperator::clear(neighbors);
	neighbors.clear();
	offspring_population_size_ += neighbour_size_;
	return new_solution;
}
void PermutationILS::evolve() {
	offspring_population_size_ = 0;
	delete solution_;
	solution_ = perturbation_phase(g_best_);
	Solution* new_solution = strong_local_search(solution_);
	delete solution_;
	solution_ = new_solution;
}
void PermutationILS::after_initialization() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}
void PermutationILS::after_evolve() {
	if (comparator_->compare(solution_, g_best_) == -1) {
		delete g_best_;
		g_best_ = solution_->__copy__(); 
		problem_->g_best_ = g_best_;
	}
}