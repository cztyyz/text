#include "PermutationTS.h"

PermutationTS::PermutationTS(Problem* problem, TerminationCriterion* termination_criterion) : SwarmRoot(problem) {
	algorithm_name_ = "Tabu search algorithm";
	termination_criterion_ = termination_criterion;
	tabu_length_ = 20;
	neighbor_size_ = 20;
	offspring_population_size_ = neighbor_size_;
	swap_tabu_list.resize(problem_->number_of_variables_);
	insert_tabu_list.resize(problem_->number_of_variables_);
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		swap_tabu_list[i].resize(problem_->number_of_variables_, 0);
		insert_tabu_list[i].resize(problem_->number_of_variables_, 0);
	}
}
PermutationTS::~PermutationTS() {
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
}
void PermutationTS::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void PermutationTS::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
}
void PermutationTS::evolve() {
	Solution* best_swap_neighbor = solution_->__copy__();
	Solution* best_insert_neighbor = solution_->__copy__();
	int best_swap_pair[2], best_insert_pair[2];
	for (int i = 0; i < best_swap_neighbor->number_of_objectives_; i++) {
		best_swap_neighbor->objectives_[i] = pow(10, 8);
	}
	for (int i = 0; i < best_insert_neighbor->number_of_objectives_; i++) {
		best_insert_neighbor->objectives_[i] = pow(10, 8);
	}
	for (int j = 0; j < neighbor_size_; j++) {
		Solution* neighbor = solution_->__copy__();
		std::vector<int>permutation;
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			permutation.push_back((int)neighbor->get_value(i));
		}
		if (random_->rand_double(0.0, 1.0) < 0.5) {
			int selected_task_a = random_->rand_int(0, problem_->number_of_variables_ - 1);
			int selected_task_b = random_->rand_int(0, problem_->number_of_variables_ - 1);
			while (selected_task_a == selected_task_b) {
				selected_task_a = random_->rand_int(0, problem_->number_of_variables_ - 1);
				selected_task_b = random_->rand_int(0, problem_->number_of_variables_ - 1);
			}
			int idx1, idx2;
			for (int i = 0; i < problem_->number_of_variables_; i++) {
				if (selected_task_a == permutation[i]) {
					idx1 = i;
					break;
				}
			}
			for (int i = 0; i < problem_->number_of_variables_; i++) {
				if (selected_task_b == permutation[i]) {
					idx2 = i;
					break;
				}
			}
			int swap_pair[2];
			swap_pair[0] = permutation[idx1];
			swap_pair[1] = permutation[idx2];
			std::swap(permutation[idx1], permutation[idx2]);
			for (int i = 0; i < permutation.size(); i++) {
				neighbor->set_value(i, permutation[i]);
			}
			evaluate_solution(neighbor);
			if (comparator_->compare(neighbor, g_best_) == -1) {
				delete g_best_;
				g_best_ = neighbor->__copy__();
			}
			if ((swap_tabu_list[swap_pair[0]][swap_pair[1]] == 0) || (comparator_->compare(neighbor, solution_) == -1)) {
				if (comparator_->compare(neighbor, best_swap_neighbor) == -1) {
					delete best_swap_neighbor;
					best_swap_neighbor = neighbor->__copy__();
					best_swap_pair[0] = swap_pair[0];
					best_swap_pair[1] = swap_pair[1];
				}
			}
		}
		else {
			int selected_task_a = random_->rand_int(0, problem_->number_of_variables_ - 1);
			int selected_position = random_->rand_int(0, problem_->number_of_variables_ - 1);
			int idx1;
			for (int i = 0; i < problem_->number_of_variables_; i++) {
				if (selected_task_a == permutation[i]) {
					idx1 = i;
					break;
				}
			}
			while (idx1 == selected_position) {
				selected_position = random_->rand_int(0, problem_->number_of_variables_ - 1);
			}
			int insert_pair[2];
			insert_pair[0] = permutation[idx1];
			insert_pair[1] = selected_position;
			permutation.insert(permutation.begin() + selected_position, permutation[idx1]);
			if (idx1 < selected_position) {
				permutation.erase(permutation.begin() + idx1);
			}
			else {
				permutation.erase(permutation.begin() + idx1 + 1);
			}
			for (int i = 0; i < permutation.size(); i++) {
				neighbor->set_value(i, permutation[i]);
			}
			evaluate_solution(neighbor);
			if (comparator_->compare(neighbor, g_best_) == -1) {
				delete g_best_;
				g_best_ = neighbor->__copy__();
			}
			if ((insert_tabu_list[insert_pair[0]][insert_pair[1]] == 0) || (comparator_->compare(neighbor, solution_) == -1)) {
				if (comparator_->compare(neighbor, best_insert_neighbor) == -1) {
					delete best_insert_neighbor;
					best_insert_neighbor = neighbor->__copy__();
					best_insert_pair[0] = insert_pair[0];
					best_insert_pair[1] = insert_pair[1];
				}
			}
		}
		delete neighbor;
	}
	if ((best_swap_neighbor->objectives_[0] < pow(10, 8)) || (best_insert_neighbor->objectives_[0] < pow(10, 8))) {
		if (comparator_->compare(best_swap_neighbor, best_insert_neighbor) <= 0) {
			swap_tabu_list[best_swap_pair[0]][best_swap_pair[1]] = tabu_length_;
			swap_tabu_list[best_swap_pair[1]][best_swap_pair[0]] = tabu_length_;
			if (comparator_->compare(best_swap_neighbor, solution_) == -1) {
				delete solution_;
				solution_ = best_swap_neighbor->__copy__();
			}
		}
		else {
			insert_tabu_list[best_insert_pair[0]][best_insert_pair[1]] = tabu_length_;
			if (comparator_->compare(best_insert_neighbor, solution_) == -1) {
				delete solution_;
				solution_ = best_insert_neighbor->__copy__();
			}
		}
	}
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		for (int j = 0; j < problem_->number_of_variables_; j++) {
			if (swap_tabu_list[i][j] >= 1) {
				swap_tabu_list[i][j] -= 1;
			}
			if (insert_tabu_list[i][j] >= 1) {
				insert_tabu_list[i][j] -= 1;
			}
		}
	}
	delete best_swap_neighbor;
	delete best_insert_neighbor;
}
void PermutationTS::after_initialization() {
	g_best_ = solution_->__copy__(); 
	problem_->g_best_ = g_best_;
}
void PermutationTS::after_evolve() {
	// Optional: Implementation if needed
}
