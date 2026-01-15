#include "MOEAD.h"

Permutation::Permutation() {
}
Permutation::Permutation(int length) {
	counter_ = 0;
	length_ = length;
	permutation = new int[length];
	random_permutation(length);
}
Permutation::~Permutation() {
	delete permutation;
	permutation = NULL;
}
int Permutation::get_next_value() {
	int next_value = permutation[counter_];
	counter_ += 1;
	if (counter_ == length_) {
		random_permutation(length_);
		counter_ = 0;
	}
	return next_value;
}
void Permutation::random_permutation(int length) {
	for (int i = 0; i < length; i++) {
		permutation[i] = i;
	}
	std::random_shuffle(&permutation[0], &permutation[length]);
}
int* Permutation::get_permutation() {
	return permutation;
}


MOEAD::MOEAD(Problem* problem, int population_size, Crossover* crossover, Mutation* mutation, AggregationFunction* aggregation_function, int neighbor_size, double neighbourhood_selection_probability, int max_number_of_replaced_solutions, std::string weight_files_path, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "MOEAD";
	offspring_population_size_ = 1;
	int number_of_returned_solutions = 2;
	selection_operator_ = new NaryRandomSolutionSelection(number_of_returned_solutions);
	crossover_operator_ = crossover;
	mutation_operator_ = mutation;
	objective_function_ = aggregation_function;
	neighbor_size_ = neighbor_size;
	neighbourhood_selection_probability_ = neighbourhood_selection_probability;
	max_number_of_replaced_solutions_ = max_number_of_replaced_solutions;
	neighbourhood_ = new WeightVectorNeighborhood(population_size_, neighbor_size_, problem_->number_of_objectives_, weight_files_path);
	termination_criterion_ = termination_criterion;
	current_solution_id = 0;
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOEAD::~MOEAD() {
	if (selection_operator_ != NULL) {
		delete selection_operator_;
		selection_operator_ = NULL;
	}
	if (crossover_operator_ != NULL) {
		delete crossover_operator_;
		crossover_operator_ = NULL;
	}
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (objective_function_ != NULL) {
		delete objective_function_;
		objective_function_ = NULL;
	}
	if (neighbourhood_ != NULL) {
		delete neighbourhood_;
		neighbourhood_ = NULL;
	}
	if (permutation_ != NULL) {
		delete permutation_;
		permutation_ = NULL;
	}
}
void MOEAD::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	permutation_ = new Permutation(population_size_);
	for (int j = 0; j < population_size_; j++) {
		objective_function_->update(solutions_[j]->objectives_);
	}
}
std::vector<Solution*>MOEAD::selection(std::vector<Solution*>population) {
	double rnd = random_->rand_double();
	if (rnd < neighbourhood_selection_probability_) {
		neighbor_type_ = "NEIGHBOR";
	}
	else {
		neighbor_type_ = "POPULATION";
	}
	current_solution_id = permutation_->get_next_value();
	std::vector<Solution*>selected_solutions;
	if (neighbor_type_ == "NEIGHBOR") {
		std::vector<Solution*>neighbors = neighbourhood_->get_neighbors(current_solution_id, population);
		selected_solutions = selection_operator_->execute(neighbors);
	}
	else {
		selected_solutions = selection_operator_->execute(population);
	}
	selected_solutions.push_back(population[current_solution_id]);
	return selected_solutions;
}
std::vector<Solution*>MOEAD::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings;
	offsprings.push_back(crossover_operator_->execute(solutions_[current_solution_id], population));
	Solution* new_solution = mutation_operator_->execute(offsprings[0]);
	delete offsprings[0];
	offsprings[0] = new_solution;
	return offsprings;
}
std::vector<Solution*>MOEAD::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	Solution* new_solution = offsprings[0];
	objective_function_->update(new_solution->objectives_);
	std::vector<Solution*>new_solutions = update_current_subproblem_neighborhood(new_solution, population);
	return new_solutions;
}
std::vector<Solution*>MOEAD::update_current_subproblem_neighborhood(Solution* new_solution, std::vector<Solution*>population) {
	std::vector<int>permuted_neighbors_indexes;
	if (neighbor_type_ == "NEIGHBOR") {
		std::vector<int>neighbors = neighbourhood_->get_neighborhood()[current_solution_id];
		for (int i = 0; i < neighbor_size_; i++) {
			permuted_neighbors_indexes.push_back(neighbors[i]);
		}
	}
	else {
		Permutation permutation = Permutation(population_size_);
		for (int i = 0; i < population_size_; i++) {
			permuted_neighbors_indexes.push_back(permutation.permutation[i]);
		}
	}
	std::vector<Solution*>new_solutions = PointerOperator::deep_copy(population);
	int replacements = 0;
	for (int i = 0; i < permuted_neighbors_indexes.size(); i++) {
		int k = permuted_neighbors_indexes[i];
		double* weight_ = PointerOperator::vector_to_pointer(neighbourhood_->weight_vectors_[k]);
		double f1 = objective_function_->compute(population[k]->objectives_, weight_);
		delete[] weight_;
		weight_ = PointerOperator::vector_to_pointer(neighbourhood_->weight_vectors_[k]);
		double f2 = objective_function_->compute(new_solution->objectives_, weight_);
		delete[] weight_;
		if (f2 < f1) {
			delete new_solutions[k];
			new_solutions[k] = new_solution->__copy__();
			replacements += 1;
		}
		if (replacements >= max_number_of_replaced_solutions_) {
			break;
		}
	}
	return new_solutions;
}
void MOEAD::after_initialization() {
	// Optional: Implementation if needed
}
void MOEAD::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOEAD::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
