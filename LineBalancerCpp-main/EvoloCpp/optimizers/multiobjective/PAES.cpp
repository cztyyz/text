#include "PAES.h"

AdaptiveGrid::AdaptiveGrid(int bisections, int number_of_objectives) {
	bisections_ = bisections;
	number_of_objectives_ = number_of_objectives;
	objective_lb_ = new double[number_of_objectives_];
	objective_ub_ = new double[number_of_objectives_];
	division_size_ = new double[number_of_objectives_];
	size_hypercubes_ = (int)pow(2.0, bisections_ * number_of_objectives_);
	hypercubes_ = new int[size_hypercubes_];
	for (int i = 0; i < size_hypercubes_; i++) {
		hypercubes_[i] = 0;
	}
}
void AdaptiveGrid::update_limits(std::vector<Solution*>population) {
	for (int i = 0; i < number_of_objectives_; i++) {
		objective_lb_[i] = std::numeric_limits<float>::max();
		objective_ub_[i] = std::numeric_limits<float>::min(); 
	}
	for (int j = 0; j < population.size(); j++) {
		Solution* temp_solution = population[j];
		for (int i = 0; i < number_of_objectives_; i++) {
			if (temp_solution->objectives_[i] < objective_lb_[i]) {
				objective_lb_[i] = temp_solution->objectives_[i];
			}
			if (temp_solution->objectives_[i] > objective_ub_[i]) {
				objective_ub_[i] = temp_solution->objectives_[i];
			}
		}
	}
}
void AdaptiveGrid::add_population(std::vector<Solution*>population) {
	// Calculate the location of all individuals and update the grid
	most_populated_ = 0;
	int location_;
	for (int j = 0; j < population.size(); j++) {
		location_ = location(population[j]);
		hypercubes_[location_] += 1;
		if (hypercubes_[location_] > hypercubes_[most_populated_])
			most_populated_ = location_;
	}
	// The grid has been updated, so also update ocuppied's hypercubes
	calculate_occupied();
}
/*
* Updates the grid limits and the grid content adding the solutions contained
* in a specific <code>SolutionSet</code>.
* @param population The <code>SolutionSet</code>.
*/
void AdaptiveGrid::update_grid(std::vector<Solution*>population) {
	// Update lower and upper limits
	update_limits(population);
	// Calculate the division size
	for (int i = 0; i < number_of_objectives_; i++) {
		division_size_[i] = objective_ub_[i] - objective_lb_[i];
	}
	// Clean the hypercubes
	for (int j = 0; j < size_hypercubes_; j++) {
		hypercubes_[j] = 0;
	}
	// Add the population
	add_population(population);
}
/*
* Updates the grid limits and the grid content adding a new
* <code>Solution</code>.
* If the solution falls out of the grid bounds, the limits and content of the
* grid must be re-calculated.
* @param solution <code>Solution</code> considered to update the grid.
* @param population <code>SolutionSet</code> used to update the grid.
*/
void AdaptiveGrid::update_grid(Solution* solution, std::vector<Solution*>population, int evaluations) {
	int location_ = location(solution);
	if (location_ == -1) {// Re-build the Adaptative-Grid
	// Update lower and upper limits
		update_limits(population);
		// Actualize the lower and upper limits whit the individual
		for (int i = 0; i < number_of_objectives_; i++) {
			if (solution->objectives_[i] < objective_lb_[i])
				objective_lb_[i] = solution->objectives_[i];
			if (solution->objectives_[i] > objective_ub_[i])
				objective_ub_[i] = solution->objectives_[i];
		}
		// Calculate the division size
		for (int i = 0; i < number_of_objectives_; i++) {
			division_size_[i] = objective_ub_[i] - objective_lb_[i];
		}
		// Clean the hypercube
		for (int i = 0; i < size_hypercubes_; i++) {
			hypercubes_[i] = 0;
		}
		// add the population
		add_population(population);
	}
}
/*
* Calculates the hypercube of a solution.
* @param solution The <code>Solution</code>.
*/
int AdaptiveGrid::location(Solution* solution) {
	// Create a int [] to store the range of each objetive
	int* position = new int[number_of_objectives_];
	// Calculate the position for each objetive
	for (int i = 0; i < number_of_objectives_; i++) {
		position[i] = 0; // Inicialize
		if ((solution->objectives_[i] > objective_ub_[i]) || (solution->objectives_[i] < objective_lb_[i])) {
			return -1;
		}
		else if (solution->objectives_[i] == objective_lb_[i]) {
			position[i] = 0;
		}
		else if (solution->objectives_[i] == objective_ub_[i]) {
			position[i] = ((int)pow(2.0, bisections_)) - 1;
		}
		else {
			double tmpSize = division_size_[i];
			double value = solution->objectives_[i];
			double account = objective_lb_[i];
			int ranges = (int)pow(2.0, bisections_);
			for (int b = 0; b < bisections_; b++) {
				tmpSize /= 2.0;
				ranges /= 2;
				if (value > (account + tmpSize)) {
					position[i] += ranges;
					account += tmpSize;
				}
			}
		}
	}
	// Calcualate the location into the hypercubes
	int location = 0;
	for (int i = 0; i < number_of_objectives_; i++) {
		location += position[i] * (int)pow(2.0, i * bisections_);
	}
	return location;
}
/*
* Returns the value of the most populated hypercube.
* @return The hypercube with the maximum number of solutions.
*/
int AdaptiveGrid::get_most_populated() {
	return most_populated_;
}
/*
* Returns the number of solutions into a specific hypercube.
* @param location Number of the hypercube.
* @return The number of solutions into a specific hypercube.
*/
int AdaptiveGrid::get_location_density(int location) {
	return hypercubes_[location];
}
/*
* Decreases the number of solutions into a specific hypercube.
* @param location Number of hypercube.
*/
void AdaptiveGrid::remove_solution(int location) {
	// Decrease the solutions in the location specified.
	hypercubes_[location] -= 1;
	// Update the most poblated hypercube
	if (location == most_populated_)
		for (int i = 0; i < size_hypercubes_; i++)
			if (hypercubes_[i] > hypercubes_[most_populated_])
				most_populated_ = i;
	// If hypercubes[location] now becomes to zero, then update ocupped hypercubes
	if (hypercubes_[location] == 0)
		calculate_occupied();
}
/*
* Increases the number of solutions into a specific hypercube.
* @param location Number of hypercube.
*/
void AdaptiveGrid::add_solution(int location) {
	// Increase the solutions in the location specified.
	hypercubes_[location] += 1;
	// Update the most poblated hypercube
	if (hypercubes_[location] > hypercubes_[most_populated_])
		most_populated_ = location;
	// if hypercubes[location] becomes to one, then recalculate
	// the occupied hypercubes
	if (hypercubes_[location] == 1)
		calculate_occupied();
}
int AdaptiveGrid::get_bisections() {
	return bisections_;
}
int AdaptiveGrid::roulette_wheel() {
	double inverse_sum = 0.0;
	for (int i = 0; i < size_hypercubes_; i++) {
		if (hypercubes_[i] > 0) {
			inverse_sum += 1.0 / (double)hypercubes_[i];
		}
	}
	// Calculate a random value between 0 and sumaInversa
	double random = PseudoRandom::rand_double(0.0, inverse_sum);
	int hypercube = 0;
	double accumulatedSum = 0.0;
	while (hypercube < size_hypercubes_) {
		if (hypercubes_[hypercube] > 0) {
			accumulatedSum += 1.0 / (double)hypercubes_[hypercube];
		}
		if (accumulatedSum > random) {
			return hypercube;
		}
		hypercube += 1;
	}
	return hypercube;
}
/*
* Calculates the number of hypercubes having one or more solutions.
* return the number of hypercubes with more than zero solutions.
*/
int AdaptiveGrid::calculate_occupied() {
	int total = 0;
	for (int i = 0; i < size_hypercubes_; i++) {
		if (hypercubes_[i] > 0) {
			total += 1;
		}
	}
	occupied_size_ = total;
	occupied_ = new int[occupied_size_];
	int base = 0;
	for (int i = 0; i < size_hypercubes_; i++) {
		if (hypercubes_[i] > 0) {
			occupied_[base] = i;
			base += 1;
		}
	}
	return total;
}
/*
* Returns the number of hypercubes with more than zero solutions.
* @return the number of hypercubes with more than zero solutions.
*/
int AdaptiveGrid::occupied_hypercubes() {
	return occupied_size_;
}
int AdaptiveGrid::random_occupied_hypercube() {
	int rand = PseudoRandom::rand_int(0, occupied_size_ - 1);
	return occupied_[rand];
}
AdaptiveGridArchive::AdaptiveGridArchive(int maximum_size, int bisections, int objectives) : Archive() {
	maximum_size_ = maximum_size;
	dominance_ = new DominanceWithConstraintsComparator();
	grid_ = new AdaptiveGrid(bisections, objectives);
}
bool AdaptiveGridArchive::add(Solution* solution, int evaluations) {
	int i = 0;
	Solution* temp_solution; // Store an solution temporally
	while (i < solution_list_.size()) {
		temp_solution = solution_list_[i];
		int flag = dominance_->compare(solution, temp_solution);
		if (flag == -1) { // The Individual to insert dominates other
			solution_list_.erase(solution_list_.begin() + i); // Delete it from the archive
			int location = grid_->location(temp_solution);
			if (grid_->get_location_density(location) > 1) {// The hypercube contains
				grid_->remove_solution(location); // more than one individual
			}
			else {
				grid_->update_grid(this->solution_list_);
			}
		}
		else if (flag == 1) { // An Individual into the file dominates the
			// solution to insert
			return false; // The solution will not be inserted
		}
		i += 1;
	}
	// At this point, the solution may be inserted
	if (solution_list_.size() == 0) { // The archive is empty
		solution_list_.push_back(solution);
		grid_->update_grid(this->solution_list_);
		return true;
	} 	if (solution_list_.size() < maximum_size_) { // The archive is not full
		grid_->update_grid(solution, this->solution_list_, evaluations); // Update the grid if applicable
		int location;
		location = grid_->location(solution); // Get the location of the solution
		grid_->add_solution(location); // Increment the density of the hypercube
		solution_list_.push_back(solution);// Add the solution to the list
		return true;
	}
	// At this point, the solution has to be inserted and the archive is full
	grid_->update_grid(solution, this->solution_list_, evaluations);
	int location = grid_->location(solution);
	if (location == grid_->get_most_populated()) { // The solution is in the
		// most populated hypercube
		return false; // Not inserted
	}
	else {
		// Remove an solution from most populated area
		i = 0;
		bool removed = false;
		while (i < solution_list_.size()) {
			if (!removed) {
				temp_solution = solution_list_[i];
				int location2 = grid_->location(temp_solution);
				if (location2 == grid_->get_most_populated()) {
					solution_list_.erase(solution_list_.begin() + i);
					grid_->remove_solution(location2);
				}
			}
			i += 1;
		}
		// A solution from most populated hypercube has been removed,insert now the solution
		grid_->add_solution(location);
		solution_list_.push_back(solution);
	}
	return true;
}
AdaptiveGrid* AdaptiveGridArchive::get_grid() {
	return grid_;
}


PAES::PAES(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "PAES";
	mutation_operator_ = mutation;
	termination_criterion_ = termination_criterion;
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	offspring_population_size_ = 1;
}
PAES::~PAES() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
}
void PAES::initialization() {
	start_computing_time_ = clock();
	std::cout << "The running algorithm is: " << get_name() << std::endl;
	std::cout << "The problem solved now is: " << problem_->get_name() << std::endl;
	solution_ = create_solution();
	evaluate_solution(solution_);
}
void PAES::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	int bisections = *(int*)get_input_parameter("bi_sections");
	int archive_size = *(int*)get_input_parameter("archive_size");
	dominance_comparator = new DominanceWithConstraintsComparator();
	archive = new AdaptiveGridArchive(archive_size, bisections, problem_->number_of_objectives_);
	archive->add(solution_->__copy__(), evaluations_);
}
Solution* PAES::test(Solution* solution, Solution* mutated_solution, AdaptiveGridArchive* archive) {
	int original_location = archive->get_grid()->location(solution);
	int mutated_location = archive->get_grid()->location(mutated_solution);
	if (original_location == -1) {
		return mutated_solution->__copy__();
	}
	if (mutated_location == -1) {
		return solution->__copy__();
	}
	if (archive->get_grid()->get_location_density(mutated_location) < archive->get_grid()->get_location_density(original_location)) {
		return mutated_solution->__copy__();
	}
	return solution->__copy__();
}
void PAES::evolve() {
	Solution* new_solution = solution_->__copy__();
	new_solution = mutation_operator_->execute(new_solution);
	evaluate_solution(new_solution);
	int flag = dominance_comparator->compare(solution_, new_solution);
	if (flag == 1) {
		solution_ = new_solution->__copy__();
		archive->add(new_solution, evaluations_);
	}
	else if (flag == 0) {
		if (archive->add(new_solution, evaluations_)) {
			solution_ = test(solution_, new_solution, archive);
		}
	}
}
void PAES::after_initialization() {
	// Optional: Implementation if needed
}
void PAES::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>PAES::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
