#include "MOMBO.h"

MOMBO::MOMBO(Problem* problem, int population_size, Mutation* mutation, TerminationCriterion* termination_criterion) : MBOBase(problem, population_size, mutation, termination_criterion) {
	algorithm_name_ = "Multi-objective migrating birds optimization";
	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new DominanceWithConstraintsComparator();
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
	leaders_archive_ = new ModifiedNonDominatedSolutionsArchive();
	density_estimator_ = new ModifiedCrowdingDistance();

	scout_time_ = 200;
}
MOMBO::~MOMBO() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (density_estimator_ != NULL) {
		delete density_estimator_;
		density_estimator_ = NULL;
	}
}
void MOMBO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	for (int j = 0; j < population_size_; j++) {
		leaders_archive_->add(solutions_[j]);
	}
}
void MOMBO::leader_improvement() {
	Solution* neighbor = solutions_[0]->__copy__();
	for (int k = 0; k < para_k_; k++) {
		Solution* new_solution = mutation_operator_->execute(neighbor);
		evaluate_solution(new_solution);
		if (comparator_->compare(new_solution, neighbor) <= 0) {
			delete neighbor;
			neighbor = new_solution->__copy__();
		}
		if (identical_solutions_comparator_->compare(new_solution, solutions_[0]) == 0) {
			for (int i = 0; i < problem_->number_of_objectives_; i++) {
				new_solution->objectives_[i] = std::numeric_limits<double>::max();
			}
		}
		else {
			new_solution->survive_time_ = 0;
		}
		offsprings_.push_back(new_solution);
	}
	delete neighbor;
	neighbor = NULL;
}
void MOMBO::population_improvement() {
	for (int j = 1; j < population_size_; j += 2) {
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			else {
				new_solution->survive_time_ = 0;
			}
			offsprings_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
	}
	for (int j = 2; j < population_size_; j += 2) {
		Solution* neighbor = solutions_[j]->__copy__();
		for (int k = para_x_; k < para_k_; k++) {
			Solution* new_solution = mutation_operator_->execute(neighbor);
			evaluate_solution(new_solution);
			if (comparator_->compare(new_solution, neighbor) <= 0) {
				delete neighbor;
				neighbor = new_solution->__copy__();
			}
			if (identical_solutions_comparator_->compare(new_solution, solutions_[j]) == 0) {
				for (int i = 0; i < problem_->number_of_objectives_; i++) {
					new_solution->objectives_[i] = std::numeric_limits<double>::max();
				}
			}
			else {
				new_solution->survive_time_ = 0;
			}
			offsprings_.push_back(new_solution);
		}
		delete neighbor;
		neighbor = NULL;
	}
}
std::vector<Solution*>MOMBO::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void MOMBO::scout_phase() {
	int worst_solution_index = 0;
	for (int j = 0; j < population_size_; j++) {
		if (solutions_[worst_solution_index]->survive_time_ < solutions_[j]->survive_time_) {
			worst_solution_index = j;
		}
	}
	for (int j = 0; j < population_size_; j++) {
		if ((j == worst_solution_index) && (solutions_[j]->survive_time_ >= scout_time_)) {
			offspring_population_size_ += 1;
			density_estimator_->compute_density_estimator(leaders_archive_->solution_list_);
			std::vector<Solution*>sorted_population = density_estimator_->sort(leaders_archive_->solution_list_);
			delete solutions_[j];
			solutions_[j] = sorted_population[0]->__copy__();
			sorted_population[0]->survive_time_ += 1;
			solutions_[j]->survive_time_ = 0;
		}
	}
}
void MOMBO::evolve() {
	offspring_population_size_ = 0;
	offspring_population_size_ = para_k_ + (para_k_ - para_x_) * (population_size_ - 1);
	for (int j = 0; j < population_size_; j++) {
		solutions_[j]->survive_time_ += 1;
	}
	leader_improvement();
	population_improvement();
	for (int j = 0; j < population_size_; j++) {
		leaders_archive_->add(offsprings_[j]);
	}
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings_);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings_);
	PointerOperator::clear(new_solutions);
	offsprings_.clear();
	new_solutions.clear();
	scout_phase();
}
void MOMBO::after_initialization() {
	// Optional: Implementation if needed
}
void MOMBO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOMBO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}