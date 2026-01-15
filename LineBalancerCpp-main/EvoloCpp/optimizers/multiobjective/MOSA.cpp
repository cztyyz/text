#include "MOSA.h"

MSAA::MSAA(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : SABase(problem, mutation, termination_criterion) {
	algorithm_name_ = "Multi-objective simulated annealing";
	leaders_archive_ = new NonDominatedSolutionsArchive();
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));

	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;
	non_improvement_time_limit_ = 10;
	non_improvement_time_ = 0;
}
MSAA::~MSAA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
	}
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
}
void MSAA::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = 1;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	leaders_archive_->add(solution_);
}
void MSAA::evolve() {
	for (int j = 0; j < sub_max_iteration_; j++) {
		non_improvement_time_ += 1;
		Solution* new_solution_ = mutation_operator_->execute(solution_);
		evaluate_solution(new_solution_);
		bool success = leaders_archive_->add(new_solution_);
		if (success) {
			non_improvement_time_ = 0;
			delete solution_;
			solution_ = new_solution_->__copy__();
		}
		else {
			int objective_index = random_->rand_int(0, solution_->number_of_objectives_ - 1);
			double acceptance_probability = compute_acceptance_probability(
				solution_->objectives_[objective_index], new_solution_->objectives_[objective_index], temperature_
			);
			delete comparator_;
			comparator_ = NULL;
			comparator_ = new ObjectiveComparator(objective_index);
			if (comparator_->compare(new_solution_, solution_) == -1) {
				delete solution_;
				solution_ = new_solution_->__copy__();
			}
			else if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
				delete solution_;
				solution_ = new_solution_->__copy__();
			}
		}
		delete new_solution_;
		new_solution_ = NULL;
		restart();
	}
	temperature_ *= cooling_rate_;
}
void MSAA::restart() {
	if (non_improvement_time_ > non_improvement_time_limit_) {
		int idx = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		delete solution_;
		solution_ = leaders_archive_->solution_list_[idx]->__copy__();
		non_improvement_time_ = 0;
	}
}
void MSAA::after_initialization() {
	// Optional: Implementation if needed
}
void MSAA::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MSAA::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}


MRSA::MRSA(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : MSAA(problem, mutation, termination_criterion) {
	algorithm_name_ = "Restarted simulated annealing";
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	leaders_archive_ = new ModifiedNonDominatedSolutionsArchive();
	density_estimator_ = new ModifiedCrowdingDistance();

	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;
	non_improvement_time_limit_ = 10;
	non_improvement_time_ = 0;
}
MRSA::~MRSA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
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
void MRSA::restart() {
	if (non_improvement_time_ > non_improvement_time_limit_) {
		density_estimator_->compute_density_estimator(leaders_archive_->solution_list_);
		std::vector<Solution*>sorted_population = density_estimator_->sort(leaders_archive_->solution_list_);
		delete solution_;
		solution_ = sorted_population[0]->__copy__();
		sorted_population[0]->survive_time_ += 1;
		non_improvement_time_ = 0;
	}
}


IMRSA::IMRSA(Problem* problem, Mutation* mutation, TerminationCriterion* termination_criterion) : MSAA(problem, mutation, termination_criterion) {
	algorithm_name_ = "Improved Restarted simulated annealing";
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	leaders_archive_ = new ModifiedNonDominatedSolutionsArchive();
	density_estimator_ = new ModifiedCrowdingDistance();

	temperature_start_ = 1.0;
	temperature_ = temperature_start_;
	sub_max_iteration_ = 5;
	minimum_temperature_ = 0.000001;
	cooling_rate_ = 0.95;
	offspring_population_size_ = sub_max_iteration_;
	non_improvement_time_limit_ = 10;
	non_improvement_time_ = 0;
}
IMRSA::~IMRSA() {
	if (mutation_operator_ != NULL) {
		delete mutation_operator_;
		mutation_operator_ = NULL;
	}
	if (solution_ != NULL) {
		delete solution_;
		solution_ = NULL;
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
void IMRSA::evolve() {
	for (int j = 0; j < sub_max_iteration_; j++) {
		non_improvement_time_ += 1;
		Solution* new_solution_ = mutation_operator_->execute(solution_);
		evaluate_solution(new_solution_);
		bool success = leaders_archive_->add(new_solution_);
		if (success) {
			non_improvement_time_ = 0;
			delete solution_;
			solution_ = new_solution_->__copy__();
		}
		else {
			double acceptance_probability = 1.0;
			for (int objective_index = 0; objective_index < solution_->number_of_objectives_ - 1; objective_index) {
				acceptance_probability *= compute_acceptance_probability(
					solution_->objectives_[objective_index], new_solution_->objectives_[objective_index], temperature_
				);
			}
			if (acceptance_probability > random_->rand_double(0.0, 1.0)) {
				delete solution_;
				solution_ = new_solution_->__copy__();
			}
		}
		delete new_solution_;
		new_solution_ = NULL;
		restart();
	}
	temperature_ *= cooling_rate_;
}
void IMRSA::restart() {
	if (non_improvement_time_ > non_improvement_time_limit_) {
		density_estimator_->compute_density_estimator(leaders_archive_->solution_list_);
		std::vector<Solution*>sorted_population = density_estimator_->sort(leaders_archive_->solution_list_);
		delete solution_;
		solution_ = sorted_population[0]->__copy__();
		sorted_population[0]->survive_time_ += 1;
		non_improvement_time_ = 0;
	}
}
