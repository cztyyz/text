#include "MOGWO.h"

MOGWO::MOGWO(Problem* problem, int population_size, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : GWOBase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Multi-objective grey wolf optimizer";
	leaders_archive_ = leaders_archive;
	dominance_comparator_ = new DominanceWithConstraintsComparator();

	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new MultiComparator({ new SolutionAttributeComparator("dominance_ranking", true),
		new SolutionAttributeComparator("crowding_distance", false) });
	if (sort_population_ != NULL) {
		delete sort_population_;
		sort_population_ = NULL;
	}
	sort_population_ = new SortPopulation(comparator_->__copy__());
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOGWO::~MOGWO() {
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
void MOGWO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;

	solutions_ = RankingAndDensityEstimatorSelection(population_size_).execute(solutions_);
	solutions_ = sort_population_->execute(solutions_);
	alpha_solution_ = solutions_[0]->__copy__();
	beta_solution_ = solutions_[1]->__copy__();
	delta_solution_ = solutions_[2]->__copy__();
}
void MOGWO::update_leaders() {
	if (leaders_archive_->solution_list_.size() >= 3) {
		int idx1 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		int idx2 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		int idx3 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		while ((idx1 == idx2) || (idx2 == idx3)) {
			idx1 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
			idx2 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
			idx3 = random_->rand_int(0, (int)leaders_archive_->solution_list_.size() - 1);
		}
		delete alpha_solution_;
		alpha_solution_ = NULL;
		alpha_solution_ = leaders_archive_->solution_list_[idx1]->__copy__();
		delete beta_solution_;
		beta_solution_ = NULL;
		beta_solution_ = leaders_archive_->solution_list_[idx2]->__copy__();
		delete delta_solution_;
		delta_solution_ = NULL;
		delta_solution_ = leaders_archive_->solution_list_[idx3]->__copy__();
	}
	else if (leaders_archive_->solution_list_.size() == 2) {
		delete alpha_solution_;
		alpha_solution_ = NULL;
		alpha_solution_ = leaders_archive_->solution_list_[0]->__copy__();
		delete beta_solution_;
		beta_solution_ = NULL;
		beta_solution_ = leaders_archive_->solution_list_[1]->__copy__();
		solutions_ = RankingAndDensityEstimatorSelection(population_size_).execute(solutions_);
		solutions_ = sort_population_->execute(solutions_);
		delete delta_solution_;
		delta_solution_ = NULL;
		delta_solution_ = solutions_[0]->__copy__();
	}
	else {
		delete alpha_solution_;
		alpha_solution_ = NULL;
		alpha_solution_ = leaders_archive_->solution_list_[0]->__copy__();
		solutions_ = RankingAndDensityEstimatorSelection(population_size_).execute(solutions_);
		solutions_ = sort_population_->execute(solutions_);
		delete beta_solution_;
		beta_solution_ = NULL;
		beta_solution_ = solutions_[0]->__copy__();
		delete delta_solution_;
		delta_solution_ = NULL;
		delta_solution_ = solutions_[1]->__copy__();
	}
}
std::vector<Solution*>MOGWO::reproduction(std::vector<Solution*>population) {
	double a = 2.0 - (double)iterations_ * (2.0 / max_iterations_);
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double r2 = random_->rand_double(0.0, 1.0);
			double a1 = 2.0 * a * r1 - a; // Equation (3.3)
			double c1 = 2.0 * r2; // Equation (3.4)
			double d_alpha = fabs(c1 * alpha_solution_->get_value(i) - population[j]->get_value(i));
			double x1 = alpha_solution_->get_value(i) - a1 * d_alpha; // Equation (3.6)-part 1
			r1 = random_->rand_double(0.0, 1.0);
			r2 = random_->rand_double(0.0, 1.0);
			double a2 = 2.0 * a * r1 - a; // Equation (3.3)
			double c2 = 2.0 * r2; // Equation (3.4)
			double d_beta = fabs(c2 * beta_solution_->get_value(i) - population[j]->get_value(i));
			double x2 = beta_solution_->get_value(i) - a2 * d_beta; // Equation (3.6)-part 2
			r1 = random_->rand_double(0.0, 1.0);
			r2 = random_->rand_double(0.0, 1.0);
			double a3 = 2.0 * a * r1 - a; // Equation (3.3)
			double c3 = 2.0 * r2; // Equation (3.4)
			double d_delta = fabs(c3 * delta_solution_->get_value(i) - population[j]->get_value(i));
			double x3 = delta_solution_->get_value(i) - a3 * d_delta; // Equation (3.5)-part 3
			offsprings[j]->set_value(i, (x1 + x2 + x3) / 3.0); // Equation (3.7)
		}
	}
	return offsprings;
}
void MOGWO::evolve() {
	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = reproduction(selected_solutions);
	evaluate(offsprings);
	for (int j = 0; j < offsprings.size(); j++) {
		leaders_archive_->add(offsprings[j]);
	}
	leaders_archive_->compute_density_estimator();
	std::vector<Solution*>new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();
	update_leaders();
}
void MOGWO::after_initialization() {
	// Optional: Implementation if needed
}
void MOGWO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOGWO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}