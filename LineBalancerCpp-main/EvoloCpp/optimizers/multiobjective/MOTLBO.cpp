#include "MOTLBO.h"

MOTLBO::MOTLBO(Problem* problem, int population_size, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : TLBOBase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Multi-objective teaching¨Clearning-based optimization";
	leaders_archive_ = leaders_archive;
	dominance_comparator_ = new DominanceWithConstraintsComparator();

	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new MultiComparator({ new SolutionAttributeComparator("dominance_ranking", true),
		new SolutionAttributeComparator("crowding_distance", false) });
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
MOTLBO::~MOTLBO() {
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
void MOTLBO::init_progress() {
	std::cout << "Initializing progress..." << std::endl;
	evaluations_ = population_size_;
	iterations_ = 1;
	observable_data_["EVALUATIONS"] = &evaluations_;
	observable_data_["ITERATIONS"] = &iterations_;
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	observable_data_["TOTAL_TIME"] = &total_computing_time_;
	for (int j = 0; j < solutions_.size(); j++) {
		leaders_archive_->add(solutions_[j]);
	}
	leaders_archive_->compute_density_estimator();
}
std::vector<Solution*>MOTLBO::teacher_phase_reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double* mean_position = new double[problem_->number_of_variables_];
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		mean_position[i] = 0.0;
	}
	for (int j = 0; j < population_size_; j++) {
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			mean_position[i] += population[j]->get_value(i) / (population_size_ * 1.0);
		}
	}
	for (int j = 0; j < population_size_; j++) {
		Solution* g_best = select_global_best();
		int TF = random_->rand_int(1, 2);
		for (int i = 0; i < problem_->number_of_variables_; i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double value = population[j]->get_value(i) + r1 * (g_best->get_value(i) - TF * mean_position[i]);
			offsprings[j]->set_value(i, value);
		}
		delete g_best;
		g_best = NULL;
	}
	delete[] mean_position;
	mean_position = NULL;
	return offsprings;
}
std::vector<Solution*>MOTLBO::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
Solution* MOTLBO::select_global_best() {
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
void MOTLBO::evolve() {
	std::vector<Solution*>selected_solutions = selection(solutions_);
	std::vector<Solution*>offsprings = teacher_phase_reproduction(selected_solutions);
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

	selected_solutions = selection(solutions_);
	offsprings = learner_phase_reproduction(selected_solutions);
	evaluate(offsprings);
	for (int j = 0; j < offsprings.size(); j++) {
		leaders_archive_->add(offsprings[j]);
	}
	leaders_archive_->compute_density_estimator();
	new_solutions = replacement(solutions_, offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	solutions_ = PointerOperator::deep_copy(new_solutions);
	PointerOperator::clear(offsprings);
	PointerOperator::clear(new_solutions);
	selected_solutions.clear();
	offsprings.clear();
	new_solutions.clear();
}
void MOTLBO::after_initialization() {
	// Optional: Implementation if needed
}
void MOTLBO::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOTLBO::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
