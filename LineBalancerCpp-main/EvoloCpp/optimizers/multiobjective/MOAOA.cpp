#include "MOAOA.h"

MOAOA::MOAOA(Problem* problem, int population_size, BoundedArchive* leaders_archive, TerminationCriterion* termination_criterion) : AOABase(problem, population_size, termination_criterion) {
	algorithm_name_ = "Multi-objective arithmetic optimization algorithm";
	leaders_archive_ = leaders_archive;
	dominance_comparator_ = new DominanceWithConstraintsComparator();

	if (comparator_ != NULL) {
		delete comparator_;
		comparator_ = NULL;
	}
	comparator_ = new MultiComparator({ new SolutionAttributeComparator("dominance_ranking", true) ,
		new SolutionAttributeComparator("crowding_distance", false) });
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));

	alpha_ = 5;
	miu_ = 0.5;
	moa_min_ = 0.2;
	moa_max_ = 0.9;
	__EPS_ = 1.0e-14;
}
MOAOA::~MOAOA() {
	if (leaders_archive_ != NULL) {
		delete leaders_archive_;
		leaders_archive_ = NULL;
	}
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
void MOAOA::init_progress() {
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
std::vector<Solution*>MOAOA::reproduction(std::vector<Solution*>population) {
	std::vector<Solution*>offsprings = PointerOperator::deep_copy(population);
	double moa = moa_min_ + (iterations_ + 1) * ((moa_max_ - moa_min_) / double(max_iterations_));
	double mop = 1 - pow((iterations_ + 1), 1.0 / double(alpha_)) / pow(max_iterations_, 1.0 / double(alpha_));
	for (int j = 0; j < population_size_; j++) {
		Solution* g_best = select_global_best();
		for (int i = 0; i < offsprings[j]->size(); i++) {
			double r1 = random_->rand_double(0.0, 1.0);
			double r2 = random_->rand_double(0.0, 1.0);
			double r3 = random_->rand_double(0.0, 1.0);
			if (r1 > moa) {
				if (r2 < 0.5) {
					double value = g_best->get_value(i) / (mop + __EPS_) * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
				else {
					double value = g_best->get_value(i) * mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
			}
			else {
				if (r3 < 0.5) {
					double value = g_best->get_value(i) - mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
				else {
					double value = g_best->get_value(i) + mop * ((population[j]->get_upper_bound(i) - population[j]->get_lower_bound(i)) * miu_ + population[j]->get_lower_bound(i));
					offsprings[j]->set_value(i, value);
				}
			}
		}
		delete g_best;
		g_best = NULL;
	}
	return offsprings;

}
std::vector<Solution*>MOAOA::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
Solution* MOAOA::select_global_best() {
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
void MOAOA::evolve() {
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
}
void MOAOA::after_initialization() {
	// Optional: Implementation if needed
}
void MOAOA::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>MOAOA::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}

