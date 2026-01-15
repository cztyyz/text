#include "MOGAII.h"

NSGAII::NSGAII(Problem* problem, int population_size, int offspring_population_size, Selection* selection, Crossover* crossover, Mutation* mutation, Comparator* dominance_comparator, TerminationCriterion* termination_criterion) : GABase(problem, population_size, offspring_population_size, selection, crossover, mutation, termination_criterion) {
	algorithm_name_ = "NSGAII";
	dominance_comparator_ = dominance_comparator;
	if (replacement_operator_ != NULL) {
		delete replacement_operator_;
		replacement_operator_ = NULL;
	}
	replacement_operator_ = new JoinPopulationRankingAndDensityEstimatorReplacement(
		new FastNonDominatedRanking(new DominanceWithConstraintsComparator()), new CrowdingDistance());
	result_archive_ = new NonDominatedSolutionsArchive(new EpsilonDominanceComparator(0.0075));
}
NSGAII::~NSGAII() {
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
	if (dominance_comparator_ != NULL) {
		delete dominance_comparator_;
		dominance_comparator_ = NULL;
	}
}
std::vector<Solution*>NSGAII::replacement(std::vector<Solution*>population, std::vector<Solution*>offsprings) {
	return PointerOperator::deep_copy(replacement_operator_->replace(population, offsprings));
}
void NSGAII::after_initialization() {
	// Optional: Implementation if needed
}
void NSGAII::after_evolve() {
	// Optional: Implementation if needed
}
std::vector<Solution*>NSGAII::get_result() {
	std::cout << result_archive_->solution_list_.size() << std::endl;
	return result_archive_->solution_list_;
}
