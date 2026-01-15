#ifndef __Replacement__
#define __Replacement__
#include "Solution.h"
class Replacement {
public:
	Replacement();
	~Replacement();
	virtual std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list) = 0;
	virtual std::string get_name();
};
#endif


#ifndef __GreedyPopulationReplacement__
#define __GreedyPopulationReplacement__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class GreedyPopulationReplacement :public Replacement {
private:
	Comparator* comparator_;
public:
	GreedyPopulationReplacement(Comparator* comparator = new DominanceWithConstraintsComparator());
	~GreedyPopulationReplacement();
	std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list);
	std::string get_name();
};
#endif


#ifndef __JoinPopulationSelectionReplacement__
#define __JoinPopulationSelectionReplacement__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class JoinPopulationSelectionReplacement :public Replacement {
private:
	Comparator* comparator_;
public:
	JoinPopulationSelectionReplacement(Comparator* comparator = new DominanceWithConstraintsComparator());
	~JoinPopulationSelectionReplacement();
	std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list);
	std::string get_name();
};
#endif


#ifndef __GreedyPopulationRankingAndDensityEstimatorReplacement__
#define __GreedyPopulationRankingAndDensityEstimatorReplacement__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class GreedyPopulationRankingAndDensityEstimatorReplacement :public Replacement {
private:
	Ranking* ranking_;
	DensityEstimator* density_estimator_;
	Comparator* comparator_;
public:
	GreedyPopulationRankingAndDensityEstimatorReplacement(
		Ranking* ranking = new FastNonDominatedRanking(new  DominanceWithConstraintsComparator()),
		DensityEstimator* density_estimator = new CrowdingDistance()
	);
	~GreedyPopulationRankingAndDensityEstimatorReplacement();
	std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list);
	std::string get_name();
};
#endif


#ifndef __RemovalPolicyType__
#define __RemovalPolicyType__
class RemovalPolicyType {
public:
	int SEQUENTIAL;
	int ONE_SHOT;
	RemovalPolicyType();
	~RemovalPolicyType();
};
#endif


#ifndef __JoinPopulationRankingAndDensityEstimatorReplacement__
#define __JoinPopulationRankingAndDensityEstimatorReplacement__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class JoinPopulationRankingAndDensityEstimatorReplacement :public Replacement {
private:
	Ranking* ranking_;
	DensityEstimator* density_estimator_;
	int removal_policy_;
public:
	JoinPopulationRankingAndDensityEstimatorReplacement(
		Ranking* ranking = new FastNonDominatedRanking(new  DominanceWithConstraintsComparator()),
		DensityEstimator* density_estimator = new CrowdingDistance(),
		int removal_policy = RemovalPolicyType().ONE_SHOT
	);
	~JoinPopulationRankingAndDensityEstimatorReplacement();
	std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list);
	std::vector<Solution*>sequential_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list);
	std::vector<Solution*>one_shot_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list);
	std::string get_name();
};
#endif


#ifndef __JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution__
#define __JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution__
#include "Solution.h"
#include "Comparator.h"
#include "Selection.h"
class JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution :public Replacement {
private:
	Ranking* ranking_;
	DensityEstimator* density_estimator_;
	int removal_policy_;
public:
	JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution(
		Ranking* ranking = new FastNonDominatedRanking(new  DominanceWithConstraintsComparator()),
		DensityEstimator* density_estimator = new CrowdingDistance(),
		int removal_policy = RemovalPolicyType().ONE_SHOT
	);
	~JoinPopulationRankingAndDensityEstimatorReplacementRemoveDuplicatedSolution();
	std::vector<Solution*>replace(std::vector<Solution*>solution_list, std::vector<Solution*>offspring_list);
	std::vector<Solution*>sequential_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list);
	std::vector<Solution*>one_shot_truncation_ranks(std::vector<Solution*>front, int size_of_the_result_list);
	std::string get_name();
};
#endif