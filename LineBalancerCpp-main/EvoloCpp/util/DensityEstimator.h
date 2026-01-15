#ifndef __DensityEstimator__
#define __DensityEstimator__
#include <math.h>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class DensityEstimator {
public:
	DensityEstimator();
	virtual ~DensityEstimator();
	double** distance_matrix(std::vector<Solution*>solutions);
	double distance_to_solution_set_in_objective_space(Solution* solution, std::vector<Solution*>solutions);
	double distance_to_solution_set_in_solution_space(Solution* solution, std::vector<Solution*>solutions);
	double distance_between_solutions(Solution* solution1, Solution* solution2);
	double distance_between_objectives(Solution* solution1, Solution* solution2);
	virtual void compute_density_estimator(std::vector<Solution*>solutions) = 0;
	virtual std::vector<Solution*>sort(std::vector<Solution*>solutions) = 0;
	virtual Comparator* get_comparator() = 0;
};
#endif


#ifndef __CrowdingDistance__
#define __CrowdingDistance__
#include <math.h>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class CrowdingDistance :public DensityEstimator {
public:
	CrowdingDistance();
	void compute_density_estimator(std::vector<Solution*>solutions);
	std::vector<Solution*>sort(std::vector<Solution*>solutions);
	Comparator* get_comparator();
};
#endif


#ifndef __ModifiedCrowdingDistance__
#define __ModifiedCrowdingDistance__
#include <math.h>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class ModifiedCrowdingDistance :public DensityEstimator {
public:
	ModifiedCrowdingDistance();
	void compute_density_estimator(std::vector<Solution*>solutions);
	std::vector<Solution*>sort(std::vector<Solution*>solutions);
	Comparator* get_comparator();
};
#endif


#ifndef __FastHyperVolumeContribution__
#define __FastHyperVolumeContribution__
#include <math.h>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class FastHyperVolumeContribution :public DensityEstimator {
public:
	FastHyperVolumeContribution();
	void compute_density_estimator(std::vector<Solution*>solutions);
	std::vector<Solution*>sort(std::vector<Solution*>solutions);
	Comparator* get_comparator();
};
#endif


#ifndef __HyperVolumeContribution__
#define __HyperVolumeContribution__
#include <math.h>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class HyperVolumeContribution :public DensityEstimator {
public:
	double offset_;
	HyperVolumeContribution(double offset = 100);
	std::vector<double>hv_contributions(std::vector<std::vector<double>>front, int number_of_objectives);
	void compute_density_estimator(std::vector<Solution*>solutions, std::vector<double>maximum_values, std::vector<double>minimum_values);
	std::vector<Solution*>sort(std::vector<Solution*>solutions);
	Comparator* get_comparator();
};
#endif