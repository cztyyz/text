#ifndef __Archive__
#define __Archive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
class Archive {
public:
	std::vector<Solution*>solution_list_;
	Archive();
	virtual~Archive();
	virtual bool add(Solution* solution);
	Solution* get(int index);
	int size();
	virtual std::string get_name();
};
#endif


#ifndef __NonDominatedSolutionsArchive__
#define __NonDominatedSolutionsArchive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class NonDominatedSolutionsArchive : public Archive {
public:
	Comparator* comparator_;
	Comparator* equal_solutions_comparator_;
	NonDominatedSolutionsArchive(Comparator* dominance_comparator = new DominanceWithConstraintsComparator());
	~NonDominatedSolutionsArchive();
	virtual bool add(Solution* solution);
};
#endif


#ifndef __ModifiedNonDominatedSolutionsArchive__
#define __ModifiedNonDominatedSolutionsArchive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
#include "SortPopulation.h"
class ModifiedNonDominatedSolutionsArchive : public Archive {
public:
	Comparator* comparator_;
	Comparator* equal_solutions_comparator_;
	Comparator* identical_solutions_comparator_;
	ModifiedNonDominatedSolutionsArchive(Comparator* dominance_comparator = new DominanceWithConstraintsComparator());
	~ModifiedNonDominatedSolutionsArchive();
	virtual bool add(Solution* solution);
};
#endif


#ifndef __BoundedArchive__
#define __BoundedArchive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
#include "DensityEstimator.h"
class BoundedArchive : public Archive {
public:
	int maximum_size_;
	Comparator* dominance_comparator_;
	Comparator* comparator_;
	DensityEstimator* density_estimator_;
	NonDominatedSolutionsArchive* non_dominated_solution_archive_;
	BoundedArchive(int maximum_size, Comparator* dominance_comparator, Comparator* comparator, DensityEstimator* density_estimator);
	~BoundedArchive();
	void compute_density_estimator();
	bool add(Solution* solution);
};
#endif


#ifndef __BoundedCrowdingDistanceArchive__
#define __BoundedCrowdingDistanceArchive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
#include "DensityEstimator.h"
class BoundedCrowdingDistanceArchive : public BoundedArchive {
public:
	BoundedCrowdingDistanceArchive(int maximum_size,
		Comparator* dominance_comparator = new DominanceWithConstraintsComparator(),
		Comparator* comparator = new SolutionAttributeComparator("crowding_distance", false),
		DensityEstimator* density_estimator = new CrowdingDistance()
	);
};
#endif


#ifndef __FastHyperVolumeArchive__
#define __FastHyperVolumeArchive__
#include <string>
#include <vector>
#include "Solution.h"
#include "Comparator.h"
#include "DensityEstimator.h"
class FastHyperVolumeArchive : public BoundedArchive {
public:
	FastHyperVolumeArchive(int maximum_size,
		Comparator* dominance_comparator = new DominanceWithConstraintsComparator(),
		Comparator* comparator = new SolutionAttributeComparator("hv_contribution", false),
		DensityEstimator* density_estimator = new FastHyperVolumeContribution()
	);
};
#endif