#ifndef __QualityIndicator__
#define __QualityIndicator__
#include <string>
#include <vector>
#include <math.h>
/*
* This class provides some utilities to compute quality indicators
*/
class QualityIndicator {
public:
	double get_distance(std::vector<double>point1, std::vector<double>point2);
	std::vector<double>get_maximum_values(std::vector<std::vector<double>>front, int number_of_variables);
	std::vector<double>get_minimum_values(std::vector<std::vector<double>>front, int number_of_variables);
	double get_distance_to_closed_point(std::vector<double>point, std::vector<std::vector<double>>front);
	double get_distance_to_nearest_point(std::vector<double>point, std::vector<std::vector<double>>front);
	std::vector<std::vector<double>>get_normalized_front(std::vector<std::vector<double>>front, std::vector<double>maximum_value, std::vector<double>minimum_value);
	std::vector<std::vector<double>>get_inverted_front(std::vector<std::vector<double>>front);
};
#endif


#ifndef __FitnessValue__
#define __FitnessValue__
#include <vector>
#include <fstream>
#include <iostream>
class FitnessValue :public QualityIndicator {
public:
	int number_of_objectives_;
	FitnessValue();
	~FitnessValue();
	void output(std::vector<std::vector<double>>front, std::string file);
	double* compute(std::vector<std::vector<double>>front);
};
#endif


#ifndef __GenerationalDistance__
#define __GenerationalDistance__
#include <vector>
#include <math.h>
/*
* This class implements the generational distance indicator.
* References:
* [1] Valenzuela-Rend¨®n, Manuel, and Eduardo Uresti-Charre. 1997.
* A Non-Generational Genetic Algorithm for Multiobjective Optimization. Paper presented at the ICGA.
* [2] Van Veldhuizen, David A, and Gary B Lamont. 1998.
* "Multiobjective evolutionary algorithm research: A history and analysis." In.: Citeseer.
*/
class GenerationalDistance :public QualityIndicator {
private:
	static const double pow_;
	int number_of_objectives_;
	std::vector<std::vector<double>>reference_front_;
public:
	GenerationalDistance(std::vector<std::vector<double>>reference_front);
	~GenerationalDistance();
	double compute(std::vector<std::vector<double>>front);
	std::string get_short_name();
	std::string get_name();
};
#endif


#ifndef __InvertedGenerationalDistance__
#define __InvertedGenerationalDistance__
#include <vector>
#include <math.h>
/*
* This class implements the inverted generational distance indicator.
* References:
* [1] Valenzuela-Rend¨®n, Manuel, and Eduardo Uresti-Charre. 1997.
* A Non-Generational Genetic Algorithm for Multiobjective Optimization. Paper presented at the ICGA.
* [2] Van Veldhuizen, David A, and Gary B Lamont. 1998.
* "Multiobjective evolutionary algorithm research: A history and analysis." In.: Citeseer.
*/
class InvertedGenerationalDistance :public QualityIndicator {
private:
	static const double pow_;
	int number_of_objectives_;
	std::vector<std::vector<double>>reference_front_;
public:
	InvertedGenerationalDistance(std::vector<std::vector<double>>reference_front);
	~InvertedGenerationalDistance();
	double compute(std::vector<std::vector<double>>front);
	std::string get_short_name();
	std::string get_name();
};
#endif


#ifndef __EpsilonIndicator__
#define __EpsilonIndicator__
#include <vector>
/*
* This class implements the unary __EPS additive indicator.
* References:
* [1] Zitzler, E., L. Thiele, M. Laumanns, C. M. Fonseca, and V. G. da Fonseca. 2003.
* "Performance assessment of multiobjective optimizers: an analysis and review."
* IEEE transactions on evolutionary computation 7 (2):117-32. doi: 10.1109/TEVC.2003.810758.
*/
class EpsilonIndicator :public QualityIndicator {
private:
	int number_of_objectives_;
	int* objective_direction_; // objective_direction_[i]=0 means objective i is to be minimized. 
	int method_; // method_ = 0 means apply additive __EPS and method_ = 1 means multiplicative __EPS.
	std::vector<std::vector<double>>reference_front_;
public:
	EpsilonIndicator(std::vector<std::vector<double>>reference_front);
	~EpsilonIndicator();
	double compute(std::vector<std::vector<double>>front);
	std::string get_short_name();
	std::string get_name();
};
#endif


#ifndef __SpreadIndicator__
#define __SpreadIndicator__
#include <vector>
#include <algorithm>
/*
* This class implements the spread quality indicator.
* References:
* [1] Deb, Kalyanmoy, Amrit Pratap, Sameer Agarwal, and TAMT Meyarivan. 2002.
* "A fast and elitist multiobjective genetic algorithm: NSGA-II."
* IEEE transactions on evolutionary computation 6 (2):182-97.
*/
class SpreadIndicator :public QualityIndicator {
private:
	int number_of_objectives_;
	std::vector<std::vector<double>>reference_front_;
	static bool compare(std::vector<double>point1, std::vector<double>point2);
public:
	SpreadIndicator(std::vector<std::vector<double>>reference_front);
	~SpreadIndicator();
	double compute(std::vector<std::vector<double>>front);
	std::string get_short_name();
	std::string get_name();
};
#endif


#ifndef __FastHyperVolume__
#define __FastHyperVolume__
#include "Comparator.h"
#include <math.h>
#include "SortPopulation.h"
class FastHyperVolume {
private:
	Solution* reference_point_;
	int number_of_objectives_;
	double offset_ = 20.0;
	void update_reference_point(std::vector<Solution*>solutions);
	double get_2D_HV(std::vector<Solution*>solutions);
	double compute_Hypervolume(std::vector<Solution*>solutions);
public:
	FastHyperVolume();
	FastHyperVolume(double offset);
	~FastHyperVolume();
	void compute_hv_contributions(std::vector<Solution*>solutions);
};
#endif


#ifndef __HyperVolume__
#define __HyperVolume__
#include <vector>
#include <iostream>
#include <cstdlib>
/*
* This class implements the hypervolume indicator. The code is a C++ version
* of the original metric implementation by Eckart Zitzler.
* Reference: E. Zitzler and L. Thiele
* Multiobjective Evolutionary Algorithms: A Comparative Case Study
* and the Strength Pareto Approach,
* IEEE Transactions on Evolutionary Computation, vol. 3, no. 4,
* pp. 257-271, 1999.
*/
class HyperVolume :public QualityIndicator {
private:
	int number_of_objectives_;
	std::vector<std::vector<double>>reference_front_;
	bool dominates(double* point1, double* point2, int number_of_objectives);
	void swap(double** front, int i, int j);
	int filter_nondominated_set(double** front, int no_points, int number_of_objectives);
	double surface_unchanged_to(double** front, int no_points, int objective_idx);
	int reduce_nondominated_set(double** front, int no_points, int objective_idx, double threshold);
public:
	HyperVolume(std::vector<std::vector<double>>reference_front);
	~HyperVolume();
	double calculate_hypervolume(double** front, int no_points, int number_of_objectives);
	double compute(std::vector<std::vector<double>>front);
};
#endif


#ifndef __NormalizedHyperVolume__
#define __NormalizedHyperVolume__
#include <vector>
#include <iostream>
/*
* Implementation of the normalized hypervolume, which is calculated as follows:
* relative hypervolume = 1 - (HV of the front / HV of the reference front).
* Minimization is implicitly assumed here!
*/
class NormalizedHyperVolume :public QualityIndicator {
protected:
	static const double __EPS;
private:
	HyperVolume* _hv;
	std::vector<std::vector<double>>reference_front_;
	double _reference_hypervolume;
public:
	NormalizedHyperVolume(std::vector<std::vector<double>>reference_front);
	~NormalizedHyperVolume();
	double compute(std::vector<std::vector<double>>front);
	std::string get_short_name();
	std::string get_name();
};
#endif


#ifndef __IndicatorFactory__
#define __IndicatorFactory__
#include <string>
#include "Problem.h"
#include "InputOutput.h"
class IndicatorFactory :public QualityIndicator {
private:
	std::vector<Solution*>reference_front_solutions_;
	std::vector<std::vector<double>>reference_front_;
public:
	IndicatorFactory(std::string pareto_front_file);
	~IndicatorFactory();
	double get_IGD(std::vector<Solution*>solutions);
	double get_GD(std::vector<Solution*>solutions);
	double get_Spread(std::vector<Solution*>solutions);
	double get_Epsilon(std::vector<Solution*>solutions);
	double get_HV(std::vector<Solution*>solutions);
	double get_NHV(std::vector<Solution*>solutions);
};
#endif