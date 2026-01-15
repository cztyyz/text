#ifndef __NullCrossover__
#define __NullCrossover__
#include "Solution.h"
#include "Operator.h"
class NullCrossover : public Crossover {
public:
	NullCrossover();
	~NullCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatDifferentialEvolutionCrossover__
#define __FloatDifferentialEvolutionCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
/*
* Differential evolution crossover operators
* Comments:
* The operator receives two parameters: the current individual and an array of three parent individuals
* The best and rand variants depends on the third parent, according whether it represents the current of the "best" individual or a randon one.
* The implementation of both variants are the same, due to that the parent selection is external to the crossover
* Implemented variants:
* rand/1/bin (best/1/bin)
* rand/1/exp (best/1/exp)
* current-to-rand/1 (current-to-best/1)
* current-to-rand/1/bin (current-to-best/1/bin)
* current-to-rand/1/exp (current-to-best/1/exp)
*/
class FloatDifferentialEvolutionCrossover : public Crossover {
private:
	double CR_;
	double F_;
	double K_;
	std::string DE_Variant_;
public:
	FloatDifferentialEvolutionCrossover(double CR = 0.5, double F = 0.5, double K = 0.5, std::string DE_Variant = "rand/1/bin");
	~FloatDifferentialEvolutionCrossover();
	Solution* execute(Solution* current, std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatIntegerOnePointCrossover__
#define __FloatIntegerOnePointCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatIntegerOnePointCrossover : public Crossover {
public:
	FloatIntegerOnePointCrossover(double probability);
	~FloatIntegerOnePointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatIntegerTwoPointCrossover__
#define __FloatIntegerTwoPointCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatIntegerTwoPointCrossover : public Crossover {
public:
	FloatIntegerTwoPointCrossover(double probability);
	~FloatIntegerTwoPointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatIntegerUniformCrossover__
#define __FloatIntegerUniformCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatIntegerUniformCrossover : public Crossover {
public:
	FloatIntegerUniformCrossover(double probability);
	~FloatIntegerUniformCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatArithmeticCrossover__
#define __FloatArithmeticCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatArithmeticCrossover : public Crossover {
public:
	FloatArithmeticCrossover(double probability);
	~FloatArithmeticCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __FloatSimulatedBinaryCrossover__
#define __FloatSimulatedBinaryCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class FloatSimulatedBinaryCrossover : public Crossover {
protected:
	static const double __EPS;
private:
	double distribution_index_;
public:
	FloatSimulatedBinaryCrossover(double probability, double distribution_index = 20.0);
	~FloatSimulatedBinaryCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationOnePointCrossover__
#define __PermutationOnePointCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationOnePointCrossover : public Crossover {
public:
	PermutationOnePointCrossover(double probability);
	~PermutationOnePointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationTwoPointCrossover__
#define __PermutationTwoPointCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationTwoPointCrossover : public Crossover {
public:
	PermutationTwoPointCrossover(double probability);
	~PermutationTwoPointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationOrderCrossover__
#define __PermutationOrderCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationOrderCrossover : public Crossover {
public:
	PermutationOrderCrossover(double probability);
	~PermutationOrderCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationCycleCrossover__
#define __PermutationCycleCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationCycleCrossover : public Crossover {
public:
	PermutationCycleCrossover(double probability);
	~PermutationCycleCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationPartiallyMatchedCrossover__
#define __PermutationPartiallyMatchedCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationPartiallyMatchedCrossover : public Crossover {
public:
	PermutationPartiallyMatchedCrossover(double probability);
	~PermutationPartiallyMatchedCrossover();
	bool _repeated(int element, std::vector<int>collection);
	std::vector<std::vector<int>>_swap(std::vector<int>data_a, std::vector<int>data_b, std::vector<int>cross_points);
	std::vector<std::vector<int>>_map(std::vector<std::vector<int>>swapped, std::vector<int>cross_points);
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __PermutationPositionBasedCrossover__
#define __PermutationPositionBasedCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class PermutationPositionBasedCrossover : public Crossover {
public:
	PermutationPositionBasedCrossover(double probability);
	~PermutationPositionBasedCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __RepeatedPermutationOnePointCrossover__
#define __RepeatedPermutationOnePointCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class RepeatedPermutationOnePointCrossover : public Crossover {
public:
	RepeatedPermutationOnePointCrossover(double probability);
	~RepeatedPermutationOnePointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __RepeatedPermutationTwoPointCrossover__
#define __RepeatedPermutationTwoPointCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class RepeatedPermutationTwoPointCrossover : public Crossover {
public:
	RepeatedPermutationTwoPointCrossover(double probability);
	~RepeatedPermutationTwoPointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __IntegerArithmeticCrossover__
#define __IntegerArithmeticCrossover__
#include <string>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerArithmeticCrossover : public Crossover {
public:
	IntegerArithmeticCrossover(double probability);
	~IntegerArithmeticCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __IntegerSimulatedBinaryCrossover__
#define __IntegerSimulatedBinaryCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class IntegerSimulatedBinaryCrossover : public Crossover {
protected:
	static const double __EPS;
private:
	double distribution_index_;
public:
	IntegerSimulatedBinaryCrossover(double probability, double distribution_index = 20.0);
	~IntegerSimulatedBinaryCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __BinaryArraySinglePointCrossover__
#define __BinaryArraySinglePointCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class BinaryArraySinglePointCrossover : public Crossover {
public:
	BinaryArraySinglePointCrossover(double probability);
	~BinaryArraySinglePointCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __BinaryArrayHalfUniformCrossover__
#define __BinaryArrayHalfUniformCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class BinaryArrayHalfUniformCrossover : public Crossover {
public:
	BinaryArrayHalfUniformCrossover(double probability);
	~BinaryArrayHalfUniformCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __BinaryRealArrayHalfUniformCrossover__
#define __BinaryRealArrayHalfUniformCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class BinaryRealArrayHalfUniformCrossover : public Crossover {
public:
	BinaryRealArrayHalfUniformCrossover(double probability);
	~BinaryRealArrayHalfUniformCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __AlternativeCrossover__
#define __AlternativeCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class AlternativeCrossover : public Crossover {
protected:
	static const double __EPS;
private:
	std::vector<Crossover*>crossover_operator_list_;
public:
	AlternativeCrossover(std::vector<Crossover*>crossover_operator_list);
	~AlternativeCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __CompositeCrossover__
#define __CompositeCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class CompositeCrossover : public Crossover {
protected:
	static const double __EPS;
public:
	std::vector<Crossover*>crossover_operator_list_;
	CompositeCrossover(std::vector<Crossover*>crossover_operator_list);
	~CompositeCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif


#ifndef __AlternativeCompositeCrossover__
#define __AlternativeCompositeCrossover__
#include <math.h>
#include "Solution.h"
#include "Operator.h"
class AlternativeCompositeCrossover : public Crossover {
protected:
	static const double __EPS;
private:
	std::vector<Crossover*>crossover_operator_list_;
public:
	AlternativeCompositeCrossover(std::vector<Crossover*>crossover_operator_list);
	~AlternativeCompositeCrossover();
	std::vector<Solution*>execute(std::vector<Solution*>parents);
	int get_number_of_parents();
	int get_number_of_children();
	std::string get_name();
};
#endif