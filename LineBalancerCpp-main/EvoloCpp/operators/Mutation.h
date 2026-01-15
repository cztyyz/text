#ifndef __NullMutation__
#define __NullMutation__
#include "Solution.h"
#include "Operator.h"
class NullMutation : public Mutation {
public:
	NullMutation();
	virtual ~NullMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatPermutationIntegerSwapMutation__
#define __FloatPermutationIntegerSwapMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatPermutationIntegerSwapMutation : public Mutation {
public:
	FloatPermutationIntegerSwapMutation(double probability = 1.0);
	virtual ~FloatPermutationIntegerSwapMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatPermutationIntegerInsertionMutation__
#define __FloatPermutationIntegerInsertionMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatPermutationIntegerInsertionMutation : public Mutation {
public:
	FloatPermutationIntegerInsertionMutation(double probability = 1.0);
	virtual ~FloatPermutationIntegerInsertionMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatPermutationIntegerInversionMutation__
#define __FloatPermutationIntegerInversionMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatPermutationIntegerInversionMutation : public Mutation {
public:
	FloatPermutationIntegerInversionMutation(double probability);
	virtual ~FloatPermutationIntegerInversionMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatPermutationIntegerScrambleMutation__
#define __FloatPermutationIntegerScrambleMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatPermutationIntegerScrambleMutation : public Mutation {
public:
	FloatPermutationIntegerScrambleMutation(double probability);
	virtual ~FloatPermutationIntegerScrambleMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatPolynomialMutation__
#define __FloatPolynomialMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatPolynomialMutation : public Mutation {
private:
	double distribution_index_;
public:
	FloatPolynomialMutation(double probability, double distribution_index = 20.0);
	~FloatPolynomialMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatUniformMutation__
#define __FloatUniformMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatUniformMutation : public Mutation {
private:
	double perturbation_;
public:
	FloatUniformMutation(double probability, double perturbation = 0.5);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatNonUniformMutation__
#define __FloatNonUniformMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatNonUniformMutation : public Mutation {
private:
	double perturbation_;
	int max_iterations_;
	int current_iteration_;
public:
	FloatNonUniformMutation(double probability, double perturbation, int max_iterations);
	double __delta(double y, double b_mutation_parameter);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatSimpleFlipMutation__
#define __FloatSimpleFlipMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatSimpleFlipMutation : public Mutation {
public:
	FloatSimpleFlipMutation(double probability);
	~FloatSimpleFlipMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatSimpleRandomMutation__
#define __FloatSimpleRandomMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatSimpleRandomMutation : public Mutation {
public:
	FloatSimpleRandomMutation(double probability);
	~FloatSimpleRandomMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __FloatOppositionMutation__
#define __FloatOppositionMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class FloatOppositionMutation : public Mutation {
private:
	Solution* best_solution_;
public:
	FloatOppositionMutation(double probability);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerPolynomialMutation__
#define __IntegerPolynomialMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerPolynomialMutation : public Mutation {
private:
	double distribution_index_;
public:
	IntegerPolynomialMutation(double probability, double distribution_index = 20.0);
	~IntegerPolynomialMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerUniformMutation__
#define __IntegerUniformMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerUniformMutation : public Mutation {
private:
	double perturbation_;
public:
	IntegerUniformMutation(double probability, double perturbation = 0.5);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerNonUniformMutation__
#define __IntegerNonUniformMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerNonUniformMutation : public Mutation {
private:
	double perturbation_;
	int max_iterations_;
	int current_iteration_;
public:
	IntegerNonUniformMutation(double probability, double perturbation, int max_iterations);
	double __delta(double y, double b_mutation_parameter);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerSimpleFlipMutation__
#define __IntegerSimpleFlipMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerSimpleFlipMutation : public Mutation {
public:
	IntegerSimpleFlipMutation(double probability);
	~IntegerSimpleFlipMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerSimpleRandomMutation__
#define __IntegerSimpleRandomMutation__
#include <math.h>
#include <float.h>
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerSimpleRandomMutation : public Mutation {
public:
	IntegerSimpleRandomMutation(double probability);
	~IntegerSimpleRandomMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __IntegerOppositionMutation__
#define __IntegerOppositionMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class IntegerOppositionMutation : public Mutation {
private:
	Solution* best_solution_;
public:
	IntegerOppositionMutation(double probability);
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __BitFlipMutation__
#define __BitFlipMutation__
#include "PseudoRandom.h"
#include "Solution.h"
#include "Operator.h"
class BitFlipMutation : public Mutation {
public:
	BitFlipMutation(double probability);
	~BitFlipMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __AlternativeMutation__
#define __AlternativeMutation__
#include "Solution.h"
#include "Operator.h"
class AlternativeMutation : public Mutation {
public:
	std::vector<Mutation*>mutation_operator_list_;
	AlternativeMutation(std::vector<Mutation*>mutation_operator_list);
	virtual ~AlternativeMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __CompositeMutation__
#define __CompositeMutation__
#include "Solution.h"
#include "Operator.h"
class CompositeMutation : public Mutation {
public:
	std::vector<Mutation*>mutation_operator_list_;
	CompositeMutation(std::vector<Mutation*>mutation_operator_list);
	virtual ~CompositeMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif


#ifndef __AlternativeCompositeMutation__
#define __AlternativeCompositeMutation__
#include "Solution.h"
#include "Operator.h"
class AlternativeCompositeMutation : public Mutation {
public:
	std::vector<Mutation*>mutation_operator_list_;
	AlternativeCompositeMutation(std::vector<Mutation*>mutation_operator_list);
	virtual ~AlternativeCompositeMutation();
	Solution* execute(Solution* parent);
	std::string get_name();
};
#endif