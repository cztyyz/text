#ifndef __AggregativeFunction__
#define __AggregativeFunction__
#include "Point.h"
class AggregationFunction {
public:
	int dimension_;
	Point* ideal_point_;
	AggregationFunction();
	~AggregationFunction();
	virtual double compute(double* objective_vector, double* weight_vector) = 0;
	virtual void update(double* objective_vector) = 0;
};
#endif


#ifndef __WeightedSum__
#define __WeightedSum__
class WeightedSum : public AggregationFunction {
public:
	WeightedSum(int dimension);
	double compute(double* objective_vector, double* weight_vector);
	void update(double* objective_vector);
};
#endif


#ifndef __PenaltyBoundaryIntersection__
#define __PenaltyBoundaryIntersection__
#include <math.h>
#include "Point.h"
class PenaltyBoundaryIntersection : public AggregationFunction {
public:
	double theta_;
	PenaltyBoundaryIntersection(int dimension, double theta = 5.0);
	double compute(double* objective_vector, double* weight_vector);
	void update(double* objective_vector);
};
#endif


#ifndef __Tschebycheff__
#define __Tschebycheff__
#include <math.h>
#include "Point.h"
class Tschebycheff : public AggregationFunction {
public:
	Tschebycheff(int dimension);
	double compute(double* objective_vector, double* weight_vector);
	void update(double* objective_vector);
};
#endif
