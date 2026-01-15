#include "AggregationFunction.h"

AggregationFunction::AggregationFunction() {
}
AggregationFunction::~AggregationFunction() {
	if (ideal_point_ != NULL) {
		delete ideal_point_;
		ideal_point_ = NULL;
	}
}


WeightedSum::WeightedSum(int dimension) {
	dimension_ = dimension;
}
double WeightedSum::compute(double* objective_vector, double* weight_vector) {
	double weight_sum = 0;
	for (int i = 0; i < dimension_; i++) {
		weight_sum += objective_vector[i] * weight_vector[i];
	}
	return weight_sum;
}
void WeightedSum::update(double* objective_vector) {
}


PenaltyBoundaryIntersection::PenaltyBoundaryIntersection(int dimension, double theta) {
	ideal_point_ = new IdealPoint(dimension);
	dimension_ = dimension;
	theta_ = theta;
}
double PenaltyBoundaryIntersection::compute(double* objective_vector, double* weight_vector) {
	double d1 = 0.0, nl = 0.0;
	for (int i = 0; i < dimension_; i++) {
		d1 += (objective_vector[i] - ideal_point_->point[i]) * weight_vector[i];
		nl += pow(weight_vector[i], 2.0);
	}
	nl = sqrt(nl);
	d1 = abs(d1) / nl;
	double d2 = 0.0;
	for (int i = 0; i < dimension_; i++) {
		d2 += pow((objective_vector[i] - ideal_point_->point[i]) - d1 * (weight_vector[i] / nl), 2.0);
	}
	d2 = sqrt(d2);
	return d1 + theta_ * d2;
}
void PenaltyBoundaryIntersection::update(double* objective_vector) {
	ideal_point_->update(objective_vector);
}


Tschebycheff::Tschebycheff(int dimension) {
	ideal_point_ = new IdealPoint(dimension);
	dimension_ = dimension;
}
double Tschebycheff::compute(double* objective_vector, double* weight_vector) {
	double max_fun = -std::numeric_limits<double>::max();
	for (int i = 0; i < dimension_; i++) {
		double diff = fabs(objective_vector[i] - ideal_point_->point[i]);
		double feval;
		if (weight_vector[i] == 0) {
			feval = 0.0001 * diff;
		}
		else {
			feval = diff * weight_vector[i];
		}
		if (feval > max_fun) {
			max_fun = feval;
		}
	}
	return max_fun;
}
void Tschebycheff::update(double* objective_vector) {
	ideal_point_->update(objective_vector);
}
