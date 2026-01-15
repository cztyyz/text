#include "Point.h"

Point::Point() {
}
Point::~Point() {
}


IdealPoint::IdealPoint(int dimension) {
	point.resize(dimension);
	for (int i = 0; i < dimension; i++) {
		point[i] = std::numeric_limits<double>::max();
	}
	dimension_ = dimension;
}
void IdealPoint::update(double* objective_vector) {
	for (int i = 0; i < dimension_; i++) {
		if (objective_vector[i] < point[i]) {
			point[i] = objective_vector[i];
		}
	}
}