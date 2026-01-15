#include <Statistics.h>

/*
* Calculates the median of a vector considering the positions indicated by the parameters first and last
*/
double Statistics::calculate_median(std::vector<double>vector_, int first, int last) {
	double median = 0.0;
	int size = last - first + 1;
	if (size % 2 != 0) {
		median = vector_[first + size / 2];
	}
	else {
		median = (vector_[first + size / 2 - 1] + vector_[first + size / 2]) / 2.0;
	}
	return median;
}
/*
* Calculates the interquartile range (IQR) of a vector of doubles
*/
double Statistics::calculate_IQR(std::vector<double>vector_) {
	double q3 = 0.0;
	double q1 = 0.0;
	if (vector_.size() > 1) {
		if (vector_.size() % 2 != 0) {
			q3 = calculate_median(vector_, (int)vector_.size() / 2 + 1, (int)vector_.size() - 1);
			q1 = calculate_median(vector_, 0, (int)vector_.size() / 2 - 1);
		}
		else {
			q3 = calculate_median(vector_, (int)vector_.size() / 2, (int)vector_.size() - 1);
			q1 = calculate_median(vector_, 0, (int)vector_.size() / 2 - 1);
		}
	}
	return q3 - q1;
}
