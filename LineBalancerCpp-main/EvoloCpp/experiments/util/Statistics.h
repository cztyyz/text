#ifndef __Statistics__
#define __Statistics__
#include <vector>
/*
* This class provides methods for computing some statistics
*/
class Statistics {
public:
	static double calculate_median(std::vector<double>vector_, int first, int last);
	static double calculate_IQR(std::vector<double>vector_);
};
#endif