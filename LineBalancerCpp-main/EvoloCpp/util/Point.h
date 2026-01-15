#ifndef __Point__
#define __Point__
#include <string>
#include <vector>
class Point {
public:
	int dimension_;
	std::vector<double>point;
	Point();
	~Point();
	virtual void update(double* objective_vector) = 0;
};
#endif


#ifndef __IdealPoint__
#define __IdealPoint__
class IdealPoint : public Point {
public:
	IdealPoint(int dimension);
	void update(double* objective_vector);
};
#endif