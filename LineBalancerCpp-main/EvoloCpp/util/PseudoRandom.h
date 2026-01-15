#ifndef __random_generator__
#define __random_generator__
#include <ctime>
class random_generator {
private:
	int j_rand_;
	double seed_;
	double old_rand_[55];
	void randomize();
	void warmup_random(double seed);
	void advance_random();
	double randomperc();
public:
	random_generator(void);
	~random_generator(void);
	int rand_int(int low, int high);
	double rand_double(double low, double high);
};
#endif


#ifndef __PseudoRandom__
#define __PseudoRandom__
#include <random>
#include <math.h>
/*
* This file is aimed at defining the interface for the random generator.
* The idea is that all the random numbers will be generated using a single
* random generator which will be accesible throug this interface.
*/
class PseudoRandom {
public:
	static random_generator* random_generator_;
	PseudoRandom();
	static double rand_double();
	static int rand_int(int min_bound, int max_bound);
	static double rand_double(double min_bound, double max_bound);
	static double rand_normal(double mean, double standard_deviation);
	static double* rand_sphere(int dimension);
	static double rand_cauchy_distribution();
};
#endif