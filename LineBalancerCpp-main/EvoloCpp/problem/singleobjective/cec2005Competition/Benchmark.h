// Benchmark.h
#ifndef __H_C_JOB__
#define __H_C_JOB__
class HCJob {
public:
	// Number of basic functions
	int num_func;
	// Number of dimensions
	int num_dim;
	// Predefined constant
	double C;
	// Coverage range for each basic function
	double* sigma;
	// Biases for each basic function
	double* biases;
	// Stretch / compress each basic function
	double* lambda;
	// Estimated fmax
	double* fmax;
	// Shift global optimum for each basic function
	double** o;
	// Linear transformation matrix for each basic function
	double*** M;
	// Working areas to avoid memory allocation operations
	double* w;
	double** z;
	double** zM;
	HCJob(int numFunc);
	virtual ~HCJob() = 0;
	virtual double basic_func(int func_no, double* x, int length) = 0;
};
#endif


#ifndef __TEST_FUNC__
#define __TEST_FUNC__
#include <string>
class TestFunc {
protected:
	int m_dimension;
	double m_bias;
	std::string m_func_name;
public:
	TestFunc(int dimension, double bias);
	TestFunc(int dimension, double bias, std::string func_name);
	virtual ~TestFunc() = 0;
	virtual double f(double* x) = 0;
	int dimension();
	double bias();
	std::string name();
};
#endif


#ifndef __BENCHMARK__
#define __BENCHMARK__
#include <string>
#include <iostream>
#include <math.h>
#include <fstream>
#include <random>
#include <sstream>
#include "F01_F25.h"
template <typename T>int sgn(T val) {
	return (T(0) < val) - (val < T(0));
}
class Benchmark {
private:
	static const std::string DEFAULT_FILE_BIAS;
	static const int NUM_TEST_FUNC;
	// For certain functions, some essential data can be calculated beforehand.
	// Hence, a maximum supported number of dimensions should be specified.
	// Specifiy the number of dimensions here if you need more.
	static const int MAX_SUPPORT_DIM;
	static const double PIx2;
	// Instance variables
	double* m_biases;
public:
	Benchmark();
	Benchmark(std::string file_bias);
	~Benchmark();
	// Random number generator
	static std::mt19937 e2;
	static std::normal_distribution<double>dist;
	TestFunc* testFunctionFactory(int func_num, int dimension);
	// Basic functions
	static double sphere(double* x, int length);
	static double sphere_noise(double* x, int length);
	static double schwefel_102(double* x, int length);
	static double rosenbrock(double* x, int length);
	static double F2(double x, double y);
	static double griewank(double* x, int length);
	static double F8(double x);
	static double ackley(double* x, int length);
	static double myRound(double x);
	static double myXRound(double x, double o);
	static double myXRound(double x);
	static double rastrigin(double* x, int length);
	static double rastriginNonCont(double* x, int length);
	static double weierstrass(double* x, int length);
	static double weierstrass(double* x, int length, double a, double b, int Kmax);
	static double F8F2(double* x, int length);
	static double ScafferF6(double x, double y);
	static double EScafferF6(double* x, int length);
	static double EScafferF6NonCont(double* x, int length);
	static double elliptic(double* x, int length);
	static double hybrid_composition(double* x, HCJob* job, int length);
	// Elementary operations
	static void shift(double* results, double* x, double* o, int length);
	static void rotate(double* results, double* x, double** matrix, int length);
	// Matrix & vector operations
	static void xA(double* result, double* x, double** A, int length);
	static void Ax(double* result, double** A, double* x, int length);
	// Utility functions for loading data from given text files
	static void loadRowVectorFromFile(std::string file, int columns, double* row);
	static void loadRowVector(std::ifstream& brSrc, int columns, double* row);
	static void loadNMatrixFromFile(std::string file, int N, int rows, int columns, double*** matrix);
	static void loadMatrixFromFile(std::string file, int rows, int columns, double** matrix);
	static void loadMatrix(std::ifstream& brSrc, int rows, int columns, double** matrix);
};
#endif