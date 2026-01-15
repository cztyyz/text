#include "F01_F25.h"

const std::string F01ShiftedSphere::FUNCTION_NAME = "Shifted Sphere Function";
const std::string F01ShiftedSphere::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/sphere_func_data.txt";
F01ShiftedSphere::F01ShiftedSphere(int dimension, double bias) : F01ShiftedSphere(dimension, bias, DEFAULT_FILE_DATA) {
}
F01ShiftedSphere::F01ShiftedSphere(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
}
F01ShiftedSphere::~F01ShiftedSphere() {
	delete[] m_o;
	delete[] m_z;
}
/*
* Function body
*/
double F01ShiftedSphere::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::sphere(m_z, m_dimension);
	result += m_bias;
	return result;
}


const std::string F02ShiftedSchwefel::FUNCTION_NAME = "Shifted Schwefel's Problem 1.2";
const std::string F02ShiftedSchwefel::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/schwefel_102_data.txt";
F02ShiftedSchwefel::F02ShiftedSchwefel(int dimension, double bias) : F02ShiftedSchwefel(dimension, bias, DEFAULT_FILE_DATA) {
}
F02ShiftedSchwefel::F02ShiftedSchwefel(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
}
F02ShiftedSchwefel::~F02ShiftedSchwefel() {
	delete[] m_o;
	delete[] m_z;
}
/*
* Function body
*/
double F02ShiftedSchwefel::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::schwefel_102(m_z, m_dimension);
	result += m_bias;
	return result;
}


const std::string F03ShiftedRotatedHighCondElliptic::FUNCTION_NAME = "Shifted Rotated High Conditioned Elliptic Function";
const std::string F03ShiftedRotatedHighCondElliptic::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/high_cond_elliptic_rot_data.txt";
const std::string F03ShiftedRotatedHighCondElliptic::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/Elliptic_M_D";
const std::string F03ShiftedRotatedHighCondElliptic::DEFAULT_FILE_MX_SUFFIX = ".txt";
F03ShiftedRotatedHighCondElliptic::F03ShiftedRotatedHighCondElliptic(int dimension, double bias) : F03ShiftedRotatedHighCondElliptic(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F03ShiftedRotatedHighCondElliptic::F03ShiftedRotatedHighCondElliptic(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
	constant = pow(1.0e6, 1.0 / (m_dimension - 1.0));
}
F03ShiftedRotatedHighCondElliptic::~F03ShiftedRotatedHighCondElliptic() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F03ShiftedRotatedHighCondElliptic::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::rotate(m_zM, m_z, m_matrix, m_dimension);
	double sum = 0.0;
	for (int i = 0; i < m_dimension; i++) {
		sum += pow(constant, i) * m_zM[i] * m_zM[i];
	}
	result = sum + m_bias;
	return result;
}
std::string F03ShiftedRotatedHighCondElliptic::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F04ShiftedSchwefelNoise::FUNCTION_NAME = "Shifted Schwefel's Problem 1.2 with Noise in Fitness";
const std::string F04ShiftedSchwefelNoise::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/schwefel_102_data.txt";
F04ShiftedSchwefelNoise::F04ShiftedSchwefelNoise(int dimension, double bias) : F04ShiftedSchwefelNoise(dimension, bias, DEFAULT_FILE_DATA) {
}
F04ShiftedSchwefelNoise::F04ShiftedSchwefelNoise(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
}
F04ShiftedSchwefelNoise::~F04ShiftedSchwefelNoise() {
	delete[] m_o;
	delete[] m_z;
}
/*
* Function body
*/
double F04ShiftedSchwefelNoise::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::schwefel_102(m_z, m_dimension);
	// NOISE
	// Comment the next line to remove the noise
	result *= (1.0 + 0.4 * fabs(Benchmark::dist(Benchmark::e2)));
	result += m_bias;
	return result;
}


const std::string F05SchwefelGlobalOptBound::FUNCTION_NAME = "Schwefel's Problem 2.6 with Global Optimum on Bounds";
const std::string F05SchwefelGlobalOptBound::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/schwefel_206_data.txt";
F05SchwefelGlobalOptBound::F05SchwefelGlobalOptBound(int dimension, double bias) : F05SchwefelGlobalOptBound(dimension, bias, DEFAULT_FILE_DATA) {
}
F05SchwefelGlobalOptBound::F05SchwefelGlobalOptBound(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_A = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_A[i] = new double[m_dimension];
	}
	m_B = new double[m_dimension];
	m_z = new double[m_dimension];
	double** m_data = new double* [m_dimension + 1];
	for (int i = 0; i < m_dimension + 1; i++) {
		m_data[i] = new double[m_dimension];
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, m_dimension + 1, m_dimension, m_data);
	for (int i = 0; i < m_dimension; i++) {
		if ((i + 1) <= ceil(m_dimension / 4.0)) {
			m_o[i] = -100.0;
		}
		else if ((i + 1) >= floor((3.0 * m_dimension) / 4.0)) {
			m_o[i] = 100.0;
		}
		else {
			m_o[i] = m_data[0][i];
		}
	}
	for (int i = 0; i < m_dimension; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_A[i][j] = m_data[i + 1][j];
		}
	}
	Benchmark::Ax(m_B, m_A, m_o, m_dimension);
	for (int i = 0; i < m_dimension + 1; i++) {
		delete[] m_data[i];
	}
	delete[] m_data;
}
F05SchwefelGlobalOptBound::~F05SchwefelGlobalOptBound() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_A[i];
	}
	delete[] m_A;
	delete[] m_B;
	delete[] m_z;
}
/*
* Function body
*/
double F05SchwefelGlobalOptBound::f(double* x) {
	double max = -std::numeric_limits<double>::max();
	Benchmark::Ax(m_z, m_A, x, m_dimension);
	for (int i = 0; i < m_dimension; i++) {
		double temp = fabs(m_z[i] - m_B[i]);
		if (max < temp) {
			max = temp;
		}
	}
	return (max + m_bias);
}


const std::string F06ShiftedRosenbrock::FUNCTION_NAME = "Shifted Rosenbrock's Function";
const std::string F06ShiftedRosenbrock::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/rosenbrock_func_data.txt";
F06ShiftedRosenbrock::F06ShiftedRosenbrock(int dimension, double bias) : F06ShiftedRosenbrock(dimension, bias, DEFAULT_FILE_DATA) {
}
F06ShiftedRosenbrock::F06ShiftedRosenbrock(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	// z = x - o + 1 = x - (o - 1)
	// Do the "(o - 1)" part first
	for (int i = 0; i < m_dimension; i++) {
		m_o[i] -= 1.0;
	}
}
F06ShiftedRosenbrock::~F06ShiftedRosenbrock() {
	delete[] m_o;
	delete[] m_z;
}
/*
* Function body
*/
double F06ShiftedRosenbrock::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::rosenbrock(m_z, m_dimension);
	result += m_bias;
	return result;
}


const std::string F07ShiftedRotatedGriewank::FUNCTION_NAME = "Shifted Rotated Griewank's Function without Bounds";
const std::string F07ShiftedRotatedGriewank::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/griewank_func_data.txt";
const std::string F07ShiftedRotatedGriewank::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/griewank_M_D";
const std::string F07ShiftedRotatedGriewank::DEFAULT_FILE_MX_SUFFIX = ".txt";
F07ShiftedRotatedGriewank::F07ShiftedRotatedGriewank(int dimension, double bias) : F07ShiftedRotatedGriewank(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F07ShiftedRotatedGriewank::F07ShiftedRotatedGriewank(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
}
F07ShiftedRotatedGriewank::~F07ShiftedRotatedGriewank() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F07ShiftedRotatedGriewank::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::rotate(m_zM, m_z, m_matrix, m_dimension);
	result = Benchmark::griewank(m_zM, m_dimension);
	result += m_bias;
	return result;
}
std::string F07ShiftedRotatedGriewank::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F08ShiftedRotatedAckleyGlobalOptBound::FUNCTION_NAME = "Shifted Rotated Ackley's Function with Global Optimum on Bounds";
const std::string F08ShiftedRotatedAckleyGlobalOptBound::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/ackley_func_data.txt";
const std::string F08ShiftedRotatedAckleyGlobalOptBound::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/ackley_M_D";
const std::string F08ShiftedRotatedAckleyGlobalOptBound::DEFAULT_FILE_MX_SUFFIX = ".txt";
F08ShiftedRotatedAckleyGlobalOptBound::F08ShiftedRotatedAckleyGlobalOptBound(int dimension, double bias) : F08ShiftedRotatedAckleyGlobalOptBound(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F08ShiftedRotatedAckleyGlobalOptBound::F08ShiftedRotatedAckleyGlobalOptBound(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
	for (int i = 0; i < m_dimension; i += 2) {
		m_o[i] = -32.0;
	}
}
F08ShiftedRotatedAckleyGlobalOptBound::~F08ShiftedRotatedAckleyGlobalOptBound() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F08ShiftedRotatedAckleyGlobalOptBound::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::rotate(m_zM, m_z, m_matrix, m_dimension);
	result = Benchmark::ackley(m_zM, m_dimension);
	result += m_bias;
	return result;
}
std::string F08ShiftedRotatedAckleyGlobalOptBound::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F09ShiftedRastrigin::FUNCTION_NAME = "Shifted Rastrigin's Function";
const std::string F09ShiftedRastrigin::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/rastrigin_func_data.txt";
F09ShiftedRastrigin::F09ShiftedRastrigin(int dimension, double bias) : F09ShiftedRastrigin(dimension, bias, DEFAULT_FILE_DATA) {
}
F09ShiftedRastrigin::F09ShiftedRastrigin(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
}
F09ShiftedRastrigin::~F09ShiftedRastrigin() {
	delete[] m_o;
	delete[] m_z;
}
/*
* Function body
*/
double F09ShiftedRastrigin::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::rastrigin(m_z, m_dimension);
	result += m_bias;
	return result;
}


const std::string F10ShiftedRotatedRastrigin::FUNCTION_NAME = "Shifted Rotated Rastrigin's Function";
const std::string F10ShiftedRotatedRastrigin::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/rastrigin_func_data.txt";
const std::string F10ShiftedRotatedRastrigin::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/rastrigin_M_D";
const std::string F10ShiftedRotatedRastrigin::DEFAULT_FILE_MX_SUFFIX = ".txt";
F10ShiftedRotatedRastrigin::F10ShiftedRotatedRastrigin(int dimension, double bias) : F10ShiftedRotatedRastrigin(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F10ShiftedRotatedRastrigin::F10ShiftedRotatedRastrigin(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
}
F10ShiftedRotatedRastrigin::~F10ShiftedRotatedRastrigin() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F10ShiftedRotatedRastrigin::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::rotate(m_zM, m_z, m_matrix, m_dimension);
	result = Benchmark::rastrigin(m_zM, m_dimension);
	result += m_bias;
	return result;
}
std::string F10ShiftedRotatedRastrigin::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F11ShiftedRotatedWeierstrass::FUNCTION_NAME = "Shifted Rotated Weierstrass Function";
const std::string F11ShiftedRotatedWeierstrass::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/weierstrass_data.txt";
const std::string F11ShiftedRotatedWeierstrass::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/weierstrass_M_D";
const std::string F11ShiftedRotatedWeierstrass::DEFAULT_FILE_MX_SUFFIX = ".txt";
const int F11ShiftedRotatedWeierstrass::Kmax = 20;
const double F11ShiftedRotatedWeierstrass::a = 0.5;
const double F11ShiftedRotatedWeierstrass::b = 3.0;
F11ShiftedRotatedWeierstrass::F11ShiftedRotatedWeierstrass(int dimension, double bias) : F11ShiftedRotatedWeierstrass(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F11ShiftedRotatedWeierstrass::F11ShiftedRotatedWeierstrass(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
}
F11ShiftedRotatedWeierstrass::~F11ShiftedRotatedWeierstrass() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F11ShiftedRotatedWeierstrass::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::xA(m_zM, m_z, m_matrix, m_dimension);
	result = Benchmark::weierstrass(m_zM, m_dimension, a, b, Kmax);
	result += m_bias;
	return result;
}
std::string F11ShiftedRotatedWeierstrass::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F12Schwefel::FUNCTION_NAME = "Schwefel's Problem 2.13";
const std::string F12Schwefel::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/schwefel_213_data.txt";
F12Schwefel::F12Schwefel(int dimension, double bias) : F12Schwefel(dimension, bias, DEFAULT_FILE_DATA) {
}
F12Schwefel::F12Schwefel(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_a = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_a[i] = new double[m_dimension];
	}
	m_b = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_b[i] = new double[m_dimension];
	}
	m_A = new double[m_dimension];
	m_B = new double[m_dimension];
	// Data:
	// 1. a    100x100
	// 2. b    100x100
	// 3. alpha  1x100
	double** m_data = new double* [100 + 100 + 1];
	for (int i = 0; i < (100 + 100 + 1); i++) {
		m_data[i] = new double[m_dimension];
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, (100 + 100 + 1), m_dimension, m_data);
	for (int i = 0; i < m_dimension; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_a[i][j] = m_data[i][j];
			m_b[i][j] = m_data[100 + i][j];
		}
		m_o[i] = m_data[100 + 100][i];
	}
	for (int i = 0; i < m_dimension; i++) {
		m_A[i] = 0.0;
		for (int j = 0; j < m_dimension; j++) {
			m_A[i] += (m_a[i][j] * sin(m_o[j]) + m_b[i][j] * cos(m_o[j]));
		}
	}
	for (int i = 0; i < (100 + 100 + 1); i++) {
		delete[] m_data[i];
	}
	delete[] m_data;
}
F12Schwefel::~F12Schwefel() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_a[i];
	}
	delete[] m_a;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_b[i];
	}
	delete[] m_b;
	delete[] m_A;
	delete[] m_B;
}
/*
* Function body
*/
double F12Schwefel::f(double* x) {
	double sum = 0.0;
	for (int i = 0; i < m_dimension; i++) {
		m_B[i] = 0.0;
		for (int j = 0; j < m_dimension; j++) {
			m_B[i] += (m_a[i][j] * sin(x[j]) + m_b[i][j] * cos(x[j]));
		}
		double temp = m_A[i] - m_B[i];
		sum += (temp * temp);
	}
	return (sum + m_bias);
}


const std::string F13ShiftedExpandedGriewankRosenbrock::FUNCTION_NAME = "Shifted Expanded Griewank's plus Rosenbrock's Function";
const std::string F13ShiftedExpandedGriewankRosenbrock::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/EF8F2_func_data.txt";
F13ShiftedExpandedGriewankRosenbrock::F13ShiftedExpandedGriewankRosenbrock(int dimension, double bias) : F13ShiftedExpandedGriewankRosenbrock(dimension, bias, DEFAULT_FILE_DATA) {
}
F13ShiftedExpandedGriewankRosenbrock::F13ShiftedExpandedGriewankRosenbrock(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_z = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	// z = x - o + 1 = x - (o - 1)
	// Do the "(o - 1)" part first
	for (int i = 0; i < m_dimension; i++) {
		m_o[i] -= 1.0;
	}
}
F13ShiftedExpandedGriewankRosenbrock::~F13ShiftedExpandedGriewankRosenbrock() {
	delete[] m_o;
	delete[] m_z;
}
double F13ShiftedExpandedGriewankRosenbrock::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	result = Benchmark::F8F2(m_z, m_dimension);
	result += m_bias;
	return result;
}


const std::string F14ShiftedRotatedExpandedScaffer::FUNCTION_NAME = "Shifted Rotated Expanded Scaffer's F6 Function";
const std::string F14ShiftedRotatedExpandedScaffer::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/E_ScafferF6_func_data.txt";
const std::string F14ShiftedRotatedExpandedScaffer::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/E_ScafferF6_M_D";
const std::string F14ShiftedRotatedExpandedScaffer::DEFAULT_FILE_MX_SUFFIX = ".txt";
F14ShiftedRotatedExpandedScaffer::F14ShiftedRotatedExpandedScaffer(int dimension, double bias) : F14ShiftedRotatedExpandedScaffer(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F14ShiftedRotatedExpandedScaffer::F14ShiftedRotatedExpandedScaffer(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double[m_dimension];
	m_matrix = new double* [m_dimension];
	for (int i = 0; i < m_dimension; i++) {
		m_matrix[i] = new double[m_dimension];
	}
	m_z = new double[m_dimension];
	m_zM = new double[m_dimension];
	// Load the shifted global optimum
	Benchmark::loadRowVectorFromFile(file_data, m_dimension, m_o);
	Benchmark::loadMatrixFromFile(file_m, m_dimension, m_dimension, m_matrix);
}
F14ShiftedRotatedExpandedScaffer::~F14ShiftedRotatedExpandedScaffer() {
	delete[] m_o;
	for (int i = 0; i < m_dimension; i++) {
		delete[] m_matrix[i];
	}
	delete[] m_matrix;
	delete[] m_z;
	delete[] m_zM;
}
/*
* Function body
*/
double F14ShiftedRotatedExpandedScaffer::f(double* x) {
	double result = 0.0;
	Benchmark::shift(m_z, x, m_o, m_dimension);
	Benchmark::rotate(m_zM, m_z, m_matrix, m_dimension);
	result = Benchmark::EScafferF6(m_zM, m_dimension);
	result += m_bias;
	return result;
}
std::string F14ShiftedRotatedExpandedScaffer::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}

const std::string F15HybridComposition1::FUNCTION_NAME = "Hybrid Composition Function 1";
const std::string F15HybridComposition1::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func1_data.txt";
const double F15HybridComposition1::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  1.0,  1.0,  1.0,  1.0,  1.0
};
const double F15HybridComposition1::m_lambda[NUM_FUNC] = {
  1.0,        1.0,        10.0,       10.0,
  5.0 / 60.0,   5.0 / 60.0,   5.0 / 32.0,   5.0 / 32.0,
  5.0 / 100.0,  5.0 / 100.0
};
const double F15HybridComposition1::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F15HybridComposition1::F15HybridComposition1(int dimension, double bias) : F15HybridComposition1(dimension, bias, DEFAULT_FILE_DATA) {
}
F15HybridComposition1::F15HybridComposition1(int dimension, double bias, std::string file_data) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	// Generate identity matrices
	for (int i = 0; i < NUM_FUNC; i++) {
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
			for (int k = 0; k < m_dimension; k++) {
				m_M[i][j][k] = 0.0;
			}
		}
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j][j] = 1.0;
		}
	}
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F15HybridComposition1::~F15HybridComposition1() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F15HybridComposition1::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F15HybridComposition1::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::rastrigin(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::weierstrass(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::griewank(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::ackley(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::sphere(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F15HybridComposition1::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}


const std::string F16RotatedHybridComposition1::FUNCTION_NAME = "Rotated Hybrid Composition Function 1";
const std::string F16RotatedHybridComposition1::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func1_data.txt";
const std::string F16RotatedHybridComposition1::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func1_M_D";
const std::string F16RotatedHybridComposition1::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F16RotatedHybridComposition1::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  1.0,  1.0,  1.0,  1.0,  1.0
};
const double F16RotatedHybridComposition1::m_lambda[NUM_FUNC] = {
  1.0,        1.0,        10.0,       10.0,
  5.0 / 60.0,   5.0 / 60.0,   5.0 / 32.0,   5.0 / 32.0,
  5.0 / 100.0,  5.0 / 100.0
};
const double F16RotatedHybridComposition1::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F16RotatedHybridComposition1::F16RotatedHybridComposition1(int dimension, double bias) : F16RotatedHybridComposition1(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F16RotatedHybridComposition1::F16RotatedHybridComposition1(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F16RotatedHybridComposition1::~F16RotatedHybridComposition1() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F16RotatedHybridComposition1::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F16RotatedHybridComposition1::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::rastrigin(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::weierstrass(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::griewank(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::ackley(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::sphere(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F16RotatedHybridComposition1::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F16RotatedHybridComposition1::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F17RotatedHybridComposition1Noise::FUNCTION_NAME = "Rotated Hybrid Composition Function 1 with Noise in Fitness";
const std::string F17RotatedHybridComposition1Noise::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func1_data.txt";
const std::string F17RotatedHybridComposition1Noise::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func1_M_D";
const std::string F17RotatedHybridComposition1Noise::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F17RotatedHybridComposition1Noise::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  1.0,  1.0,  1.0,  1.0,  1.0
};
const double F17RotatedHybridComposition1Noise::m_lambda[NUM_FUNC] = {
  1.0,        1.0,        10.0,       10.0,
  5.0 / 60.0,   5.0 / 60.0,   5.0 / 32.0,   5.0 / 32.0,
  5.0 / 100.0,  5.0 / 100.0
};
const double F17RotatedHybridComposition1Noise::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F17RotatedHybridComposition1Noise::F17RotatedHybridComposition1Noise(int dimension, double bias) : F17RotatedHybridComposition1Noise(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F17RotatedHybridComposition1Noise::F17RotatedHybridComposition1Noise(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F17RotatedHybridComposition1Noise::~F17RotatedHybridComposition1Noise() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F17RotatedHybridComposition1Noise::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F17RotatedHybridComposition1Noise::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::rastrigin(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::weierstrass(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::griewank(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::ackley(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::sphere(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F17RotatedHybridComposition1Noise::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	// NOISE
	// Comment the next line to remove the noise
	result *= (1.0 + 0.2 * fabs(Benchmark::dist(Benchmark::e2)));
	return result;
}
std::string F17RotatedHybridComposition1Noise::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F18RotatedHybridComposition2::FUNCTION_NAME = "Rotated Hybrid Composition Function 2";
const std::string F18RotatedHybridComposition2::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_data.txt";
const std::string F18RotatedHybridComposition2::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_M_D";
const std::string F18RotatedHybridComposition2::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F18RotatedHybridComposition2::m_sigma[NUM_FUNC] = {
  1.0,  2.0,  1.5,  1.5,  1.0,  1.0,
  1.5,  1.5,  2.0,  2.0
};
const double F18RotatedHybridComposition2::m_lambda[NUM_FUNC] = {
  2.0 * 5.0 / 32.0, 5.0 / 32.0,   2.0 * 1,    1.0,            2.0 * 5.0 / 100.0,
  5.0 / 100.0,    2.0 * 10.0,   10.0,     2.0 * 5.0 / 60.0,   5.0 / 60.0
};
const double F18RotatedHybridComposition2::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F18RotatedHybridComposition2::F18RotatedHybridComposition2(int dimension, double bias) : F18RotatedHybridComposition2(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F18RotatedHybridComposition2::F18RotatedHybridComposition2(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	for (int i = 0; i < m_dimension; i++) {
		m_o[9][i] = 0.0;
	}
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F18RotatedHybridComposition2::~F18RotatedHybridComposition2() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F18RotatedHybridComposition2::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F18RotatedHybridComposition2::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::ackley(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::sphere(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F18RotatedHybridComposition2::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F18RotatedHybridComposition2::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F19RotatedHybridComposition2NarrowBasinGlobalOpt::FUNCTION_NAME = "Rotated Hybrid Composition Function 2 with narrow basin global optimum";
const std::string F19RotatedHybridComposition2NarrowBasinGlobalOpt::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_data.txt";
const std::string F19RotatedHybridComposition2NarrowBasinGlobalOpt::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_M_D";
const std::string F19RotatedHybridComposition2NarrowBasinGlobalOpt::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F19RotatedHybridComposition2NarrowBasinGlobalOpt::m_sigma[NUM_FUNC] = {
  1.0,  2.0,  1.5,  1.5,  1.0,  1.0,
  1.5,  1.5,  2.0,  2.0
};
const double F19RotatedHybridComposition2NarrowBasinGlobalOpt::m_lambda[NUM_FUNC] = {
  2.0 * 5.0 / 32.0, 5.0 / 32.0,   2.0 * 1,    1.0,            2.0 * 5.0 / 100.0,
  5.0 / 100.0,    2.0 * 10.0,   10.0,     2.0 * 5.0 / 60.0,   5.0 / 60.0
};
const double F19RotatedHybridComposition2NarrowBasinGlobalOpt::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F19RotatedHybridComposition2NarrowBasinGlobalOpt::F19RotatedHybridComposition2NarrowBasinGlobalOpt(int dimension, double bias) : F19RotatedHybridComposition2NarrowBasinGlobalOpt(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F19RotatedHybridComposition2NarrowBasinGlobalOpt::F19RotatedHybridComposition2NarrowBasinGlobalOpt(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	for (int i = 0; i < m_dimension; i++) {
		m_o[9][i] = 0.0;
	}
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F19RotatedHybridComposition2NarrowBasinGlobalOpt::~F19RotatedHybridComposition2NarrowBasinGlobalOpt() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F19RotatedHybridComposition2NarrowBasinGlobalOpt::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F19RotatedHybridComposition2NarrowBasinGlobalOpt::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::ackley(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::sphere(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F19RotatedHybridComposition2NarrowBasinGlobalOpt::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F19RotatedHybridComposition2NarrowBasinGlobalOpt::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F20RotatedHybridComposition2GlobalOptBound::FUNCTION_NAME = "Rotated Hybrid Composition Function 2 with Global Optimum on the Bounds";
const std::string F20RotatedHybridComposition2GlobalOptBound::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_data.txt";
const std::string F20RotatedHybridComposition2GlobalOptBound::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func2_M_D";
const std::string F20RotatedHybridComposition2GlobalOptBound::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F20RotatedHybridComposition2GlobalOptBound::m_sigma[NUM_FUNC] = {
  1.0,  2.0,  1.5,  1.5,  1.0,  1.0,
  1.5,  1.5,  2.0,  2.0
};
const double F20RotatedHybridComposition2GlobalOptBound::m_lambda[NUM_FUNC] = {
  2.0 * 5.0 / 32.0, 5.0 / 32.0,   2.0 * 1,    1.0,            2.0 * 5.0 / 100.0,
  5.0 / 100.0,    2.0 * 10.0,   10.0,     2.0 * 5.0 / 60.0,   5.0 / 60.0
};
const double F20RotatedHybridComposition2GlobalOptBound::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F20RotatedHybridComposition2GlobalOptBound::F20RotatedHybridComposition2GlobalOptBound(int dimension, double bias) : F20RotatedHybridComposition2GlobalOptBound(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F20RotatedHybridComposition2GlobalOptBound::F20RotatedHybridComposition2GlobalOptBound(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	for (int i = 0; i < m_dimension; i++) {
		m_o[9][i] = 0.0;
	}
	for (int i = 1; i < m_dimension; i += 2) {
		m_o[0][i] = 5.0;
	}
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F20RotatedHybridComposition2GlobalOptBound::~F20RotatedHybridComposition2GlobalOptBound() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F20RotatedHybridComposition2GlobalOptBound::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F20RotatedHybridComposition2GlobalOptBound::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::ackley(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::sphere(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F20RotatedHybridComposition2GlobalOptBound::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F20RotatedHybridComposition2GlobalOptBound::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F21RotatedHybridComposition3::FUNCTION_NAME = "Rotated Hybrid Composition Function 3";
const std::string F21RotatedHybridComposition3::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_data.txt";
const std::string F21RotatedHybridComposition3::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_M_D";
const std::string F21RotatedHybridComposition3::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F21RotatedHybridComposition3::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  2.0,  2.0,  2.0,  2.0,  2.0
};
const double F21RotatedHybridComposition3::m_lambda[NUM_FUNC] = {
	5.0 * 5.0 / 100.0,  5.0 / 100.0,    5.0 * 1.0,    1.0,            5.0 * 1.0,
	1.0,            5.0 * 10.0,     10.0,       5.0 * 5.0 / 200.0,  5.0 / 200.0
};
const double F21RotatedHybridComposition3::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F21RotatedHybridComposition3::F21RotatedHybridComposition3(int dimension, double bias) : F21RotatedHybridComposition3(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F21RotatedHybridComposition3::F21RotatedHybridComposition3(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F21RotatedHybridComposition3::~F21RotatedHybridComposition3() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F21RotatedHybridComposition3::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F21RotatedHybridComposition3::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::EScafferF6(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::F8F2(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F21RotatedHybridComposition3::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F21RotatedHybridComposition3::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F22RotatedHybridComposition3HighCondNumMatrix::FUNCTION_NAME = "Rotated Hybrid Composition Function 3 with High Condition Number Matrix";
const std::string F22RotatedHybridComposition3HighCondNumMatrix::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_data.txt";
const std::string F22RotatedHybridComposition3HighCondNumMatrix::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_HM_D";
const std::string F22RotatedHybridComposition3HighCondNumMatrix::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F22RotatedHybridComposition3HighCondNumMatrix::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  2.0,  2.0,  2.0,  2.0,  2.0
};
const double F22RotatedHybridComposition3HighCondNumMatrix::m_lambda[NUM_FUNC] = {
	5.0 * 5.0 / 100.0,  5.0 / 100.0,    5.0 * 1.0,    1.0,            5.0 * 1.0,
	1.0,            5.0 * 10.0,     10.0,       5.0 * 5.0 / 200.0,  5.0 / 200.0
};
const double F22RotatedHybridComposition3HighCondNumMatrix::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F22RotatedHybridComposition3HighCondNumMatrix::F22RotatedHybridComposition3HighCondNumMatrix(int dimension, double bias) : F22RotatedHybridComposition3HighCondNumMatrix(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F22RotatedHybridComposition3HighCondNumMatrix::F22RotatedHybridComposition3HighCondNumMatrix(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F22RotatedHybridComposition3HighCondNumMatrix::~F22RotatedHybridComposition3HighCondNumMatrix() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F22RotatedHybridComposition3HighCondNumMatrix::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F22RotatedHybridComposition3HighCondNumMatrix::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::EScafferF6(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::F8F2(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F22RotatedHybridComposition3HighCondNumMatrix::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F22RotatedHybridComposition3HighCondNumMatrix::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F23NoncontinuousRotatedHybridComposition3::FUNCTION_NAME = "Non-Continuous Rotated Hybrid Composition Function 3";
const std::string F23NoncontinuousRotatedHybridComposition3::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_data.txt";
const std::string F23NoncontinuousRotatedHybridComposition3::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func3_M_D";
const std::string F23NoncontinuousRotatedHybridComposition3::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F23NoncontinuousRotatedHybridComposition3::m_sigma[NUM_FUNC] = {
  1.0,  1.0,  1.0,  1.0,  1.0,
  2.0,  2.0,  2.0,  2.0,  2.0
};
const double F23NoncontinuousRotatedHybridComposition3::m_lambda[NUM_FUNC] = {
	5.0 * 5.0 / 100.0,  5.0 / 100.0,    5.0 * 1.0,    1.0,            5.0 * 1.0,
	1.0,            5.0 * 10.0,     10.0,       5.0 * 5.0 / 200.0,  5.0 / 200.0
};
const double F23NoncontinuousRotatedHybridComposition3::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F23NoncontinuousRotatedHybridComposition3::F23NoncontinuousRotatedHybridComposition3(int dimension, double bias) : F23NoncontinuousRotatedHybridComposition3(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F23NoncontinuousRotatedHybridComposition3::F23NoncontinuousRotatedHybridComposition3(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F23NoncontinuousRotatedHybridComposition3::~F23NoncontinuousRotatedHybridComposition3() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F23NoncontinuousRotatedHybridComposition3::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F23NoncontinuousRotatedHybridComposition3::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
	case 1:
		result = Benchmark::EScafferF6(x, length);
		break;
	case 2:
	case 3:
		result = Benchmark::rastrigin(x, length);
		break;
	case 4:
	case 5:
		result = Benchmark::F8F2(x, length);
		break;
	case 6:
	case 7:
		result = Benchmark::weierstrass(x, length);
		break;
	case 8:
	case 9:
		result = Benchmark::griewank(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F23NoncontinuousRotatedHybridComposition3::f(double* x) {
	double result = 0.0;
	for (int i = 0; i < m_dimension; i++) {
		x[i] = Benchmark::myXRound(x[i], m_o[0][i]);
	}
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F23NoncontinuousRotatedHybridComposition3::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F24RotatedHybridComposition4::FUNCTION_NAME = "Rotated Hybrid Composition Function 4";
const std::string F24RotatedHybridComposition4::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func4_data.txt";
const std::string F24RotatedHybridComposition4::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func4_M_D";
const std::string F24RotatedHybridComposition4::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F24RotatedHybridComposition4::m_sigma[NUM_FUNC] = {
  2.0,  2.0,  2.0,  2.0,  2.0,
  2.0,  2.0,  2.0,  2.0,  2.0
};
const double F24RotatedHybridComposition4::m_lambda[NUM_FUNC] = {
	10.0,       5.0 / 20.0,   1.0,   5.0 / 32.0,   1.0,
	5.0 / 100.0,  5.0 / 50.0,   1.0,   5.0 / 100.0,  5.0 / 100.0
};
const double F24RotatedHybridComposition4::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F24RotatedHybridComposition4::F24RotatedHybridComposition4(int dimension, double bias) : F24RotatedHybridComposition4(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F24RotatedHybridComposition4::F24RotatedHybridComposition4(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F24RotatedHybridComposition4::~F24RotatedHybridComposition4() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F24RotatedHybridComposition4::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F24RotatedHybridComposition4::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
		result = Benchmark::weierstrass(x, length);
		break;
	case 1:
		result = Benchmark::EScafferF6(x, length);
		break;
	case 2:
		result = Benchmark::F8F2(x, length);
		break;
	case 3:
		result = Benchmark::ackley(x, length);
		break;
	case 4:
		result = Benchmark::rastrigin(x, length);
		break;
	case 5:
		result = Benchmark::griewank(x, length);
		break;
	case 6:
		result = Benchmark::EScafferF6NonCont(x, length);
		break;
	case 7:
		result = Benchmark::rastriginNonCont(x, length);
		break;
	case 8:
		result = Benchmark::elliptic(x, length);
		break;
	case 9:
		result = Benchmark::sphere_noise(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F24RotatedHybridComposition4::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F24RotatedHybridComposition4::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}


const std::string F25RotatedHybridComposition4Bound::FUNCTION_NAME = "Rotated Hybrid Composition Function 4 without bounds";
const std::string F25RotatedHybridComposition4Bound::DEFAULT_FILE_DATA = "../../resources/cec2005CompetitionResources/supportData/hybrid_func4_data.txt";
const std::string F25RotatedHybridComposition4Bound::DEFAULT_FILE_MX_PREFIX = "../../resources/cec2005CompetitionResources/supportData/hybrid_func4_M_D";
const std::string F25RotatedHybridComposition4Bound::DEFAULT_FILE_MX_SUFFIX = ".txt";
const double F25RotatedHybridComposition4Bound::m_sigma[NUM_FUNC] = {
  2.0,  2.0,  2.0,  2.0,  2.0,
  2.0,  2.0,  2.0,  2.0,  2.0
};
const double F25RotatedHybridComposition4Bound::m_lambda[NUM_FUNC] = {
	10.0,       5.0 / 20.0,   1.0,   5.0 / 32.0,   1.0,
	5.0 / 100.0,  5.0 / 50.0,   1.0,   5.0 / 100.0,  5.0 / 100.0
};
const double F25RotatedHybridComposition4Bound::m_func_biases[NUM_FUNC] = {
  0.0,    100.0,  200.0,  300.0,  400.0,
  500.0,  600.0,  700.0,  800.0,  900.0
};
F25RotatedHybridComposition4Bound::F25RotatedHybridComposition4Bound(int dimension, double bias) : F25RotatedHybridComposition4Bound(dimension, bias, DEFAULT_FILE_DATA, getFileMxName(DEFAULT_FILE_MX_PREFIX, dimension, DEFAULT_FILE_MX_SUFFIX)) {
}
F25RotatedHybridComposition4Bound::F25RotatedHybridComposition4Bound(int dimension, double bias, std::string file_data, std::string file_m) : TestFunc(dimension, bias, FUNCTION_NAME) {
	// Note: dimension starts from 0
	m_o = new double* [NUM_FUNC];
	m_M = new double** [NUM_FUNC];
	m_testPoint = new double[m_dimension];
	m_testPointM = new double[m_dimension];
	m_fmax = new double[NUM_FUNC];
	m_w = new double[NUM_FUNC];
	m_z = new double* [NUM_FUNC];
	m_zM = new double* [NUM_FUNC];
	for (int i = 0; i < NUM_FUNC; i++) {
		m_o[i] = new double[m_dimension];
		m_z[i] = new double[m_dimension];
		m_zM[i] = new double[m_dimension];
		m_M[i] = new double* [m_dimension];
		for (int j = 0; j < m_dimension; j++) {
			m_M[i][j] = new double[m_dimension];
		}
	}
	// Load the shifted global optimum
	Benchmark::loadMatrixFromFile(file_data, NUM_FUNC, m_dimension, m_o);
	Benchmark::loadNMatrixFromFile(file_m, NUM_FUNC, m_dimension, m_dimension, m_M);
	// Initialize the hybrid composition job object
	theJob = new MyHCJob(NUM_FUNC);
	theJob->num_func = NUM_FUNC;
	theJob->num_dim = m_dimension;
	theJob->C = 2000.0;
	for (int i = 0; i < NUM_FUNC; i++) {
		theJob->sigma[i] = m_sigma[i];
		theJob->biases[i] = m_func_biases[i];
		theJob->lambda[i] = m_lambda[i];
	}
	theJob->o = m_o;
	theJob->M = m_M;
	theJob->w = m_w;
	theJob->z = m_z;
	theJob->zM = m_zM;
	// Calculate/estimate the fmax for all the functions involved
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			m_testPoint[j] = (5.0 / m_lambda[i]);
		}
		Benchmark::rotate(m_testPointM, m_testPoint, m_M[i], m_dimension);
		m_fmax[i] = fabs(theJob->basic_func(i, m_testPointM, m_dimension));
	}
	theJob->fmax = m_fmax;
}
F25RotatedHybridComposition4Bound::~F25RotatedHybridComposition4Bound() {
	for (int i = 0; i < NUM_FUNC; i++) {
		delete[] m_o[i];
		delete[] m_z[i];
		delete[] m_zM[i];
	}
	for (int i = 0; i < NUM_FUNC; i++) {
		for (int j = 0; j < m_dimension; j++) {
			delete[] m_M[i][j];
		}
		delete[] m_M[i];
	}
	delete[] m_o;
	delete[] m_M;
	delete[] m_testPoint;
	delete[] m_testPointM;
	delete[] m_fmax;
	delete[] m_w;
	delete[] m_z;
	delete[] m_zM;
	delete theJob;
}
F25RotatedHybridComposition4Bound::MyHCJob::MyHCJob(int numFunc) : HCJob(numFunc) {
}
double F25RotatedHybridComposition4Bound::MyHCJob::basic_func(int func_no, double* x, int length) {
	double result = 0.0;
	switch (func_no) {
	case 0:
		result = Benchmark::weierstrass(x, length);
		break;
	case 1:
		result = Benchmark::EScafferF6(x, length);
		break;
	case 2:
		result = Benchmark::F8F2(x, length);
		break;
	case 3:
		result = Benchmark::ackley(x, length);
		break;
	case 4:
		result = Benchmark::rastrigin(x, length);
		break;
	case 5:
		result = Benchmark::griewank(x, length);
		break;
	case 6:
		result = Benchmark::EScafferF6NonCont(x, length);
		break;
	case 7:
		result = Benchmark::rastriginNonCont(x, length);
		break;
	case 8:
		result = Benchmark::elliptic(x, length);
		break;
	case 9:
		result = Benchmark::sphere_noise(x, length);
		break;
	default:
		std::cerr << "func_no is out of range." << std::endl;
		exit(-1);
	}
	return result;
}
/*
* Function body
*/
double F25RotatedHybridComposition4Bound::f(double* x) {
	double result = 0.0;
	result = Benchmark::hybrid_composition(x, theJob, m_dimension);
	result += m_bias;
	return result;
}
std::string F25RotatedHybridComposition4Bound::getFileMxName(std::string prefix, int dimension, std::string suffix) {
	std::stringstream sstm;
	sstm << prefix << dimension << suffix;
	return sstm.str();
}

