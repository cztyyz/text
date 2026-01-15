#ifndef __F01_SHIFTED_SPHERE__
#define __F01_SHIFTED_SPHERE__
#include "Benchmark.h"
class F01ShiftedSphere : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F01ShiftedSphere(int dimension, double bias);
	F01ShiftedSphere(int dimension, double bias, std::string file_data);
	~F01ShiftedSphere();
	double f(double* x);
};
#endif


// F02ShiftedSchwefel.h
#ifndef __F02_SHIFTED_SCHWEFEL__
#define __F02_SHIFTED_SCHWEFEL__
#include "Benchmark.h"
class F02ShiftedSchwefel : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F02ShiftedSchwefel(int dimension, double bias);
	F02ShiftedSchwefel(int dimension, double bias, std::string file_data);
	~F02ShiftedSchwefel();
	double f(double* x);
};
#endif


#ifndef __F03_SHIFTED_ROTATED_HIGH_COND_ELLIPTIC__
#define __F03_SHIFTED_ROTATED_HIGH_COND_ELLIPTIC__
#include "Benchmark.h"
class F03ShiftedRotatedHighCondElliptic : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	double constant;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F03ShiftedRotatedHighCondElliptic(int dimension, double bias);
	F03ShiftedRotatedHighCondElliptic(int dimension, double bias, std::string file_data, std::string file_m);
	~F03ShiftedRotatedHighCondElliptic();
	double f(double* x);
};
#endif


#ifndef __F04_SHIFTED_SCHWEFEL_NOISE__
#define __F04_SHIFTED_SCHWEFEL_NOISE__
#include "Benchmark.h"
class F04ShiftedSchwefelNoise : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F04ShiftedSchwefelNoise(int dimension, double bias);
	F04ShiftedSchwefelNoise(int dimension, double bias, std::string file_data);
	~F04ShiftedSchwefelNoise();
	double f(double* x);
};
#endif


#ifndef __F05_SCHWEFEL_GLOBAL_OPT_BOUND__
#define __F05_SCHWEFEL_GLOBAL_OPT_BOUND__
#include "Benchmark.h"
class F05SchwefelGlobalOptBound : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	double** m_A;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_B;
	double* m_z;
public:
	F05SchwefelGlobalOptBound(int dimension, double bias);
	F05SchwefelGlobalOptBound(int dimension, double bias, std::string file_data);
	~F05SchwefelGlobalOptBound();
	double f(double* x);
};
#endif


#ifndef __F06_SHIFTED_ROSENBROCK__
#define __F06_SHIFTED_ROSENBROCK__
#include "Benchmark.h"
class F06ShiftedRosenbrock : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F06ShiftedRosenbrock(int dimension, double bias);
	F06ShiftedRosenbrock(int dimension, double bias, std::string file_data);
	~F06ShiftedRosenbrock();
	double f(double* x);
}; // F06ShiftedRosenbrock
#endif


#ifndef __F07_SHIFTED_ROTATED_GRIEWANK__
#define __F07_SHIFTED_ROTATED_GRIEWANK__
#include "Benchmark.h"
class F07ShiftedRotatedGriewank : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F07ShiftedRotatedGriewank(int dimension, double bias);
	F07ShiftedRotatedGriewank(int dimension, double bias, std::string file_data, std::string file_m);
	~F07ShiftedRotatedGriewank();
	double f(double* x);
}; // F07ShiftedRotatedGriewank
#endif


#ifndef __F08_SHIFTED_ROTATED_ACKLEY_GLOBAL_OPT_BOUND__
#define __F08_SHIFTED_ROTATED_ACKLEY_GLOBAL_OPT_BOUND__
#include "Benchmark.h"
class F08ShiftedRotatedAckleyGlobalOptBound : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F08ShiftedRotatedAckleyGlobalOptBound(int dimension, double bias);
	F08ShiftedRotatedAckleyGlobalOptBound(int dimension, double bias, std::string file_data, std::string file_m);
	~F08ShiftedRotatedAckleyGlobalOptBound();
	double f(double* x);
}; // F08ShiftedRotatedAckleyGlobalOptBound
#endif


#ifndef __F09_SHIFTED_RASTRIGIN__
#define __F09_SHIFTED_RASTRIGIN__
#include "Benchmark.h"
class F09ShiftedRastrigin : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F09ShiftedRastrigin(int dimension, double bias);
	F09ShiftedRastrigin(int dimension, double bias, std::string file_data);
	~F09ShiftedRastrigin();
	double f(double* x);
}; // F09ShiftedRastrigin
#endif


#ifndef __F10_SHIFTED_ROTATED_RASTRIGIN__
#define __F10_SHIFTED_ROTATED_RASTRIGIN__
#include "Benchmark.h"
class F10ShiftedRotatedRastrigin : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F10ShiftedRotatedRastrigin(int dimension, double bias);
	F10ShiftedRotatedRastrigin(int dimension, double bias, std::string file_data, std::string file_m);
	~F10ShiftedRotatedRastrigin();
	double f(double* x);
}; // F10ShiftedRotatedRastrigin
#endif


#ifndef __F11_SHIFTED_ROTATED_WEIERSTRASS__
#define __F11_SHIFTED_ROTATED_WEIERSTRASS__
#include "Benchmark.h"
class F11ShiftedRotatedWeierstrass : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	static const int Kmax;
	static const double a;
	static const double b;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F11ShiftedRotatedWeierstrass(int dimension, double bias);
	F11ShiftedRotatedWeierstrass(int dimension, double bias, std::string file_data, std::string file_m);
	~F11ShiftedRotatedWeierstrass();
	double f(double* x);
}; // F11ShiftedRotatedWeierstrass
#endif


#ifndef __F12_SCHWEFEL__
#define __F12_SCHWEFEL__
#include "Benchmark.h"
class F12Schwefel : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	double** m_a;
	double** m_b;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_A;
	double* m_B;
public:
	F12Schwefel(int dimension, double bias);
	F12Schwefel(int dimension, double bias, std::string file_data);
	~F12Schwefel();
	double f(double* x);
}; // F12Schwefel
#endif


#ifndef __F13_SHIFTED_EXPANDED_GRIEWANK_ROSENBROCK__
#define __F13_SHIFTED_EXPANDED_GRIEWANK_ROSENBROCK__
#include "Benchmark.h"
class F13ShiftedExpandedGriewankRosenbrock : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Shifted global optimum
	double* m_o;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
public:
	F13ShiftedExpandedGriewankRosenbrock(int dimension, double bias);
	F13ShiftedExpandedGriewankRosenbrock(int dimension, double bias, std::string file_data);
	~F13ShiftedExpandedGriewankRosenbrock();
	double f(double* x);
}; // F13ShiftedExpandedGriewankRosenbrock
#endif


#ifndef __F14_SHIFTED_ROTATED_EXPANDED_SCAFFER__
#define __F14_SHIFTED_ROTATED_EXPANDED_SCAFFER__
#include "Benchmark.h"
class F14ShiftedRotatedExpandedScaffer : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Shifted global optimum
	double* m_o;
	double** m_matrix;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_z;
	double* m_zM;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F14ShiftedRotatedExpandedScaffer(int dimension, double bias);
	F14ShiftedRotatedExpandedScaffer(int dimension, double bias, std::string file_data, std::string file_m);
	~F14ShiftedRotatedExpandedScaffer();
	double f(double* x);
}; // F14ShiftedRotatedExpandedScaffer
#endif


#ifndef __F15_HYBRID_COMPOSITION_1__
#define __F15_HYBRID_COMPOSITION_1__
#include "Benchmark.h"
class F15HybridComposition1 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
public:
	F15HybridComposition1(int dimension, double bias);
	F15HybridComposition1(int dimension, double bias, std::string file_data);
	~F15HybridComposition1();
	double f(double* x);
}; // F15HybridComposition1
#endif


#ifndef __F16_ROTATED_HYBRID_COMPOSITION_1__
#define __F16_ROTATED_HYBRID_COMPOSITION_1__
#include "Benchmark.h"
class F16RotatedHybridComposition1 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F16RotatedHybridComposition1(int dimension, double bias);
	F16RotatedHybridComposition1(int dimension, double bias, std::string file_data, std::string file_m);
	~F16RotatedHybridComposition1();
	double f(double* x);
}; // F16RotatedHybridComposition1
#endif


#ifndef __F17_ROTATED_HYBRID_COMPOSITION_1_NOISE__
#define __F17_ROTATED_HYBRID_COMPOSITION_1_NOISE__
#include "Benchmark.h"
class F17RotatedHybridComposition1Noise : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F17RotatedHybridComposition1Noise(int dimension, double bias);
	F17RotatedHybridComposition1Noise(int dimension, double bias, std::string file_data, std::string file_m);
	~F17RotatedHybridComposition1Noise();
	double f(double* x);
}; // F17RotatedHybridComposition1Noise
#endif


#ifndef __F18_ROTATED_HYBRID_COMPOSITION_2__
#define __F18_ROTATED_HYBRID_COMPOSITION_2__
#include "Benchmark.h"
class F18RotatedHybridComposition2 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F18RotatedHybridComposition2(int dimension, double bias);
	F18RotatedHybridComposition2(int dimension, double bias, std::string file_data, std::string file_m);
	~F18RotatedHybridComposition2();
	double f(double* x);
}; // F18RotatedHybridComposition2
#endif


#ifndef __F19_ROTATED_HYBRID_COMPOSITION_2_NARROW_BASIN_GLOBAL_OPT__
#define __F19_ROTATED_HYBRID_COMPOSITION_2_NARROW_BASIN_GLOBAL_OPT__
#include "Benchmark.h"
class F19RotatedHybridComposition2NarrowBasinGlobalOpt : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F19RotatedHybridComposition2NarrowBasinGlobalOpt(int dimension, double bias);
	F19RotatedHybridComposition2NarrowBasinGlobalOpt(int dimension, double bias, std::string file_data, std::string file_m);
	~F19RotatedHybridComposition2NarrowBasinGlobalOpt();
	double f(double* x);
}; // F19RotatedHybridComposition2NarrowBasinGlobalOpt
#endif


#ifndef __F20_ROTATED_HYBRID_COMPOSITION_2_GLOBAL_OPT_BOUND__
#define __F20_ROTATED_HYBRID_COMPOSITION_2_GLOBAL_OPT_BOUND__
#include "Benchmark.h"
class F20RotatedHybridComposition2GlobalOptBound : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F20RotatedHybridComposition2GlobalOptBound(int dimension, double bias);
	F20RotatedHybridComposition2GlobalOptBound(int dimension, double bias, std::string file_data, std::string file_m);
	~F20RotatedHybridComposition2GlobalOptBound();
	double f(double* x);
}; // F20RotatedHybridComposition2GlobalOptBound
#endif


#ifndef __F21_ROTATED_HYBRID_COMPOSITION_3__
#define __F21_ROTATED_HYBRID_COMPOSITION_3__
#include "Benchmark.h"
class F21RotatedHybridComposition3 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F21RotatedHybridComposition3(int dimension, double bias);
	F21RotatedHybridComposition3(int dimension, double bias, std::string file_data, std::string file_m);
	~F21RotatedHybridComposition3();
	double f(double* x);
}; // F21RotatedHybridComposition3
#endif


#ifndef __F22_ROTATED_HYBRID_COMPOSITION_3_HIGH_COND_NUM_MATRIX__
#define __F22_ROTATED_HYBRID_COMPOSITION_3_HIGH_COND_NUM_MATRIX__
#include "Benchmark.h"
class F22RotatedHybridComposition3HighCondNumMatrix : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F22RotatedHybridComposition3HighCondNumMatrix(int dimension, double bias);
	F22RotatedHybridComposition3HighCondNumMatrix(int dimension, double bias, std::string file_data, std::string file_m);
	~F22RotatedHybridComposition3HighCondNumMatrix();
	double f(double* x);
}; // F22RotatedHybridComposition3HighCondNumMatrix
#endif


#ifndef __F23_NON_CONTINUOUS_ROTATED_HYBRID_COMPOSITION_3__
#define __F23_NON_CONTINUOUS_ROTATED_HYBRID_COMPOSITION_3__
#include "Benchmark.h"
class F23NoncontinuousRotatedHybridComposition3 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F23NoncontinuousRotatedHybridComposition3(int dimension, double bias);
	F23NoncontinuousRotatedHybridComposition3(int dimension, double bias, std::string file_data, std::string file_m);
	~F23NoncontinuousRotatedHybridComposition3();
	double f(double* x);
}; // F23NoncontinuousRotatedHybridComposition3
#endif


#ifndef __F24_ROTATED_HYBRID_COMPOSITION_4__
#define __F24_ROTATED_HYBRID_COMPOSITION_4__
#include "Benchmark.h"
class F24RotatedHybridComposition4 : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F24RotatedHybridComposition4(int dimension, double bias);
	F24RotatedHybridComposition4(int dimension, double bias, std::string file_data, std::string file_m);
	~F24RotatedHybridComposition4();
	double f(double* x);
}; // F24RotatedHybridComposition4
#endif


#ifndef __F25_ROTATED_HYBRID_COMPOSITION_4_BOUND__
#define __F25_ROTATED_HYBRID_COMPOSITION_4_BOUND__
#include "Benchmark.h"
class F25RotatedHybridComposition4Bound : public TestFunc {
private:
	static const std::string FUNCTION_NAME;
	static const std::string DEFAULT_FILE_DATA;
	static const std::string DEFAULT_FILE_MX_PREFIX;
	static const std::string DEFAULT_FILE_MX_SUFFIX;
	// Number of functions
	static const int NUM_FUNC = 10;
	// Shifted global optimum
	double** m_o;
	double*** m_M;
	static const double m_sigma[NUM_FUNC];
	static const double m_lambda[NUM_FUNC];
	static const double m_func_biases[NUM_FUNC];
	double* m_testPoint;
	double* m_testPointM;
	double* m_fmax;
	// In order to avoid excessive memory allocation,
	// a fixed memory buffer is allocated for each function object.
	double* m_w;
	double** m_z;
	double** m_zM;
	class MyHCJob : public HCJob {
	public:
		MyHCJob(int numFunc);
		double basic_func(int func_no, double* x, int length);
	};
	MyHCJob* theJob;
	std::string getFileMxName(std::string prefix, int dimension, std::string suffix);
public:
	F25RotatedHybridComposition4Bound(int dimension, double bias);
	F25RotatedHybridComposition4Bound(int dimension, double bias, std::string file_data, std::string file_m);
	~F25RotatedHybridComposition4Bound();
	double f(double* x);
}; // F25RotatedHybridComposition4Bound
#endif