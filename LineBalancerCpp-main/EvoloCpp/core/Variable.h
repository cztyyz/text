#ifndef __Variable__
#define __Variable__
#include <string>
#include <typeinfo>
#include <iostream>
class Variable {
public:
	virtual ~Variable() = 0;
	virtual Variable* __copy__() = 0;
	virtual double get_value() = 0;
	virtual void set_value(double value) = 0;
	virtual double get_lower_bound() = 0;
	virtual double get_upper_bound() = 0;
	void set_lower_bound(double lower_bound);
	void set_upper_bound(double upper_bound);
	std::string get_variable_type();
	virtual std::string to_string() = 0;
};
#endif


#ifndef __Real__
#define __Real__
#include "PseudoRandom.h"
#include <sstream>
class Real : public Variable {
private:
	double value_;
	double lower_bound_;
	double upper_bound_;
public:
	Real();
	Real(double lower_bound, double upper_bound);
	Real(Variable* variable);
	~Real();
	double get_value();
	void set_value(double value);
	Variable* __copy__();
	double get_lower_bound();
	double get_upper_bound();
	void set_lower_bound(double lower_bound);
	void set_upper_bound(double upper_bound);
	std::string to_string();
};
#endif


#ifndef __Int__
#define __Int__
#include "PseudoRandom.h"
#include <sstream>
class Int : public Variable {
private:
	double value_;
	double lower_bound_;
	double upper_bound_;
public:
	Int();
	Int(double lower_bound, double upper_bound);
	Int(Variable* variable);
	~Int();
	double get_value();
	void set_value(double value);
	Variable* __copy__();
	double get_lower_bound();
	double get_upper_bound();
	void set_lower_bound(double lower_bound);
	void set_upper_bound(double upper_bound);
	std::string to_string();
};
#endif


#ifndef __BinaryArray__
#define __BinaryArray__
#include <vector>
#include <bitset>
#include "PseudoRandom.h"
#include <stdlib.h>
class BinaryArray : public Variable {
protected:
	std::vector<bool>* bits_;
	int number_of_bits_;
public:
	BinaryArray();
	BinaryArray(int number_of_bits);
	BinaryArray(BinaryArray* variable);
	~BinaryArray();
	void decode();
	Variable* __copy__();
	int get_number_of_bits();
	bool get_ith(int bit);
	void set_ith(int bit, bool value);
	void flip(int bit);
	int hamming_distance(BinaryArray* other);	
	int cardinality();
	double get_value();
	void set_value(double value);
	double get_lower_bound();
	double get_upper_bound();
	std::string to_string();
};
#endif


#ifndef __RealArray__
#define __RealArray__
#include "PseudoRandom.h"
#include <sstream>
class RealArray : public Variable {
public:
	double* array_;
	double* lower_bound_;
	double* upper_bound_;
	int size_;
	RealArray();
	RealArray(int size, double* lower_bound, double* upper_bound);
	RealArray(RealArray* arrayReal);
	~RealArray();
	Variable* __copy__();
	int get_length();
	double get_value(int index);
	void set_value(int index, double value);
	double get_lower_bound(int index);
	double get_upper_bound(int index);
	std::string to_string();
	void set_value(double value);
	double get_value();
	double get_lower_bound();
	double get_upper_bound();
};
#endif


#ifndef __BinaryRealArray__
#define __BinaryRealArray__
#include "PseudoRandom.h"
#include <math.h>
#include <sstream>
class BinaryRealArray : public BinaryArray {
private:
	double value_;
	double lower_bound_;
	double upper_bound_;
public:
	static const int DEFAULT_PRECISION;
	BinaryRealArray();
	BinaryRealArray(int number_of_bits, double lower_bound, double upper_bound);
	BinaryRealArray(BinaryRealArray* variable);
	~BinaryRealArray();
	void decode();
	double get_value();
	void set_value(double value);
	Variable* __copy__();
	double get_lower_bound();
	double get_upper_bound();
	void set_lower_bound(double lower_bound);
	void set_upper_bound(double upper_bound);
	std::string to_string();
};
#endif