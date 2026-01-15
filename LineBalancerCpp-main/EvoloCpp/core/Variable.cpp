#include "Variable.h"

Variable::~Variable() {
}
void Variable::set_lower_bound(double lower_bound) {
	std::cout << "Class " << typeid(this).name() << " does not implement " << "method set_lower_bound" << std::endl;
}
void Variable::set_upper_bound(double upper_bound) {
	std::cout << "Class " << typeid(this).name() << " does not implement " << "method set_upper_bound" << std::endl;
}
std::string Variable::get_variable_type() {
	return typeid(this).name();
}


Real::Real() {
	value_ = 0.0;
}
Real::Real(double lower_bound, double upper_bound) {
	value_ = PseudoRandom::rand_double(lower_bound, upper_bound);
	lower_bound_ = lower_bound;
	upper_bound_ = upper_bound;
}
Real::Real(Variable* variable) {
	lower_bound_ = variable->get_lower_bound();
	upper_bound_ = variable->get_upper_bound();
	value_ = variable->get_value();
}
Real::~Real() {
}
double Real::get_value() {
	return value_;
}
void Real::set_value(double value) {
	value_ = value;
}
Variable* Real::__copy__() {
	return new Real(this);
}
double Real::get_lower_bound() {
	return lower_bound_;
}
double Real::get_upper_bound() {
	return upper_bound_;
}
void Real::set_lower_bound(double lower_bound) {
	lower_bound_ = lower_bound;
}
void Real::set_upper_bound(double upper_bound) {
	upper_bound_ = upper_bound;
}
std::string Real::to_string() {
	std::ostringstream stringStream;
	stringStream << value_;
	std::string aux = stringStream.str() + " ";
	return aux;
}


Int::Int() {
	value_ = 0.0;
}
Int::Int(double lower_bound, double upper_bound) {
	value_ = PseudoRandom::rand_int((int)lower_bound, (int)upper_bound);
	lower_bound_ = lower_bound;
	upper_bound_ = upper_bound;
}
Int::Int(Variable* variable) {
	lower_bound_ = variable->get_lower_bound();
	upper_bound_ = variable->get_upper_bound();
	value_ = variable->get_value();
}
Int::~Int() {
}
double Int::get_value() {
	return value_;
}
void Int::set_value(double value) {
	value_ = value;
}
Variable* Int::__copy__() {
	return new Int(this);
}
double Int::get_lower_bound() {
	return lower_bound_;
}
double Int::get_upper_bound() {
	return upper_bound_;
}
void Int::set_lower_bound(double lower_bound) {
	lower_bound_ = lower_bound;
}
void Int::set_upper_bound(double upper_bound) {
	upper_bound_ = upper_bound;
}
std::string Int::to_string() {
	std::ostringstream stringStream;
	stringStream << value_;
	std::string aux = stringStream.str() + " ";
	return aux;
}


BinaryArray::BinaryArray() {
	bits_ = NULL;
	number_of_bits_ = -1;
}
BinaryArray::BinaryArray(int number_of_bits) {
	number_of_bits_ = number_of_bits;
	bits_ = new std::vector<bool>(number_of_bits_, false);
	for (int i = 0; i < number_of_bits_; i++) {
		if (PseudoRandom::rand_double() < 0.5) {
			(*bits_)[i] = true;
		}
		else {
			(*bits_)[i] = false;
		}
	}
}
BinaryArray::BinaryArray(BinaryArray* variable) {
	number_of_bits_ = variable->get_number_of_bits();
	bits_ = new std::vector<bool>(number_of_bits_, false);
	for (int i = 0; i < number_of_bits_; i++) {
		(*bits_)[i] = (*variable->bits_)[i];
	}
}
BinaryArray::~BinaryArray() {
	delete bits_;
}
void BinaryArray::decode() {
}
Variable* BinaryArray::__copy__() {
	return new BinaryArray(this);
}
int BinaryArray::get_number_of_bits() {
	return number_of_bits_;
}
bool BinaryArray::get_ith(int bit) {
	return (*bits_)[bit];
}
void BinaryArray::flip(int bit) {
	(*bits_)[bit].flip();
}
void BinaryArray::set_ith(int bit, bool value) {
	(*bits_)[bit] = value;
}
int BinaryArray::hamming_distance(BinaryArray* other) {
	int distance = 0;
	int i = 0;
	while (i < bits_->size()) {
		if ((*bits_)[i] != (*other->bits_)[i]) {
			distance += 1;
		}
		i += 1;
	}
	return distance;
}
int BinaryArray::cardinality() {
	int counter = 0;
	std::vector<bool>::iterator it;
	for (it = bits_->begin(); it != bits_->end(); it++) {
		if (*it == true) {
			counter += 1;
		}
	}
	return counter;
}
double BinaryArray::get_value() {
	return 0.0;
}
void BinaryArray::set_value(double value) {
}
double BinaryArray::get_lower_bound() {
	exit(-1);
}
double BinaryArray::get_upper_bound() {
	exit(-1);
}
std::string BinaryArray::to_string() {
	std::vector<bool>::iterator it;
	std::string str = "";
	for (it = bits_->begin(); it != bits_->end(); it++) {
		if (*it == true)
			str += "1";
		else
			str += "0";
	}
	return str;
}


RealArray::RealArray() {
	size_ = 0;
	array_ = NULL;
}
RealArray::RealArray(int size, double* lower_bound, double* upper_bound) {
	size_ = size;
	lower_bound_ = lower_bound;
	upper_bound_ = upper_bound;
	array_ = new double[size_];
	for (int i = 0; i < size_; i++) {
		array_[i] = PseudoRandom::rand_double() * (upper_bound_[i] - lower_bound_[i]) + lower_bound_[i];
	}
}
RealArray::RealArray(RealArray* arrayReal) {
	size_ = arrayReal->size_;
	array_ = new double[size_];
	for (int i = 0; i < size_; i++) {
		array_[i] = arrayReal->array_[i];
	}
}
RealArray::~RealArray() {
	delete[] array_;
}
Variable* RealArray::__copy__() {
	return new RealArray(this);
}
int RealArray::get_length() {
	return size_;
}
double RealArray::get_value(int index) {
	if ((index >= 0) && (index < size_))
		return array_[index];
	else {
		std::cerr << "RealArray.get_value: index value (" << index << ") invalid" << std::endl;
		exit(-1);
	}
}
double RealArray::get_value() {
	std::cerr << "ERROR: RealArray::get_value() without index" << std::endl;
	exit(-1);
}
void RealArray::set_value(int index, double value) {
	if ((index >= 0) && (index < size_))
		array_[index] = value;
	else {
		std::cout << "RealArray.get_value: index value (" << index << ") invalid" << std::endl;
	}
}
void RealArray::set_value(double value) {
	std::cout << "ERROR: RealArray::set_value(value) without index" << std::endl;
}
double RealArray::get_lower_bound(int index) {
	if ((index >= 0) && (index < size_))
		return lower_bound_[index];
	else {
		std::cerr << "RealArray.get_value: index value (" << index << ") invalid" << std::endl;
		exit(-1);
	}
}
double RealArray::get_lower_bound() {
	std::cerr << "ERROR: RealArray::get_lower_bound() without index" << std::endl;
	exit(-1);
}
double RealArray::get_upper_bound(int index) {
	if ((index >= 0) && (index < size_))
		return upper_bound_[index];
	else {
		std::cerr << "RealArray.get_value: index value (" << index << ") invalid" << std::endl;
		exit(-1);
	}
}
double RealArray::get_upper_bound() {
	std::cerr << "ERROR: RealArray::get_upper_bound() without index" << std::endl;
	exit(-1);
}
std::string RealArray::to_string() {
	std::ostringstream ss;
	for (int i = 0; i < (size_ - 1); i++) {
		ss << array_[i] << " ";
	}
	ss << array_[size_ - 1];
	return ss.str();
}


const int BinaryRealArray::DEFAULT_PRECISION = 30;
BinaryRealArray::BinaryRealArray() : BinaryArray() {
}
BinaryRealArray::BinaryRealArray(int number_of_bits, double lower_bound, double upper_bound) : BinaryArray(number_of_bits) {
	lower_bound_ = lower_bound;
	upper_bound_ = upper_bound;
	this->decode();
}
BinaryRealArray::BinaryRealArray(BinaryRealArray* variable) : BinaryArray(variable) {
	lower_bound_ = variable->lower_bound_;
	upper_bound_ = variable->upper_bound_;
	value_ = variable->value_;
}
BinaryRealArray::~BinaryRealArray() {
}
/*
* Decodes the real value encoded in the binary std::string represented
* by the <code>BinaryRealArray</code> object. The decoded value is stores in the
* <code>value_</code> field and can be accessed by the method
* <code>get_value</code>.
*/
void BinaryRealArray::decode() {
	double value = 0.0;
	for (int i = 0; i < number_of_bits_; i++) {
		if ((*bits_)[i] == true) {
			value += pow(2.0, i);
		}
	}
	value_ = value * (upper_bound_ - lower_bound_) / (pow(2.0, number_of_bits_) - 1.0);
	value_ += lower_bound_;
}
double BinaryRealArray::get_value() {
	return value_;
}
void BinaryRealArray::set_value(double value) {
	value_ = value;
}
Variable* BinaryRealArray::__copy__() {
	return new BinaryRealArray(this);
}
double BinaryRealArray::get_lower_bound() {
	return lower_bound_;
}
double BinaryRealArray::get_upper_bound() {
	return upper_bound_;
}
void BinaryRealArray::set_lower_bound(double lower_bound) {
	lower_bound_ = lower_bound;
}
void BinaryRealArray::set_upper_bound(double upper_bound) {
	upper_bound_ = upper_bound;
}
std::string BinaryRealArray::to_string() {
	std::ostringstream ss;
	ss << value_;
	return ss.str();
}
