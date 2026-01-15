#include "PseudoRandom.h"

random_generator::random_generator() {
	srand(time(NULL));
	seed_ = ((double)rand() / (double)(RAND_MAX));
	randomize();
}
int random_generator::rand_int(int low, int high) {
	int int_number;
	if (low >= high) {
		int_number = low;
	}
	else {
		int_number = low + (int)(randomperc() * (high - low + 1));
		if (int_number > high) {
			int_number = high;
		}
	}
	return int_number;
}
double random_generator::rand_double(double low, double high) {
	return low + (high - low) * randomperc();
}
void random_generator::randomize() {
	int j;
	for (j = 0; j <= 54; j++) {
		old_rand_[j] = .0;
	}
	j_rand_ = 0;
	warmup_random(seed_);
}
void random_generator::warmup_random(double seed) {
	int j, i;
	double new_random, prev_random;
	old_rand_[54] = seed;
	new_random = 0.000000001;
	prev_random = seed;
	for (j = 1; j <= 54; j++) {
		i = (21 * j) % 54;
		old_rand_[i] = new_random;
		new_random = prev_random - new_random;
		if (new_random < 0.0) {
			new_random += 1.0;
		}
		prev_random = old_rand_[i];
	}
	advance_random();
	advance_random();
	advance_random();
	j_rand_ = 0;
	return;
}
void random_generator::advance_random() {
	double new_random;
	for (int j = 0; j < 24; j++) {
		new_random = old_rand_[j] - old_rand_[j + 31];
		if (new_random < 0.0) {
			new_random = new_random + 1.0;
		}
		old_rand_[j] = new_random;
	}
	for (int j = 24; j < 55; j++) {
		new_random = old_rand_[j] - old_rand_[j - 24];
		if (new_random < 0.0) {
			new_random = new_random + 1.0;
		}
		old_rand_[j] = new_random;
	}
}
double random_generator::randomperc() {
	j_rand_ += 1;
	if (j_rand_ >= 55) {
		j_rand_ = 1;
		advance_random();
	}
	return old_rand_[j_rand_];
}
random_generator* PseudoRandom::random_generator_ = NULL;


PseudoRandom::PseudoRandom() {
	if (PseudoRandom::random_generator_ == NULL) {
		PseudoRandom::random_generator_ = new random_generator();
	}
}
double PseudoRandom::rand_double() {
	if (PseudoRandom::random_generator_ == NULL) {
		PseudoRandom::random_generator_ = new random_generator();
	}
	return PseudoRandom::random_generator_->rand_double(0.0, 1.0);
}
int PseudoRandom::rand_int(int min_bound, int max_bound) {
	if (PseudoRandom::random_generator_ == NULL) {
		PseudoRandom::random_generator_ = new random_generator();
	}
	return PseudoRandom::random_generator_->rand_int(min_bound, max_bound);
}
double PseudoRandom::rand_double(double min_bound, double max_bound) {
	if (PseudoRandom::random_generator_ == NULL) {
		PseudoRandom::random_generator_ = new random_generator();
	}
	return PseudoRandom::random_generator_->rand_double(min_bound, max_bound);
}
/*
* Use the polar form of the Box-Muller transformation to obtain a pseudo random number from a Gaussian distribution
* @param mean
* @param standard_deviation
* @return A pseudo random number
*/
double PseudoRandom::rand_normal(double mean, double standard_deviation) {
	double x1, x2, w, y1;
	do {
		x1 = 2.0 * rand_double() - 1.0;
		x2 = 2.0 * rand_double() - 1.0;
		w = x1 * x1 + x2 * x2;
	} 
	while (w >= 1.0);
	w = sqrt((-2.0 * log(w)) / w);
	y1 = x1 * w;
	y1 = y1 * standard_deviation + mean;
	return y1;
}
/*
* Get a random point from an hypersphere (center = 0, radius = 1)
* @param dimension
* @return A pseudo random point
*/
double* PseudoRandom::rand_sphere(int dimension) {
	int D = dimension;
	double* x = new double[dimension];
	double length = 0;
	for (int i = 0; i < dimension; i++)
		x[i] = 0.0;
	// Step 1. Direction
	for (int i = 0; i < D; i++) {
		x[i] = rand_normal(0, 1);
		length += length + x[i] * x[i];
	}
	length = sqrt(length);
	// Step 2. Random radius
	double r = rand_double(0, 1);
	for (int i = 0; i < D; i++) {
		x[i] = r * x[i] / length;
	}
	return x;
}
double PseudoRandom::rand_cauchy_distribution() {
	/*cauchy_distribution<double>distribution(0.0, 1.0);
	minstd_rand generator(rand());
	return distribution(generator);*/
	std::cauchy_distribution<double>distribution(0.0, 1.0);
	std::default_random_engine generator(rand());
	return distribution(generator);
}

