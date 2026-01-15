#include "CMAES.h"

void CMAESUtil::tred2(int n, double** V, double* d, double* e) {
	// This is derived from the Algol procedures tred2 by Bowdler, Martin, Reinsch, and Wilkinson, 
	// Handbook for Auto. Comp., Vol.ii-Linear Algebra, and the corresponding Fortran subroutine in EISPACK.
	for (int j = 0; j < n; j++) {
		d[j] = V[n - 1][j];
	}
	// Householder reduction to tridiagonal form.
	for (int i = n - 1; i > 0; i--) {
		double scale = 0.0;
		double h = 0.0;
		for (int k = 0; k < i; k++) {
			scale = scale + fabs(d[k]);
		}
		if (scale == 0.0) {
			e[i] = d[i - 1];
			for (int j = 0; j < i; j++) {
				d[j] = V[i - 1][j];
				V[i][j] = 0.0;
				V[j][i] = 0.0;
			}
		}
		else {
			for (int k = 0; k < i; k++) {
				d[k] /= scale;
				h += d[k] * d[k];
			}
			double f = d[i - 1];
			double g = sqrt(h);
			if (f > 0) {
				g = -g;
			}
			e[i] = scale * g;
			h = h - f * g;
			d[i - 1] = f - g;
			for (int j = 0; j < i; j++) {
				e[j] = 0.0;
			}
			for (int j = 0; j < i; j++) {
				f = d[j];
				V[j][i] = f;
				g = e[j] + V[j][j] * f;
				for (int k = j + 1; k <= i - 1; k++) {
					g += V[k][j] * d[k];
					e[k] += V[k][j] * f;
				}
				e[j] = g;
			}
			f = 0.0;
			for (int j = 0; j < i; j++) {
				e[j] /= h;
				f += e[j] * d[j];
			}
			double hh = f / (h + h);
			for (int j = 0; j < i; j++) {
				e[j] -= hh * d[j];
			}
			for (int j = 0; j < i; j++) {
				f = d[j];
				g = e[j];
				for (int k = j; k <= i - 1; k++) {
					V[k][j] -= (f * e[k] + g * d[k]);
				}
				d[j] = V[i - 1][j];
				V[i][j] = 0.0;
			}
		}
		d[i] = h;
	}
	for (int i = 0; i < n - 1; i++) {
		V[n - 1][i] = V[i][i];
		V[i][i] = 1.0;
		double h = d[i + 1];
		if (h != 0.0) {
			for (int k = 0; k <= i; k++) {
				d[k] = V[k][i + 1] / h;
			}
			for (int j = 0; j <= i; j++) {
				double g = 0.0;
				for (int k = 0; k <= i; k++) {
					g += V[k][i + 1] * V[k][j];
				}
				for (int k = 0; k <= i; k++) {
					V[k][j] -= g * d[k];
				}
			}
		}
		for (int k = 0; k <= i; k++) {
			V[k][i + 1] = 0.0;
		}
	}
	for (int j = 0; j < n; j++) {
		d[j] = V[n - 1][j];
		V[n - 1][j] = 0.0;
	}
	V[n - 1][n - 1] = 1.0;
	e[0] = 0.0;
}
void CMAESUtil::tql2(int n, double* d, double* e, double** V) {
	// This is derived from the Algol procedures tql2, by Bowdler, Martin, Reinsch, and Wilkinson, 
	// Handbook for Auto. Comp., Vol.ii-Linear Algebra, and the corresponding Fortran subroutine in EISPACK.
	for (int i = 1; i < n; i++) {
		e[i - 1] = e[i];
	}
	e[n - 1] = 0.0;
	double f = 0.0;
	double tst1 = 0.0;
	double eps = pow(2.0, -52.0);
	for (int l = 0; l < n; l++) {
		tst1 = fmax(tst1, fabs(d[l]) + fabs(e[l]));
		int m = l;
		while (m < n) {
			if (fabs(e[m]) <= eps * tst1) {
				break;
			}
			m += 1;
		}
		// If m == l, d[l] is an eigenvalue,
		// otherwise, iterate.
		if (m > l) {
			int iter = 0;
			do {
				iter = iter + 1;
				double g = d[l];
				double p = (d[l + 1] - g) / (2.0 * e[l]);
				double r = hypot(p, 1.0);
				if (p < 0) {
					r = -r;
				}
				d[l] = e[l] / (p + r);
				d[l + 1] = e[l] * (p + r);
				double dl1 = d[l + 1];
				double h = g - d[l];
				for (int i = l + 2; i < n; i++) {
					d[i] -= h;
				}
				f = f + h;
				p = d[m];
				double c = 1.0;
				double c2 = c;
				double c3 = c;
				double el1 = e[l + 1];
				double s = 0.0;
				double s2 = 0.0;
				for (int i = m - 1; i >= l; i--) {
					c3 = c2;
					c2 = c;
					s2 = s;
					g = c * e[i];
					h = c * p;
					r = hypot(p, e[i]);
					e[i + 1] = s * r;
					s = e[i] / r;
					c = p / r;
					p = c * d[i] - s * g;
					d[i + 1] = h + s * (c * g + s * d[i]);
					for (int k = 0; k < n; k++) {
						h = V[k][i + 1];
						V[k][i + 1] = s * V[k][i] + c * h;
						V[k][i] = c * V[k][i] - s * h;
					}
				}
				p = -s * s2 * c3 * el1 * e[l] / dl1;
				e[l] = s * p;
				d[l] = c * p;
			} while (fabs(e[l]) > eps * tst1);
		}
		d[l] = d[l] + f;
		e[l] = 0.0;
	}
	for (int i = 0; i < n - 1; i++) {
		int k = i;
		double p = d[i];
		for (int j = i + 1; j < n; j++) {
			if (d[j] < p) {
				k = j;
				p = d[j];
			}
		}
		if (k != i) {
			d[k] = d[i];
			d[i] = p;
			for (int j = 0; j < n; j++) {
				p = V[j][i];
				V[j][i] = V[j][k];
				V[j][k] = p;
			}
		}
	}
}
int CMAESUtil::check_eigen_system(int N, double** C, double* diag, double** Q) {
	int i, j, k, res = 0;
	double cc, dd;
	std::string s;
	for (i = 0; i < N; ++i)
		for (j = 0; j < N; ++j) {
			for (cc = 0., dd = 0., k = 0; k < N; ++k) {
				cc += diag[k] * Q[i][k] * Q[j][k];
				dd += Q[i][k] * Q[j][k];
			}
			if (fabs(cc - C[i > j ? i : j][i > j ? j : i]) / sqrt(C[i][i] * C[j][j]) > 1e-10
				&& fabs(cc - C[i > j ? i : j][i > j ? j : i]) > 1e-9) {
				std::ostringstream stringStream;
				stringStream << " " << i << " " << j << " " << cc << " " << C[i > j ? i : j][i > j ? j : i] << " " << (cc - C[i > j ? i : j][i > j ? j : i]);
				s = stringStream.str();
				std::cerr << "CMAESUtil::check_eigen_system(): WARNING - imprecise result detected " << s << std::endl;
				++res;
			}
			if (fabs(dd - (i == j ? 1 : 0)) > 1e-10) {
				std::ostringstream stringStream;
				stringStream << i << " " << j << " " << dd << std::endl;
				s = stringStream.str();
				std::cerr << "CMAESUtil::check_eigen_system(): WARNING - imprecise result detected (Q not orthog.) " << s << std::endl;
				++res;
			}
		}
	return res;
}
double CMAESUtil::hypot(double a, double b) {
	double r = 0;
	if (fabs(a) > fabs(b)) {
		r = b / a;
		r = fabs(a) * sqrt(1 + r * r);
	}
	else if (b != 0) {
		r = a / b;
		r = fabs(b) * sqrt(1 + r * r);
	}
	return r;
}
void CMAESUtil::min_fast_sort(double* x, int* idx, int size) {
	for (int i = 0; i < size; i++) {
		for (int j = i + 1; j < size; j++) {
			if (x[i] > x[j]) {
				double temp = x[i];
				int tempIdx = idx[i];
				x[i] = x[j];
				x[j] = temp;
				idx[i] = idx[j];
				idx[j] = tempIdx;
			}
			else if (x[i] == x[j]) {
				if (idx[i] > idx[j]) {
					double temp = x[i];
					int tempIdx = idx[i];
					x[i] = x[j];
					x[j] = temp;
					idx[i] = idx[j];
					idx[j] = tempIdx;
				}
			}
		}
	}
}


CMAES::CMAES(Problem* problem, int population_size, TerminationCriterion* termination_criterion) : SwarmRoot(problem, population_size) {
	algorithm_name_ = "CMAES";
	termination_criterion_ = termination_criterion;
}
CMAES::~CMAES() {
	int number_of_variables_ = problem_->number_of_variables_;
	int lambda = population_size_;
	delete[] xmean;
	delete[] weights;
	delete[] diag_d;
	delete[] pc;
	delete[] ps;
	for (int i = 0; i < number_of_variables_; i++) {
		delete[] B[i];
		delete[] C[i];
		delete[] invsqrtC[i];
	}
	delete[] B;
	delete[] C;
	delete[] invsqrtC;
	delete[] xold;
	for (int i = 0; i < lambda; i++) {
		delete[] arx[i];
	}
	delete[] arx;
}
Solution* CMAES::create_solution(double* x) {
	Solution* solution = problem_->create_solution();
	for (int i = 0; i < problem_->number_of_variables_; i++) {
		solution->variables_[i]->set_value(x[i]);
	}
	return solution;
}
std::vector<Solution*>CMAES::create_initial_solutions(double** popx) {
	std::vector<Solution*>offsprings;
	for (int i = 0; i < population_size_; i++) {
		Solution* solution = problem_->create_solution();
		for (int j = 0; j < problem_->number_of_variables_; j++) {
			solution->variables_[j]->set_value(popx[i][j]);
		}
		offsprings.push_back(solution);
	}
	return offsprings;
}
void CMAES::initialization() {
	int number_of_variables_ = problem_->number_of_variables_;
	std::default_random_engine generator;
	xmean = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		double stddev = (problem_->upper_bound_[i] - problem_->lower_bound_[i]) / 2;
		double mean = problem_->lower_bound_[i] + stddev;
		std::normal_distribution<double>distribution(mean, stddev / 2);
		xmean[i] = distribution(generator);
	}
	sigma = 0.3;
	int lambda = population_size_;
	mu = (int)floor(lambda / 2);
	weights = new double[mu];
	double sum = 0;
	for (int i = 0; i < mu; i++) {
		weights[i] = (log(mu + 1 / 2) - log(i + 1));
		sum += weights[i];
	}
	for (int i = 0; i < mu; i++) {
		weights[i] = weights[i] / sum;
	}
	double sum1 = 0;
	double sum2 = 0;
	for (int i = 0; i < mu; i++) {
		sum1 += weights[i];
		sum2 += weights[i] * weights[i];
	}
	mueff = sum1 * sum1 / sum2;
	cc = (4 + mueff / number_of_variables_) / (number_of_variables_ + 4 + 2 * mueff / number_of_variables_);
	cs = (mueff + 2) / (number_of_variables_ + mueff + 5);
	c1 = 2 / ((number_of_variables_ + 1.3) * (number_of_variables_ + 1.3) + mueff);
	cmu = fmin(1 - c1, 2 * (mueff - 2 + 1 / mueff) / ((number_of_variables_ + 2) * (number_of_variables_ + 2) + mueff));
	damps = 1 + 2 * fmax(0, sqrt((mueff - 1) / (number_of_variables_ + 1)) - 1) + cs;
	diag_d = new double[number_of_variables_];
	pc = new double[number_of_variables_];
	ps = new double[number_of_variables_];
	B = new double* [number_of_variables_];
	C = new double* [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		B[i] = new double[number_of_variables_];
		C[i] = new double[number_of_variables_];
	}
	invsqrtC = new double* [number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		invsqrtC[i] = new double[number_of_variables_];
		pc[i] = 0;
		ps[i] = 0;
		diag_d[i] = 1;
		for (int j = 0; j < number_of_variables_; j++) {
			B[i][j] = 0;
			invsqrtC[i][j] = 0;
		}
		for (int j = 0; j < i; j++) {
			C[i][j] = 0;
		}
		B[i][i] = 1;
		C[i][i] = diag_d[i] * diag_d[i];
		invsqrtC[i][i] = 1;
	}
	eigeneval = 0;
	chiN = sqrt(number_of_variables_) * (1 - 1 / (4 * number_of_variables_) + 1 / (21 * number_of_variables_ * number_of_variables_));
	xold = new double[number_of_variables_];
	arx = new double* [lambda];
	for (int i = 0; i < lambda; i++) {
		arx[i] = new double[number_of_variables_];
	}
	solutions_ = reproduction();
	for (int i = 0; i < population_size_; i++) {
		evaluate_solution(solutions_[i]);
	}
}
std::vector<Solution*>CMAES::reproduction() {
	std::default_random_engine generator;
	std::normal_distribution<double>distribution(0.0, 1.0);
	int number_of_variables_ = problem_->number_of_variables_;
	double* artmp = new double[number_of_variables_];
	double sum;
	for (int idx = 0; idx < population_size_; idx++) {
		for (int i = 0; i < number_of_variables_; i++) {
			artmp[i] = diag_d[i] * distribution(generator);
		}
		for (int i = 0; i < number_of_variables_; i++) {
			sum = 0.0;
			for (int j = 0; j < number_of_variables_; j++) {
				sum += B[i][j] * artmp[j];
			}
			arx[idx][i] = xmean[i] + sigma * sum;
		}
	}
	delete[] artmp;
	return create_initial_solutions(arx);
}
void CMAES::update_distribution() {
	int number_of_variables_ = problem_->number_of_variables_;
	int lambda = population_size_;
	double* arfitness = new double[lambda];
	int* arindex = new int[lambda];
	// Sort by fitness and compute weighted mean into xmean minimization
	for (int i = 0; i < lambda; i++) {
		arfitness[i] = solutions_[i]->objectives_[0];
		arindex[i] = i;
	}
	CMAESUtil::min_fast_sort(arfitness, arindex, lambda);
	// calculate xmean and BDz~number_of_variables_(0,C)
	for (int i = 0; i < number_of_variables_; i++) {
		xold[i] = xmean[i];
		xmean[i] = 0.;
		for (int idx = 0; idx < mu; idx++) {
			xmean[i] += weights[idx] * arx[arindex[idx]][i];
		}
		// BDz[i] = sqrt(sp->getMueff())* (xmean[i] - xold[i]) / sigma;
	}
	/*
	Cumulation: Update evolution paths
	*/
	double* artmp = new double[number_of_variables_];
	for (int i = 0; i < number_of_variables_; i++) {
		artmp[i] = 0;
		// double value = (xmean[i] - xold[i]) / sigma;
		for (int j = 0; j < number_of_variables_; j++) {
			// artmp[i] += invsqrtC[i][j]* value;
			artmp[i] += invsqrtC[i][j] * (xmean[j] - xold[j]) / sigma;
		}
	}
	// cumulation for sigma (ps)
	for (int i = 0; i < number_of_variables_; i++) {
		ps[i] = (1. - cs) * ps[i]
			+ sqrt(cs * (2. - cs) * mueff)
			* artmp[i];
	}
	// calculate norm(ps)^2
	double psxps = 0.0;
	for (int i = 0; i < number_of_variables_; i++) {
		psxps += ps[i] * ps[i];
	}
	// cumulation for covariance matrix (pc)
	int hsig = 0;
	if ((sqrt(psxps) / sqrt(1. - pow(1. - cs, 2. * evaluations_ / lambda)) / chiN)
		< (1.4 + 2. / (number_of_variables_ + 1.))) {
		hsig = 1;
	}
	for (int i = 0; i < number_of_variables_; i++) {
		pc[i] = (1. - cc) * pc[i]
			+ hsig * sqrt(cc * (2. - cc) * mueff) * (xmean[i] - xold[i]) / sigma;
	}
	/*
	Adapt covariance matrix C
	*/
	for (int i = 0; i < number_of_variables_; i++) {
		for (int j = 0; j <= i; j++) {
			C[i][j] = (1 - c1 - cmu) * C[i][j] + c1 * (pc[i] * pc[j] + (1 - hsig) * cc * (2. - cc) * C[i][j]);
			for (int k = 0; k < mu; k++) {
				C[i][j] += cmu * weights[k] * (arx[arindex[k]][i] - xold[i]) * (arx[arindex[k]][j] - xold[j]) / sigma
					/ sigma;
			}
		}
	}
	sigma *= exp((cs / damps) * (sqrt(psxps) / chiN - 1));
	if (evaluations_ - eigeneval > lambda / (c1 + cmu) / number_of_variables_ / 10) {
		eigeneval = evaluations_;
		for (int i = 0; i < number_of_variables_; i++) {
			for (int j = 0; j <= i; j++) {
				B[i][j] = B[j][i] = C[i][j];
			}
		}
		double* offdiag = new double[number_of_variables_];
		CMAESUtil::tred2(number_of_variables_, B, diag_d, offdiag);
		CMAESUtil::tql2(number_of_variables_, diag_d, offdiag, B);
		if (CMAESUtil::check_eigen_system(number_of_variables_, C, diag_d, B) > 0) {
			evaluations_ = max_iterations_;
		}
		for (int i = 0; i < number_of_variables_; i++) {
			if (diag_d[i] < 0) {
				std::cerr << "CMAES::update_distribution(): WARNING - an eigenvalue has become negative." << std::endl;
				evaluations_ = max_iterations_;
			}
			diag_d[i] = sqrt(diag_d[i]);
		}
		// diag_d is a vector of standard deviations now
		// invsqrtC = B* diag(D.^-1)* B';
		double** artmp2 = new double* [number_of_variables_];
		for (int i = 0; i < number_of_variables_; i++) {
			artmp2[i] = new double[number_of_variables_];
			// double value = (xmean[i] - xold[i]) / sigma;
			for (int j = 0; j < number_of_variables_; j++) {
				artmp2[i][j] = B[i][j] * (1 / diag_d[j]);
			}
		}
		for (int i = 0; i < number_of_variables_; i++) {
			// double value = (xmean[i] - xold[i]) / sigma;
			for (int j = 0; j < number_of_variables_; j++) {
				invsqrtC[i][j] = 0.0;
				for (int k = 0; k < number_of_variables_; k++) {
					invsqrtC[i][j] += artmp2[i][k] * B[j][k];
				}
			}
		}
		for (int i = 0; i < number_of_variables_; i++) {
			delete[] artmp2[i];
		}
		delete[] offdiag;
		delete[] artmp2;
	}
	delete[] arfitness;
	delete[] arindex;
	delete[] artmp;
}
void CMAES::evolve() {
	update_distribution();
	std::vector<Solution*>offsprings = reproduction();
	evaluate(offsprings);
	PointerOperator::clear(solutions_);
	solutions_.clear();
	for (int j = 0; j < offsprings.size(); j++) {
		solutions_.push_back(offsprings[j]->__copy__());
	}
	PointerOperator::clear(offsprings);
	offsprings.clear();
}
