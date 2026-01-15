#include "StochasticALBPI_Model.h"
#include <ilcplex/ilocplex.h>
#include <ilcp/cp.h>
typedef IloArray<IloNumVarArray> IloNumVarArray2;
typedef IloArray<IloNumVarArray2> IloNumVarArray3;
typedef IloArray<IloExprArray> IloExprArray2;
ILOSTLBEGIN

StochasticALBPIMPModelLinearApproach::StochasticALBPIMPModelLinearApproach(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticALBPIMPModelLinearApproach::solve_problem() {
	IloEnv env;
	try {
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (IloInt m = 0; m < max_n_stations; m++) {
				availExpr += x[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					IloExpr availExpr2(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += m * x[i][m];
						availExpr2 += m * x[j][m];
					}
					model.add(availExpr <= availExpr2);
					availExpr.end();
					availExpr2.end();
				}
			}
		}
		for (IloInt m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] <= y[m]);
			}
		}
		for (IloInt m = 0; m < max_n_stations - 1; m++) {
			model.add(y[m] >= y[m + 1]);
		}
		IloExpr availExpr(env);
		for (IloInt m = 0; m < max_n_stations; m++) {
			availExpr += y[m];
		}
		model.add(availExpr == n_stations);
		availExpr.end();

		model.add(IloMinimize(env, n_stations));
		IloCplex cplex(model);
		cplex.setParam(IloCplex::TiLim, max_seconds_);//set computation time
		cplex.setParam(IloCplex::Threads, 4); // set number of threads utilized
		cplex.setWarning(env.getNullStream()); //do not output warning
		cplex.setOut(env.getNullStream());//do not output daily record
		//cplex.setParam(IloCplex::PreInd, false);
		cplex.setParam(IloCplex::MIPEmphasis, 0);//0: equilibrium optimality and feasibility; 1: emphasize feasibility; 2: emphasize optimality;
		if (!cplex.solve()) {
			if ((cplex.getStatus() == IloAlgorithm::Infeasible) || (cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded)) {
				std::cout << std::endl << "No solution" << std::endl;
			}
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cplex.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cplex.getBestObjValue() << std::endl; 
		//env.out() << "Solution gap = " << cplex.getMIPRelativeGap() << std::endl; 
		//env.out() << "Solution status = " << cplex.getStatus() << std::endl;

		if (cplex.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cplex.getObjValue();
		g_best_->objectives_[1] = cplex.getBestObjValue();
		g_best_->objectives_[2] = cplex.getMIPRelativeGap();
		g_best_->objectives_[3] = optimality_verified_;
		all_vars_number = int(cplex.getNbinVars() + cplex.getNintVars());
		bin_vars_number = int(cplex.getNbinVars());
		rows_number = int(cplex.getNrows());
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticALBPIMPModelLinearApproach::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	std::cout << "Total execution time: " << total_computing_time_ << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}


StochasticALBPIMPModelPureLinearTransformation::StochasticALBPIMPModelPureLinearTransformation(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticALBPIMPModelPureLinearTransformation::solve_problem() {
	IloEnv env;
	try {
		IloInt i, j, m;
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);
		IloNumVarArray2 p(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			p[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray3 u(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			u[i] = IloNumVarArray2(env, n_tasks);
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				u[i][j] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
			}
		}
		//create the model
		IloModel model(env);
		for (i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (m = 0; m < max_n_stations; m++) {
				availExpr += x[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					IloExpr availExpr2(env);
					for (m = 0; m < max_n_stations; m++) {
						availExpr += m * x[i][m];
						availExpr2 += m * x[j][m];
					}
					model.add(availExpr <= availExpr2);
					availExpr.end();
					availExpr2.end();
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] <= y[m]);
			}
		}
		for (m = 0; m < max_n_stations - 1; m++) {
			model.add(y[m] >= y[m + 1]);
		}
		IloExpr availExpr(env);
		for (m = 0; m < max_n_stations; m++) {
			availExpr += y[m];
		}
		model.add(availExpr == n_stations);
		availExpr.end();

		
		for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			availExpr += ct * ct;
			for (i = 0; i < n_tasks; i++) {
				availExpr -= 2 * ct * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr += t[i] * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					availExpr += 2 * t[i] * t[j] * u[i][j][m];
				}
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr -= z_alpha * z_alpha * variance[i] * p[i][m];
			}
			model.add(availExpr >= 0);
			availExpr.end();
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - u[i][j][m] <= 1);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - 2 * u[i][j][m] >= 0);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks; i++) {
				model.add(x[i][m] - p[i][m] == 0);
			}
		}

		model.add(IloMinimize(env, n_stations));
		IloCplex cplex(model);
		cplex.setParam(IloCplex::TiLim, max_seconds_);//set computation time
		cplex.setParam(IloCplex::Threads, 4); // set number of threads utilized
		cplex.setWarning(env.getNullStream()); //do not output warning
		cplex.setOut(env.getNullStream());//do not output daily record
		//cplex.setParam(IloCplex::PreInd, false);
		cplex.setParam(IloCplex::MIPEmphasis, 0);//0: equilibrium optimality and feasibility; 1: emphasize feasibility; 2: emphasize optimality;
		if (!cplex.solve()) {
			if ((cplex.getStatus() == IloAlgorithm::Infeasible) || (cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded)) {
				std::cout << std::endl << "No solution" << std::endl;
			}
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cplex.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cplex.getBestObjValue() << std::endl;
		//env.out() << "Solution gap = " << cplex.getMIPRelativeGap() << std::endl; 
		//env.out() << "Solution status = " << cplex.getStatus() << std::endl;

		if (cplex.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cplex.getObjValue();
		g_best_->objectives_[1] = cplex.getBestObjValue();
		g_best_->objectives_[2] = cplex.getMIPRelativeGap();
		g_best_->objectives_[3] = optimality_verified_;
		all_vars_number = int(cplex.getNbinVars() + cplex.getNintVars());
		bin_vars_number = int(cplex.getNbinVars());
		rows_number = int(cplex.getNrows());
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticALBPIMPModelPureLinearTransformation::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	std::cout << "Total execution time: " << total_computing_time_ << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}


StochasticUALBPIMPModelLinearApproach::StochasticUALBPIMPModelLinearApproach(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticUALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticUALBPIMPModelLinearApproach::solve_problem() {
	IloEnv env;
	try {
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, 2 * max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (IloInt m = 0; m < 2 * max_n_stations; m++) {
				availExpr += x[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					IloExpr availExpr2(env);
					for (IloInt m = 0; m < 2 * max_n_stations; m++) {
						availExpr += m * x[i][m];
						availExpr2 += m * x[j][m];
					}
					model.add(availExpr <= availExpr2);
					availExpr.end();
					availExpr2.end();
				}
			}
		}
		for (IloInt m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * (t[i] + z_alpha * sqrt(variance[i])) + x[i][2 * max_n_stations - 1 - m] * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] + x[i][2 * max_n_stations - 1 - m] <= y[m]);
			}
		}
		for (IloInt m = 0; m < max_n_stations - 1; m++) {
			model.add(y[m] >= y[m + 1]);
		}
		IloExpr availExpr(env);
		for (IloInt m = 0; m < max_n_stations; m++) {
			availExpr += y[m];
		}
		model.add(availExpr == n_stations);
		availExpr.end();

		model.add(IloMinimize(env, n_stations));
		IloCplex cplex(model);
		cplex.setParam(IloCplex::TiLim, max_seconds_);//set computation time
		cplex.setParam(IloCplex::Threads, 4); // set number of threads utilized
		cplex.setWarning(env.getNullStream()); //do not output warning
		cplex.setOut(env.getNullStream());//do not output daily record
		//cplex.setParam(IloCplex::PreInd, false);
		cplex.setParam(IloCplex::MIPEmphasis, 0);//0: equilibrium optimality and feasibility; 1: emphasize feasibility; 2: emphasize optimality;
		if (!cplex.solve()) {
			if ((cplex.getStatus() == IloAlgorithm::Infeasible) || (cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded)) {
				std::cout << std::endl << "No solution" << std::endl;
			}
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cplex.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cplex.getBestObjValue() << std::endl; 
		//env.out() << "Solution gap = " << cplex.getMIPRelativeGap() << std::endl; 
		//env.out() << "Solution status = " << cplex.getStatus() << std::endl;

		if (cplex.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cplex.getObjValue();
		g_best_->objectives_[1] = cplex.getBestObjValue();
		g_best_->objectives_[2] = cplex.getMIPRelativeGap();
		g_best_->objectives_[3] = optimality_verified_;
		all_vars_number = int(cplex.getNbinVars() + cplex.getNintVars());
		bin_vars_number = int(cplex.getNbinVars());
		rows_number = int(cplex.getNrows());
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticUALBPIMPModelLinearApproach::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}


StochasticUALBPIMPModelPureLinearTransformation::StochasticUALBPIMPModelPureLinearTransformation(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticUALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticUALBPIMPModelPureLinearTransformation::solve_problem() {
	IloEnv env;
	try {
		IloInt i, j, m;
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, 2 * max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);
		IloNumVarArray2 p(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			p[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray3 u(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			u[i] = IloNumVarArray2(env, n_tasks);
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				u[i][j] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
			}
		}
		//create the model
		IloModel model(env);
		for (i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (m = 0; m < 2 * max_n_stations; m++) {
				availExpr += x[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					IloExpr availExpr2(env);
					for (m = 0; m < 2 * max_n_stations; m++) {
						availExpr += m * x[i][m];
						availExpr2 += m * x[j][m];
					}
					model.add(availExpr <= availExpr2);
					availExpr.end();
					availExpr2.end();
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * (t[i] + z_alpha * sqrt(variance[i])) + x[i][2 * max_n_stations - 1 - m] * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] + x[i][2 * max_n_stations - 1 - m] <= y[m]);
			}
		}
		for (m = 0; m < max_n_stations - 1; m++) {
			model.add(y[m] >= y[m + 1]);
		}
		IloExpr availExpr(env);
		for (m = 0; m < max_n_stations; m++) {
			availExpr += y[m];
		}
		model.add(availExpr == n_stations);
		availExpr.end();

		/*for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			availExpr += ct * ct;
			for (i = 0; i < n_tasks; i++) {
				availExpr -= 2 * ct * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr += t[i] * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					availExpr += 2 * t[i] * t[j] * u[i][j][m];
				}
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr -= z_alpha * z_alpha * variance[i] * p[i][m];
			}
			model.add(availExpr >= 0);
			availExpr.end();
		}*/
		for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			availExpr += ct * ct;
			for (i = 0; i < n_tasks; i++) {
				availExpr -= 2 * ct * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr += t[i] * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					availExpr += 2 * t[i] * t[j] * u[i][j][m];
				}
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr -= z_alpha * z_alpha * variance[i] * p[i][m];
			}
			model.add(availExpr >= 0);
			availExpr.end();
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - u[i][j][m] <= 1);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - 2 * u[i][j][m] >= 0);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks; i++) {
				model.add(x[i][m] + x[i][2 * max_n_stations - 1 - m] - p[i][m] == 0);
			}
		}

		model.add(IloMinimize(env, n_stations));
		IloCplex cplex(model);
		cplex.setParam(IloCplex::TiLim, max_seconds_);//set computation time
		cplex.setParam(IloCplex::Threads, 4); // set number of threads utilized
		cplex.setWarning(env.getNullStream()); //do not output warning
		cplex.setOut(env.getNullStream());//do not output daily record
		//cplex.setParam(IloCplex::PreInd, false);
		cplex.setParam(IloCplex::MIPEmphasis, 0);//0: equilibrium optimality and feasibility; 1: emphasize feasibility; 2: emphasize optimality;
		if (!cplex.solve()) {
			if ((cplex.getStatus() == IloAlgorithm::Infeasible) || (cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded)) {
				std::cout << std::endl << "No solution" << std::endl;
			}
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cplex.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cplex.getBestObjValue() << std::endl; 
		//env.out() << "Solution gap = " << cplex.getMIPRelativeGap() << std::endl; 
		//env.out() << "Solution status = " << cplex.getStatus() << std::endl;

		if (cplex.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cplex.getObjValue();
		g_best_->objectives_[1] = cplex.getBestObjValue();
		g_best_->objectives_[2] = cplex.getMIPRelativeGap();
		g_best_->objectives_[3] = optimality_verified_;
		all_vars_number = int(cplex.getNbinVars() + cplex.getNintVars());
		bin_vars_number = int(cplex.getNbinVars());
		rows_number = int(cplex.getNrows());
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticUALBPIMPModelPureLinearTransformation::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;

	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}


StochasticALBPICPModel::StochasticALBPICPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticALBPICPModel::solve_problem() {
	IloEnv env;
	try {
		IloNum max_n_stations = n_tasks;
		// define viables
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type);
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type);
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);
		IloNumVarArray x(env, n_tasks, 0, max_n_stations - 1, ILOINT);
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					model.add(x[i] <= x[j]);
				}
			}
		}
		for (IloNum m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += (x[i] == m) * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			model.add(x[i] + 1 <= n_stations);
		}

		model.add(IloMinimize(env, n_stations));
		IloCP cp(model);
		cp.setParameter(IloCP::TimeLimit, max_seconds_);//set computation time
		cp.setParameter(IloCP::Workers, 4); // set number of threads utilized
		//cp.setParameter(IloCP::FailLimit, 40000);
		//cp.setParameter(IloCP::LogPeriod, 100000);
		cp.setWarning(env.getNullStream()); //do not output warning
		cp.setOut(env.getNullStream());//do not output daily record
		if (!cp.solve()) {
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cp.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cp.getObjBound() << std::endl; 
		//env.out() << "Solution gap = " << cp.getObjGap() << std::endl; 
		//env.out() << "Solution status = " << cp.getStatus() << std::endl;

		if (cp.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cp.getObjValue();
		g_best_->objectives_[1] = cp.getObjBound();
		g_best_->objectives_[2] = cp.getObjGap();
		g_best_->objectives_[3] = optimality_verified_;
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticALBPICPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
	std::cout << "Total execution time: " << total_computing_time_ << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}


StochasticUALBPICPModel::StochasticUALBPICPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticUALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticUALBPICPModel::solve_problem() {
	IloEnv env;
	try {
		IloNum max_n_stations = n_tasks;
		// define viables
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type);
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type);
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray x(env, n_tasks, 0, 2 * max_n_stations - 1, ILOINT);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					model.add(x[i] <= x[j]);
				}
			}
		}
		for (IloNum m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += (x[i] == m) * (t[i] + z_alpha * sqrt(variance[i])) + (x[i] == (2 * n_stations - 1 - m)) * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			model.add(x[i] + 1 <= 2 * n_stations);
		}

		model.add(IloMinimize(env, n_stations));
		IloCP cp(model);
		cp.setParameter(IloCP::TimeLimit, max_seconds_);//set computation time
		cp.setParameter(IloCP::Workers, 4); // set number of threads utilized
		//cp.setParameter(IloCP::FailLimit, 40000);
		//cp.setParameter(IloCP::LogPeriod, 100000);
		cp.setWarning(env.getNullStream()); //do not output warning
		cp.setOut(env.getNullStream());//do not output daily record
		if (!cp.solve()) {
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cp.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cp.getObjBound() << std::endl; 
		//env.out() << "Solution gap = " << cp.getObjGap() << std::endl; 
		//env.out() << "Solution status = " << cp.getStatus() << std::endl;

		if (cp.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cp.getObjValue();
		g_best_->objectives_[1] = cp.getObjBound();
		g_best_->objectives_[2] = cp.getObjGap();
		g_best_->objectives_[3] = optimality_verified_;
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticUALBPICPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}




StochasticUALBPIMIPModel::StochasticUALBPIMIPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (StochasticUALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	z_alpha = problem_->z_alpha;
	variance_type = problem_->variance_type;
	t = problem_->t;
	variance = problem_->variance;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void StochasticUALBPIMIPModel::solve_problem() {
	IloEnv env;
	try {
		IloInt i, j, m;
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, 2 * max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);
		IloNumVarArray2 p(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			p[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray3 u(env, n_tasks);
		for (i = 0; i < n_tasks; i++) {
			u[i] = IloNumVarArray2(env, n_tasks);
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				u[i][j] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
			}
		}
		//create the model
		IloModel model(env);
		for (i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (m = 0; m < 2 * max_n_stations; m++) {
				availExpr += x[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					IloExpr availExpr2(env);
					for (m = 0; m < 2 * max_n_stations; m++) {
						availExpr += m * x[i][m];
						availExpr2 += m * x[j][m];
					}
					model.add(availExpr <= availExpr2);
					availExpr.end();
					availExpr2.end();
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * (t[i] + z_alpha * sqrt(variance[i])) + x[i][2 * max_n_stations - 1 - m] * (t[i] + z_alpha * sqrt(variance[i]));
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (i = 0; i < n_tasks; i++) {
			for (m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] + x[i][2 * max_n_stations - 1 - m] <= y[m]);
			}
		}
		for (m = 0; m < max_n_stations - 1; m++) {
			model.add(y[m] >= y[m + 1]);
		}
		IloExpr availExpr(env);
		for (m = 0; m < max_n_stations; m++) {
			availExpr += y[m];
		}
		model.add(availExpr == n_stations);
		availExpr.end();
		/*
		for (m = 0; m < max_n_stations; m++) {
			availExpr += ct * ct;
			for (i = 0; i < n_tasks; i++) {
				availExpr -= 2 * ct * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr += t[i] * t[i] * p[i][m];
			}
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					availExpr += 2 * t[i] * t[j] * u[i][j][m];
				}
			}
			for (i = 0; i < n_tasks; i++) {
				availExpr -= z_alpha * z_alpha * variance[i] * p[i][m];
			}
			model.add(availExpr >= 0);
			availExpr.end();
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - u[i][j][m] <= 1);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks - 1; i++) {
				for (j = i + 1; j < n_tasks; j++) {
					model.add(p[i][m] + p[j][m] - 2 * u[i][j][m] >= 0);
				}
			}
		}
		for (m = 0; m < max_n_stations; m++) {
			for (i = 0; i < n_tasks; i++) {
				model.add(x[i][m] + x[i][2 * max_n_stations - 1 - m] - p[i][m] == 0);
			}
		}*/

		model.add(IloMinimize(env, n_stations));
		IloCplex cplex(model);
		cplex.setParam(IloCplex::TiLim, max_seconds_);//set computation time
		cplex.setParam(IloCplex::Threads, 4); // set number of threads utilized
		cplex.setWarning(env.getNullStream()); //do not output warning
		cplex.setOut(env.getNullStream());//do not output daily record
		//cplex.setParam(IloCplex::PreInd, false);
		cplex.setParam(IloCplex::MIPEmphasis, 0);//0: equilibrium optimality and feasibility; 1: emphasize feasibility; 2: emphasize optimality;
		if (!cplex.solve()) {
			if ((cplex.getStatus() == IloAlgorithm::Infeasible) || (cplex.getStatus() == IloAlgorithm::InfeasibleOrUnbounded)) {
				std::cout << std::endl << "No solution" << std::endl;
			}
			//env.error() << "Failed to optimize." << std::endl;
			optimality_verified_ = 0;
			g_best_->objectives_[0] = pow(10, 8);
			g_best_->objectives_[1] = pow(10, 8);
			g_best_->objectives_[2] = pow(10, 8);
			g_best_->objectives_[3] = optimality_verified_;
			throw(-1);
		}
		//env.out() << "Solution value = " << cplex.getObjValue() << std::endl; 
		//env.out() << "Solution bound = " << cplex.getBestObjValue() << std::endl; 
		//env.out() << "Solution gap = " << cplex.getMIPRelativeGap() << std::endl; 
		//env.out() << "Solution status = " << cplex.getStatus() << std::endl;

		if (cplex.getStatus() == IloAlgorithm::Optimal) {
			optimality_verified_ = 1;
		}
		else {
			optimality_verified_ = 0;
		}
		g_best_->objectives_[0] = cplex.getObjValue();
		g_best_->objectives_[1] = cplex.getBestObjValue();
		g_best_->objectives_[2] = cplex.getMIPRelativeGap();
		g_best_->objectives_[3] = optimality_verified_;
		//all_vars_number = int(cplex.getNbinVars() + cplex.getNintVars());
		//bin_vars_number = int(cplex.getNbinVars());
		//rows_number = int(cplex.getNrows());
	}
	catch (const IloException& e) {
		//std::cerr << "Concert exception caught: " << e << std::endl;
	}
	catch (const exception& e) {
		//std::cerr << "Standard exception caught: " << e.what() << std::endl;
	}
	catch (...) {
		//std::cerr << "Unknown exception caught" << std::endl;
	}
	env.end();
}
void StochasticUALBPIMIPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;

	FILE* fs;
	std::string output_path = "F:/QualityIndicatorSummary.txt";
	errno_t err = fopen_s(&fs, output_path.c_str(), "a");
	fprintf(fs, "%s\t%d\t%d\t%.4f\n", problem_->filename_.c_str(), int(g_best_->objectives_[0]), int(g_best_->objectives_[3]), (clock() - start_computing_time_) / 1000.0);
	fclose(fs);
}
