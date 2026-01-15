#include "SALBPI_Model.h"
#include <ilcplex/ilocplex.h>
#include <ilcp/cp.h>
typedef IloArray<IloNumVarArray> IloNumVarArray2;
typedef IloArray<IloNumVarArray2> IloNumVarArray3;
typedef IloArray<IloExprArray> IloExprArray2;
ILOSTLBEGIN

SALBPIMPModel::SALBPIMPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (SALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void SALBPIMPModel::solve_problem() {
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
				availExpr += x[i][m] * t[i];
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
void SALBPIMPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}


UALBPIMPModel1::UALBPIMPModel1(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (UALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void UALBPIMPModel1::solve_problem() {
	IloEnv env;
	try {
		IloInt max_n_stations = n_tasks;
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar n_stations(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 a(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			a[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray u(env, n_tasks, 0, 1, ILOBOOL);
		IloNumVarArray y(env, max_n_stations, 0, 1, ILOBOOL);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (IloInt m = 0; m < max_n_stations; m++) {
				availExpr += a[i][m];
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += m * a[i][m];
					}
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr -= m * a[j][m];
					}
					model.add(availExpr <= max_n_stations * (1 + u[i] - 2 * u[j]));
					availExpr.end();
				}
			}
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += m * a[j][m];
					}
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr -= m * a[i][m];
					}
					model.add(availExpr <= max_n_stations * u[i]);
					availExpr.end();
				}
			}
		}
		for (IloInt m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += a[i][m] * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt m = 0; m < max_n_stations; m++) {
				model.add(a[i][m] <= y[m]);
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
void UALBPIMPModel1::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
}


UALBPIMPModel2::UALBPIMPModel2(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (UALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void UALBPIMPModel2::solve_problem() {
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
		IloNumVarArray2 y(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			y[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray z(env, max_n_stations, 0, 1, ILOBOOL);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (IloInt m = 0; m < max_n_stations; m++) {
				availExpr += (x[i][m] + y[i][m]);
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += (max_n_stations - m) * (x[i][m] - x[j][m]);
					}
					model.add(availExpr >= 0);
					availExpr.end();
				}
			}
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += (max_n_stations - m) * (y[j][m] - y[i][m]);
					}
					model.add(availExpr >= 0);
					availExpr.end();
				}
			}
		}
		for (IloInt m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * t[i] + y[i][m] * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] + y[i][m] <= z[m]);
			}
		}
		for (IloInt m = 0; m < max_n_stations - 1; m++) {
			model.add(z[m] >= z[m + 1]);
		}
		IloExpr availExpr(env);
		for (IloInt m = 0; m < max_n_stations; m++) {
			availExpr += z[m];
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
void UALBPIMPModel2::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
}


UALBPIMPModel3::UALBPIMPModel3(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (UALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void UALBPIMPModel3::solve_problem() {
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
		IloNumVarArray2 y(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			y[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}
		IloNumVarArray z(env, max_n_stations, 0, 1, ILOBOOL);

		//create the model
		IloModel model(env);
		for (IloInt i = 0; i < n_tasks; i++) {
			IloExpr availExpr(env);
			for (IloInt m = 0; m < max_n_stations; m++) {
				availExpr += (x[i][m] + y[i][m]);
			}
			model.add(availExpr == 1);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					IloExpr availExpr(env);
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += (m + 1) * (x[i][m] - x[j][m]);
					}
					for (IloInt m = 0; m < max_n_stations; m++) {
						availExpr += (2 * max_n_stations - m) * (y[i][m] - y[j][m]);
					}
					model.add(availExpr <= 0);
					availExpr.end();
				}
			}
		}
		for (IloInt m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += x[i][m] * t[i] + y[i][m] * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt m = 0; m < max_n_stations; m++) {
				model.add(x[i][m] + y[i][m] <= z[m]);
			}
		}
		for (IloInt m = 0; m < max_n_stations - 1; m++) {
			model.add(z[m] >= z[m + 1]);
		}
		IloExpr availExpr(env);
		for (IloInt m = 0; m < max_n_stations; m++) {
			availExpr += z[m];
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
void UALBPIMPModel3::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
}

UALBPIMPModel4::UALBPIMPModel4(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (UALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void UALBPIMPModel4::solve_problem() {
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
				availExpr += x[i][m] * t[i] + x[i][2 * max_n_stations - 1 - m] * t[i];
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
void UALBPIMPModel4::run() {
	start_computing_time_ = clock();
	solve_problem();
	std::cout << "Total execution time: " << (clock() - start_computing_time_) / 1000.0 << "s" << std::endl;
	std::cout << "The best result is: " << g_best_->objectives_[0] << std::endl;
}


SALBPICPModel::SALBPICPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (SALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void SALBPICPModel::solve_problem() {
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
				availExpr += (x[i] == m) * t[i];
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
void SALBPICPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}


SALBPICPModelNew::SALBPICPModelNew(Problem* problem, double max_seconds) : SwarmRoot(problem) {
	problem_ = (SALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	all_precedence_matrix = problem_->all_precedence_matrix;
	positional_weight = problem_->positional_weight;
	rev_positional_weight = problem_->rev_positional_weight;

	earliest_task_station.resize(n_tasks, 0);
	latest_task_station.resize(n_tasks, 0);
	task_distance.resize(n_tasks);
	for (int i = 0; i < n_tasks; i++) {
		task_distance[i].resize(n_tasks, 0);
	}
	for (int i = 0; i < n_tasks; i++) {
		earliest_task_station[i] = (int)ceil(rev_positional_weight[i] / (ct * 1.0)) - 1;
		latest_task_station[i] = (int)ceil(positional_weight[i] / (ct * 1.0)) - 1;
	}
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (all_precedence_matrix[i][j]) {
				task_distance[i][j] = t[i] + t[j];
				for (int h = 0; h < n_tasks; h++) {
					if (all_precedence_matrix[i][h] && all_precedence_matrix[h][j]) {
						task_distance[i][j] += t[h];
					}
				}
				task_distance[i][j] = (int)ceil(task_distance[i][j] / (ct * 1.0)) - 1;
			}
		}
	}
	for (int i = 0; i < n_tasks; i++) {
		for (int j = 0; j < n_tasks; j++) {
			if (task_distance[i][j]) {
				for (int h = 0; h < n_tasks; h++) {
					if (all_precedence_matrix[i][h] && all_precedence_matrix[h][j] && task_distance[i][j] <= task_distance[i][h] + task_distance[h][j]) {
						task_distance[i][j] = 0;
						break;
					}
				}
			}
		}
	}

	p_best_ = problem_->create_evaluate_random_solution();
	for (int i = 0; i < 99; i++) {
		Solution* new_solution = problem_->create_evaluate_random_solution();
		if (new_solution->objectives_[0] < p_best_->objectives_[0]) {
			delete p_best_;
			p_best_ = new_solution;
		}
	}
	std::cout << "The input upper bound is: " << p_best_->objectives_[0] << std::endl;

	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
	g_best_->objectives_[0] = p_best_->objectives_[0];
	g_best_->objectives_[1] = pow(10, 8);
	g_best_->objectives_[2] = pow(10, 8);
	g_best_->objectives_[3] = 0;	
}
void SALBPICPModelNew::solve_problem() {
	IloEnv env;
	try {
		IloNum max_n_stations = (int)g_best_->objectives_[0];
		// define viables
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type);
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type);
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);
		IloNumVar n_stations(env, 0, max_n_stations, ILOINT);
		IloNumVarArray x(env, n_tasks, 0, max_n_stations - 1, ILOINT);
		//create the model
		IloModel model(env);
		for (IloNum m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += (x[i] == m) * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					model.add(x[i] <= x[j]);
				}
			}
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			model.add(x[i] + 1 <= n_stations);
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			model.add(x[i] >= earliest_task_station[i]);
			model.add(x[i] <= n_stations - 1 - latest_task_station[i]);
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (task_distance[i][j] > 0) {
					model.add(x[i] + task_distance[i][j] <= x[j]);
				}
			}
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
void SALBPICPModelNew::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}


UALBPICPModel::UALBPICPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (UALBProblemI*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	ct = problem_->ct;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4;
	g_best_ = problem_->create_solution();
}
void UALBPICPModel::solve_problem() {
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
		for (IloNum m = 0; m < max_n_stations; m++) {
			IloExpr availExpr(env);
			for (IloInt i = 0; i < n_tasks; i++) {
				availExpr += (x[i] == m) * t[i] + (x[i] == (2 * n_stations - 1 - m)) * t[i];
			}
			model.add(availExpr <= ct);
			availExpr.end();
		}
		for (IloInt i = 0; i < n_tasks; i++) {
			for (IloInt j = 0; j < n_tasks; j++) {
				if (imm_precedence_matrix[i][j] == 1) {
					model.add(x[i] <= x[j]);
				}
			}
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
void UALBPICPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}

