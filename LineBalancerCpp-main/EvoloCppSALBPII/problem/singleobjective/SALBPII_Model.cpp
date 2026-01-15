#include "SALBPII_Model.h"
#include <ilcplex/ilocplex.h>
#include <ilcp/cp.h>
typedef IloArray<IloNumVarArray> IloNumVarArray2;
typedef IloArray<IloNumVarArray2> IloNumVarArray3;
typedef IloArray<IloExprArray> IloExprArray2;
ILOSTLBEGIN

SALBPIIMPModel::SALBPIIMPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (SALBProblemII*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	max_n_stations = problem_->max_n_stations;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4; 
	g_best_ = problem_->create_solution();
}
void SALBPIIMPModel::solve_problem() {
	IloEnv env;
	try {
		// define viables 
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type); 
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type); 
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);	
		IloNumVar ct(env, 0, IloInfinity, ILOINT);
		IloNumVarArray2 x(env, n_tasks);
		for (IloInt i = 0; i < n_tasks; i++) {
			x[i] = IloNumVarArray(env, max_n_stations, 0, 1, ILOBOOL);
		}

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

		model.add(IloMinimize(env, ct));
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
void SALBPIIMPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}


SALBPIICPModel::SALBPIICPModel(Problem* problem, double max_seconds) :SwarmRoot(problem) {
	problem_ = (SALBProblemII*)problem;
	max_seconds_ = max_seconds;
	n_tasks = problem_->n_tasks;
	max_n_stations = problem_->max_n_stations;
	t = problem_->t;
	imm_precedence_matrix = problem_->imm_precedence_matrix;
	problem_->number_of_objectives_ = 4; 
	g_best_ = problem_->create_solution();
}
void SALBPIICPModel::solve_problem() {
	IloEnv env;
	try {
		// define viables
		// define a viable: IloNumVar name(env, lower_bound, upper_bound, type);
		// define one dimensional variable: IloNumVarArray name(env,variable_size, lower_bound, upper_bound, type);
		// define two dimensional variable: IloNumVarArray2 name(env,variable_size);
		IloNumVar ct(env, 0, IloInfinity, ILOINT);
		IloNumVarArray x(env, n_tasks, 0, max_n_stations - 1, ILOINT);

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

		model.add(IloMinimize(env, ct));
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
void SALBPIICPModel::run() {
	start_computing_time_ = clock();
	solve_problem();
	total_computing_time_ = (double)(clock() - start_computing_time_) / 1000.0;
}