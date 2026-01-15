#ifndef __CobotStochasticUALBPIBbrbacktrackBase__
#define __CobotStochasticUALBPIBbrbacktrackBase__
#include <math.h>
#include <iostream>
#include <fstream>
#include <sstream>
#include <windows.h>
#include "../../EvoloCpp/core/Solution.h"
#include "../../EvoloCpp/core/Problem.h"
#include "StochasticALBPI_problems.h"
class CobotStochasticUALBPIBbrbacktrackBase :public PointerStochasticALBPIBase {
public:
	int robot_type = 1;
	int limit_of_robots = 4;
	int lb1_values_;
	int lb2_values_;
	int lb3_values_;
	int* human_descending_order;
	int* human_sorted_task_times;
	int* cobot_descending_order;
	int* cobot_sorted_task_times;

	// 为t[]数组创建的降序排列（用于BBR中下界计算）
	int* lb_descending_order;      // 下标从1开始，与descending_order[i]的使用方式一致
	int* lb_sorted_task_times;     // 下标从1开始

	std::vector<std::vector<int>>tp;
	std::vector<std::vector<double>> vp;

	int* t;      // 松弛后的平均操作时间
	double* v;   // 松弛后的操作时间方差

	// ==================== 二元分支：装配模式感知的支配关系矩阵 ====================
	// Human模式支配关系（后继方向）：任务i在人工模式下是否支配任务j
	char** dominates_Human;
	// Human模式支配关系（前驱方向）：任务i在人工模式下是否被任务j反向支配
	char** rev_dominates_Human;
	// Cobot模式支配关系（后继方向）：任务i在协作模式下是否支配任务j
	char** dominates_Cobot;
	// Cobot模式支配关系（前驱方向）：任务i在协作模式下是否被任务j反向支配
	char** rev_dominates_Cobot;

	//CobotStochasticUALBPIBbrbacktrackBase();
	//~CobotStochasticUALBPIBbrbacktrackBase();

};
#endif

#ifndef __PointerCobotStochasticUALBPIBbrbacktrackBaseProblem__
#define __PointerCobotStochasticUALBPIBbrbacktrackBaseProblem__
#include <iostream>
#include <fstream>
#include <sstream>
#include <math.h>
#include "../../EvoloCpp/core/Solution.h"
#include "../../EvoloCpp/core/Problem.h"
#include "../../EvoloCpp/operators/Selection.h"
#include <windows.h>
#include "../problem/singleobjective/StochasticALBPI_problems.h"
class PointerCobotStochasticUALBPIBbrbacktrackBaseProblem :public CobotStochasticUALBPIBbrbacktrackBase {
public:
	PointerCobotStochasticUALBPIBbrbacktrackBaseProblem(std::string file_path, std::string filename, int variance_type, double z_alpha);
	~PointerCobotStochasticUALBPIBbrbacktrackBaseProblem();
	void __read_instance_from_file(std::string file_path, std::string filename, int variance_type, double z_alpha);
	void input_true_low_bound();
	void generate_benchmark_instances(std::string file_path, std::string filename);
	void compute_lb1_values();
	void compute_lb2_values();
	void compute_lb3_values();
	void compute_descending_order();
	void compute_positional_weights();
	void compute_potentially_dominates();
};
#endif