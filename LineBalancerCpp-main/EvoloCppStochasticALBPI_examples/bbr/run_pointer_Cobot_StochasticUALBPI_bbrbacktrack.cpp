#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_problems.h"
#include "pointer_Cobot_StochasticUALBPI_bbrbacktrack_heuristic.h"
#include "InputOutput.h"

/*void generate_cobot_instances(std::string file_path, std::string filename, int variance_type, double z_alpha) {
	PointerCobotStochasticUALBPIBbrbacktrackBaseProblem* problem =new PointerCobotStochasticUALBPIBbrbacktrackBaseProblem(file_path, filename, variance_type, z_alpha);
	delete problem;
}*/
void testing_of_ub(std::string file_path, std::string filename, int variance_type, double z_alpha) {
	PointerCobotStochasticUALBPIBbrbacktrackBaseProblem* problem = new PointerCobotStochasticUALBPIBbrbacktrackBaseProblem(file_path, filename, variance_type, z_alpha);
	PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic* HoffmanHeuristic = new PointerCobotStochasticUALBPIBbrbacktrackBaseHoffmanHeuristic(problem,10000);
	problem->__read_instance_from_file(file_path, filename, variance_type, z_alpha);
	//std::cout << "3个下界分别为" << std::endl;
	//std::cout << "lb1= " << problem->lb1_values_ << "  lb2= " << problem->lb2_values_ << "  lb3= " << problem->lb3_values_ << std::endl;
	int ub = HoffmanHeuristic->cobot_modified_hoffman();
	//std::cout << "改进MHH的解为：" << ub << std::endl;
	delete HoffmanHeuristic;
	delete problem;
}

int main(int argc, char** argv) {
	srand((unsigned)time(0));
	std::string file_path = "F:/Benchmarks/ALBPInstances/Cobot_Stochastic_UALBPI/all-size instances/";
	std::vector<std::string> problem_name_list;
	getFiles(file_path, problem_name_list);
	std::cout << "待处理文件列表：" << std::endl;
	for (const auto& name : problem_name_list) {
		std::cout << " - " << name << std::endl;
	}
	//std::vector<std::string> algorithm_name_list = { 
		//"InstanceGenerator"
	//};
	int num_of_runs = 1;
	for (int problem_index = 0; problem_index < problem_name_list.size(); problem_index++) {
		for (int type = 5; type < 6; type++) { 
			for (int num_run = 0; num_run < num_of_runs; num_run++) {
				int variance_type;
				double z_alpha;
				if (type == 0) { variance_type = 1; z_alpha = 1.28; }
				if (type == 1) { variance_type = 1; z_alpha = 1.645; }
				if (type == 2) { variance_type = 1; z_alpha = 1.96; }
				if (type == 3) { variance_type = 2; z_alpha = 1.28; }
				if (type == 4) { variance_type = 2; z_alpha = 1.645; }
				//if (type == 5) { variance_type = 2; z_alpha = 0; }  //测试用 先不考虑随机
				if (type == 5) { variance_type = 2; z_alpha = 1.96; }
				std::cout << "\n正在处理案例：" << problem_name_list[problem_index]<< "（variance_type=" << variance_type << ", z_alpha=" << z_alpha << "）" << std::endl;
				testing_of_ub(file_path, problem_name_list[problem_index], variance_type, z_alpha);
				std::cout << "\n该案例处理完成。" << std::endl;
			}
		}
	}
	std::cout << "\n所有案例处理完成。" << std::endl;
	return 0;
}
