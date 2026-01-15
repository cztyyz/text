#include "ProblemFactory.h"

Problem* ProblemFactory::get_problem(char* name) {
	// Float problems
	if (strcmp(name, "DTLZ1") == 0) {
		return new DTLZ1();
	}
	else if (strcmp(name, "DTLZ2") == 0) {
		return new DTLZ2();
	}
	else if (strcmp(name, "DTLZ3") == 0) {
		return new DTLZ3();
	}
	else if (strcmp(name, "DTLZ4") == 0) {
		return new DTLZ4();
	}
	else if (strcmp(name, "DTLZ5") == 0) {
		return new DTLZ5();
	}
	else if (strcmp(name, "DTLZ6") == 0) {
		return new DTLZ6();
	}
	else if (strcmp(name, "DTLZ7") == 0) {
		return new DTLZ7();
	}
	else if (strcmp(name, "Fonseca") == 0) {
		return new Fonseca();
	}
	else if (strcmp(name, "Griewank") == 0) {
		return new Griewank();
	}
	else if (strcmp(name, "Kursawe") == 0) {
		return new Kursawe();
	}
	else if (strcmp(name, "LZ09_F1") == 0) {
		return new LZ09_F1();
	}
	else if (strcmp(name, "LZ09_F2") == 0) {
		return new LZ09_F2();
	}
	else if (strcmp(name, "LZ09_F3") == 0) {
		return new LZ09_F3();
	}
	else if (strcmp(name, "LZ09_F4") == 0) {
		return new LZ09_F4();
	}
	else if (strcmp(name, "LZ09_F5") == 0) {
		return new LZ09_F5();
	}
	else if (strcmp(name, "LZ09_F6") == 0) {
		return new LZ09_F6();
	}
	else if (strcmp(name, "LZ09_F7") == 0) {
		return new LZ09_F7();
	}
	else if (strcmp(name, "LZ09_F8") == 0) {
		return new LZ09_F8();
	}
	else if (strcmp(name, "LZ09_F9") == 0) {
		return new LZ09_F9();
	}
	else if (strcmp(name, "Rastrigin") == 0) {
		return new Rastrigin();
	}
	else if (strcmp(name, "Rosenbrock") == 0) {
		return new Rosenbrock();
	}
	else if (strcmp(name, "Schaffer") == 0) {
		return new Schaffer();
	}
	else if (strcmp(name, "Sphere") == 0) {
		return new Sphere();
	}
	else if (strcmp(name, "Srinivas") == 0) {
		return new Srinivas();
	}
	else if (strcmp(name, "Tanaka") == 0) {
		return new Tanaka();
	}
	else if (strcmp(name, "ZDT1") == 0) {
		return new ZDT1();
	}
	else if (strcmp(name, "ZDT2") == 0) {
		return new ZDT2();
	}
	else if (strcmp(name, "ZDT3") == 0) {
		return new ZDT3();
	}
	else if (strcmp(name, "ZDT4") == 0) {
		return new ZDT4();
	}
	else if (strcmp(name, "ZDT6") == 0) {
		return new ZDT6();
	}
	// Binaryarray problems
	else if (strcmp(name, "OneMax") == 0) {
		return new OneMax(400);
	}
	else if (strcmp(name, "ZDT5") == 0) {
		return new ZDT5();
	}
	else {
		std::cerr << "ProblemFactory::get_problem: Problem '" << name << "' does not exist." << std::endl;
		exit(-1);
	}
}
Problem* ProblemFactory::get_problem(char* name, int problem_id) {
	if (strcmp(name, "CEC2005") == 0) {
		return new CEC2005Problem(problem_id);
	}
	else {
		std::cerr << "ProblemFactory::get_problem: Problem '" << name << "' does not exist." << std::endl;
		exit(-1);
	}
}
