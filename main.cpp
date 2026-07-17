#include "CauchySolver.h"

int main() {
    int totalSteps = 3650;
    double timeStep = 0.5;
    double growthRate = 0.6;
    double declineRate = 0.4;
    double equilibriumX = 1378.0;
    double equilibriumY = 516.0;
    double startX = 2953.0;
    double startY = 567.0;

    CauchySolver solver(growthRate, declineRate, equilibriumX, equilibriumY); // Создаем объект решателя
    solver.setupInitialConditions(startX, startY, totalSteps, timeStep);
    solver.runRK2();
    solver.exportResults("RungeKutta2");
    solver.runAB4();
    solver.exportResults("AdamsBashforth4");

    return 0;
}