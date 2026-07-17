#ifndef CM_8_CAUCHYSOLVER_H
#define CM_8_CAUCHYSOLVER_H

#include <vector>
#include <fstream>
#include <string>

class CauchySolver {
private:
    double alpha, beta, gamma, delta;
    std::vector<double> xData, yData;
    double stepSize;
    int stepsCount;

    double calculateXDerivative(double x, double y); // Производная для x (жертвы)
    double calculateYDerivative(double x, double y); // Производная для y (хищники)

public:
    CauchySolver(double alphaValue, double gammaValue, double xEquilibrium, double yEquilibrium);

    void setupInitialConditions(double startX, double startY, int totalSteps, double timeStep);
    void exportResults(const std::string& filenamePrefix) const;
    void runRK2(); // Метод Рунге-Кутты 2 порядка
    void runAB4(); // Метод Адамса-Башфорта 4 порядка
};

#endif //CM_8_CAUCHYSOLVER_H
