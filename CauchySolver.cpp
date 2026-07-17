#include "CauchySolver.h"
#include <cmath>
// Конструктор. Вычисляем коэффициенты модели.
CauchySolver::CauchySolver(double alphaValue, double gammaValue, double xEquilibrium, double yEquilibrium) {
    alpha = alphaValue;
    gamma = gammaValue;
    beta = alpha / yEquilibrium;
    delta = gamma / xEquilibrium;
}
// Задаем начальные значения и создаем массивы
void CauchySolver::setupInitialConditions(double startX, double startY, int totalSteps, double timeStep) {
    stepsCount = totalSteps;
    stepSize = timeStep;
    xData.assign(stepsCount, startX);
    yData.assign(stepsCount, startY);
}
// Производная для количества жертв
double CauchySolver::calculateXDerivative(double x, double y) {
    return (alpha - beta * y) * x;
}
// Производная для количества хищников
double CauchySolver::calculateYDerivative(double x, double y) {
    return (-gamma + delta * x) * y;
}

void CauchySolver::exportResults(const std::string& filenamePrefix) const {
    std::ofstream preyFile(filenamePrefix + "_prey.txt");
    std::ofstream predatorFile(filenamePrefix + "_predator.txt");

    for (size_t i = 0; i < xData.size(); ++i) {
        preyFile << xData[i] << "\n";
        predatorFile << yData[i] << "\n";
    }
}
// Решение методом Рунге-Кутты 2 порядка
void CauchySolver::runRK2() {
    for (int i = 0; i < stepsCount - 1; ++i) {
        // Первый коэффициент
        double k1x = stepSize * calculateXDerivative(xData[i], yData[i]);
        double k1y = stepSize * calculateYDerivative(xData[i], yData[i]);
        // Второй коэффициент
        double k2x = stepSize * calculateXDerivative(xData[i] + k1x, yData[i] + k1y);
        double k2y = stepSize * calculateYDerivative(xData[i] + k1x, yData[i] + k1y);
        // Вычисляем следующее значение
        xData[i + 1] = xData[i] + 0.5 * (k1x + k2x);
        yData[i + 1] = yData[i] + 0.5 * (k1y + k2y);
    }
}
// Решение методом Адамса-Башфорта 4 порядка
void CauchySolver::runAB4() {
    for (int i = 0; i < 4; ++i) {
        // Первые четыре точки считаем методом Рунге-Кутты 4 порядка
        double k1x = stepSize * calculateXDerivative(xData[i], yData[i]);
        double k1y = stepSize * calculateYDerivative(xData[i], yData[i]);

        double k2x = stepSize * calculateXDerivative(xData[i] + 0.5 * k1x, yData[i] + 0.5 * k1y);
        double k2y = stepSize * calculateYDerivative(xData[i] + 0.5 * k1x, yData[i] + 0.5 * k1y);

        double k3x = stepSize * calculateXDerivative(xData[i] + 0.5 * k2x, yData[i] + 0.5 * k2y);
        double k3y = stepSize * calculateYDerivative(xData[i] + 0.5 * k2x, yData[i] + 0.5 * k2y);

        double k4x = stepSize * calculateXDerivative(xData[i] + k3x, yData[i] + k3y);
        double k4y = stepSize * calculateYDerivative(xData[i] + k3x, yData[i] + k3y);
        // Получаем следующую точку
        xData[i + 1] = xData[i] + (k1x + 2 * k2x + 2 * k3x + k4x) / 6.0;
        yData[i + 1] = yData[i] + (k1y + 2 * k2y + 2 * k3y + k4y) / 6.0;
    }
    // Далее используем формулу Адамса-Башфорта
    for (int i = 3; i < stepsCount - 1; ++i) {
        xData[i + 1] = xData[i] + stepSize / 24.0 * (55 * calculateXDerivative(xData[i], yData[i]) -
                                                     59 * calculateXDerivative(xData[i - 1], yData[i - 1]) +
                                                     37 * calculateXDerivative(xData[i - 2], yData[i - 2]) -
                                                     9 * calculateXDerivative(xData[i - 3], yData[i - 3]));
        yData[i + 1] = yData[i] + stepSize / 24.0 * (55 * calculateYDerivative(xData[i], yData[i]) -
                                                     59 * calculateYDerivative(xData[i - 1], yData[i - 1]) +
                                                     37 * calculateYDerivative(xData[i - 2], yData[i - 2]) -
                                                     9 * calculateYDerivative(xData[i - 3], yData[i - 3]));
    }
}
