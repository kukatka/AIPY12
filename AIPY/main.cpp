// Отключаем макросы min/max перед включением любых заголовков
#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#endif

#include "iscwsa_error_model.hpp"
#include <iomanip>
#include <iostream>
#include <string>
#include <algorithm>  // для std::min/max

#ifdef _WIN32
#include <windows.h>
#endif

using namespace iscwsa;

void setupConsole() {
#ifdef _WIN32
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
#endif
}

int main(int argc, char* argv[]) {
    setupConsole();

    std::cout << "=== ISCWSA Error Model Calculator ===\n\n";

    // Регистрируем функции
    registerAllErrorFunctions();

    // Создаем траекторию
    SurveyData survey;

    std::vector<double> mds = { 0.0, 100.0, 200.0, 300.0, 400.0, 500.0 };
    std::vector<double> incs = { 0.0, 5.0, 10.0, 15.0, 20.0, 25.0 };
    std::vector<double> azis = { 0.0, 45.0, 45.0, 45.0, 45.0, 45.0 };

    for (size_t i = 0; i < mds.size(); ++i) {
        survey.stations.push_back(
            SurveyStation(mds[i], incs[i] * DEG_TO_RAD, azis[i] * DEG_TO_RAD));
    }

    survey.compute_tvd_and_coords();

    // Вывод траектории
    std::cout << "Survey Trajectory:\n";
    std::cout << std::setw(10) << "MD(m)"
        << std::setw(12) << "Inc(deg)"
        << std::setw(12) << "Azi(deg)"
        << std::setw(12) << "TVD(m)\n";
    std::cout << std::string(46, '-') << "\n";

    for (size_t i = 0; i < survey.size(); ++i) {
        std::cout << std::fixed << std::setprecision(2)
            << std::setw(10) << survey.get_md(i)
            << std::setw(12) << survey.get_inc(i) * RAD_TO_DEG
            << std::setw(12) << survey.get_azi(i) * RAD_TO_DEG
            << std::setw(12) << survey.tvd[i] << "\n";
    }

    // Создаем модель ошибок
    ErrorModel error_model(survey, "ISCWSA MWD Rev5");

    // Пробуем загрузить YAML
    std::string yaml_path = "../models/ISCWSA_MWD_Rev5.yaml";
    if (argc > 1) {
        yaml_path = argv[1];
    }

    std::cout << "\nLoading error model from: " << yaml_path << "\n";

    if (!error_model.loadFromYAMLFile(yaml_path)) {
        std::cout << "Failed to load YAML. Using manual configuration...\n";

        // Добавляем ошибки вручную
        error_model.addError("DREF", "DREF", 0.35, "random");
        error_model.addError("DSF", "DSF", 0.00056, "systematic");
        error_model.addError("ABZ", "ABZ", 0.004, "systematic");
        error_model.addError("MBZ", "MBZ", 70.0, "systematic");
        error_model.addError("XYM1", "XYM1", 0.00175, "systematic");
        error_model.addError("SAG", "SAG", 0.00349, "systematic");
    }

    std::cout << "\nLoaded " << error_model.errors().size() << " error sources\n\n";

    // Вывод результатов
    std::cout << "=== Error Analysis Results ===\n\n";

    size_t last = survey.size() - 1;
    std::cout << "Final Station (MD = " << survey.get_md(last) << " m):\n";

    const auto& cov = error_model.cov_NEVs[last];
    std::cout << std::scientific << std::setprecision(4);
    std::cout << "Covariance Matrix NEV:\n";
    std::cout << "  [" << std::setw(12) << cov(0, 0)
        << ", " << std::setw(12) << cov(0, 1)
        << ", " << std::setw(12) << cov(0, 2) << "]\n";
    std::cout << "  [" << std::setw(12) << cov(1, 0)
        << ", " << std::setw(12) << cov(1, 1)
        << ", " << std::setw(12) << cov(1, 2) << "]\n";
    std::cout << "  [" << std::setw(12) << cov(2, 0)
        << ", " << std::setw(12) << cov(2, 1)
        << ", " << std::setw(12) << cov(2, 2) << "]\n";

    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(cov);
    if (solver.info() == Eigen::Success) {
        auto eigenvals = solver.eigenvalues();
        std::cout << "\nUncertainty Ellipsoid (1σ):\n";
        std::cout << std::fixed << std::setprecision(4);

        // Используем скобки вокруг std::max для избежания конфликта с макросом
        double semi_major = std::sqrt((std::max)(0.0, eigenvals(2)));
        double semi_minor = std::sqrt((std::max)(0.0, eigenvals(1)));
        double vertical = std::sqrt((std::max)(0.0, eigenvals(0)));

        std::cout << "  Semi-major axis:   " << semi_major << " m\n";
        std::cout << "  Semi-minor axis:   " << semi_minor << " m\n";
        std::cout << "  Vertical axis:     " << vertical << " m\n";
    }

    // Статистика по источникам
    std::cout << "\n=== Error Source Contributions ===\n";
    std::cout << std::left
        << std::setw(15) << "Code"
        << std::setw(15) << "Propagation"
        << std::setw(20) << "Max 3D Error (m)\n";
    std::cout << std::string(50, '-') << "\n";

    for (const auto& pair : error_model.errors()) {
        const auto& term = pair.second;
        double max_error = 0.0;
        for (int i = 0; i < term.sigma_e_NEV.rows(); ++i) {
            // Используем скобки для std::max
            max_error = (std::max)(max_error, term.sigma_e_NEV.row(i).norm());
        }
        std::cout << std::left
            << std::setw(15) << term.code
            << std::setw(15) << term.propagation
            << std::setw(20) << std::fixed << std::setprecision(4) << max_error << "\n";
    }

    std::cout << "\nPress Enter to exit...";
    std::cin.get();

    return 0;
}