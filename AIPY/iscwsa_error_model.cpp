#include "iscwsa_error_model.hpp"
#include <yaml-cpp/yaml.h>  // Теперь этот файл будет найден!
#ifdef _WIN32
#include <windows.h>
#endif
#include <stdexcept>
#include <cassert>
#include <sstream>
#include <iostream>
#include <algorithm>

namespace iscwsa {

    // Статическая карта функций
    std::unordered_map<std::string, ErrorFunction> ErrorModel::error_functions_;

    // Вспомогательные функции
    Eigen::Matrix3d cov_from_vec(const Eigen::Vector3d& e) {
        Eigen::Matrix3d cov;
        cov(0, 0) = e(0) * e(0);
        cov(1, 1) = e(1) * e(1);
        cov(2, 2) = e(2) * e(2);
        cov(0, 1) = cov(1, 0) = e(0) * e(1);
        cov(0, 2) = cov(2, 0) = e(0) * e(2);
        cov(1, 2) = cov(2, 1) = e(1) * e(2);
        return cov;
    }

    double funky_denominator(double inc, double azi_mag) {
        double val = 1.0 - std::pow(std::sin(inc), 2) * std::pow(std::sin(azi_mag), 2);
        return (std::max)(val, EPSILON);
    }

    std::vector<double> funky_denominator_array(const std::vector<double>& inc,
        const std::vector<double>& azi_mag) {
        std::vector<double> result(inc.size());
        for (size_t i = 0; i < inc.size(); ++i) {
            result[i] = funky_denominator(inc[i], azi_mag[i]);
        }
        return result;
    }

    // Нормализация пути для Windows
    static std::string normalizePath(const std::string& path) {
        std::string normalized = path;
        std::replace(normalized.begin(), normalized.end(), '\\', '/');
        return normalized;
    }

    // Проверка существования файла
    static bool fileExists(const std::string& path) {
#ifdef _WIN32
        DWORD attributes = GetFileAttributesA(path.c_str());
        return (attributes != INVALID_FILE_ATTRIBUTES &&
            !(attributes & FILE_ATTRIBUTE_DIRECTORY));
#else
        std::ifstream f(path);
        return f.good();
#endif
    }

    // SurveyData implementation
    void SurveyData::compute_tvd_and_coords() {
        size_t n = stations.size();
        tvd.resize(n, 0.0);
        north.resize(n, 0.0);
        east.resize(n, 0.0);
        azi_mag_rad.resize(n);
        azi_true_rad.resize(n);

        for (size_t i = 0; i < n; ++i) {
            azi_true_rad[i] = stations[i].azi;
            azi_mag_rad[i] = stations[i].azi; // Упрощенно
        }

        if (n == 0) return;

        for (size_t i = 1; i < n; ++i) {
            double md1 = stations[i - 1].md;
            double md2 = stations[i].md;
            double inc1 = stations[i - 1].inc;
            double inc2 = stations[i].inc;
            double azi1 = stations[i - 1].azi;
            double azi2 = stations[i].azi;

            double delta_md = md2 - md1;
            double sin_inc1 = std::sin(inc1), cos_inc1 = std::cos(inc1);
            double sin_inc2 = std::sin(inc2), cos_inc2 = std::cos(inc2);
            double sin_azi1 = std::sin(azi1), cos_azi1 = std::cos(azi1);
            double sin_azi2 = std::sin(azi2), cos_azi2 = std::cos(azi2);

            double cos_dogleg = sin_inc1 * sin_inc2 * (cos_azi1 * cos_azi2 + sin_azi1 * sin_azi2)
                + cos_inc1 * cos_inc2;
            cos_dogleg = std::clamp(cos_dogleg, -1.0, 1.0);
            double dogleg = std::acos(cos_dogleg);

            double rf = (dogleg > 1e-6) ? (2.0 / dogleg * std::tan(dogleg / 2.0)) : 1.0;

            double delta_north = (delta_md / 2.0) * (sin_inc1 * cos_azi1 + sin_inc2 * cos_azi2) * rf;
            double delta_east = (delta_md / 2.0) * (sin_inc1 * sin_azi1 + sin_inc2 * sin_azi2) * rf;
            double delta_tvd = (delta_md / 2.0) * (cos_inc1 + cos_inc2) * rf;

            north[i] = north[i - 1] + delta_north;
            east[i] = east[i - 1] + delta_east;
            tvd[i] = tvd[i - 1] + delta_tvd;
        }
    }

    // ErrorModel implementation
    ErrorModel::ErrorModel(SurveyData survey, const std::string& model_name)
        : survey_(std::move(survey)), model_name_(model_name) {
        is_rev4_ = (model_name_.find("Rev4") != std::string::npos);
        compute_jacobians();
        compute_singularity_info();
    }

    void ErrorModel::compute_jacobians() {
        size_t n = survey_.size();
        drdp_.resize(n, 18);
        drdp_.setZero();

        for (size_t i = 1; i < n; ++i) {
            double md1 = survey_.get_md(i - 1), md2 = survey_.get_md(i);
            double inc1 = survey_.get_inc(i - 1), inc2 = survey_.get_inc(i);
            double azi1 = survey_.get_azi(i - 1), azi2 = survey_.get_azi(i);

            double delta_md = md2 - md1;
            double half_dmd = 0.5 * delta_md;

            double si1 = std::sin(inc1), ci1 = std::cos(inc1);
            double si2 = std::sin(inc2), ci2 = std::cos(inc2);
            double sa1 = std::sin(azi1), ca1 = std::cos(azi1);
            double sa2 = std::sin(azi2), ca2 = std::cos(azi2);

            // drk_dDepth
            double dc_N = 0.5 * (si1 * ca1 + si2 * ca2);
            double dc_E = 0.5 * (si1 * sa1 + si2 * sa2);
            double dc_V = 0.5 * (ci1 + ci2);
            drdp_(i, 0) = dc_N;
            drdp_(i, 1) = dc_E;
            drdp_(i, 2) = dc_V;

            // drk_dInc
            drdp_(i, 3) = half_dmd * ci2 * ca2;
            drdp_(i, 4) = half_dmd * ci2 * sa2;
            drdp_(i, 5) = -half_dmd * si2;
            if (!is_rev4_ && i == 1) {
                drdp_(i, 3) *= 2.0;
            }

            // drk_dAz
            drdp_(i, 6) = -half_dmd * si2 * sa2;
            drdp_(i, 7) = half_dmd * si2 * ca2;

            // drkplus1_dDepth
            drdp_(i - 1, 9) = -dc_N;
            drdp_(i - 1, 10) = -dc_E;
            drdp_(i - 1, 11) = -dc_V;

            // drkplus1_dInc
            drdp_(i - 1, 12) = half_dmd * ci1 * ca1;
            drdp_(i - 1, 13) = half_dmd * ci1 * sa1;
            drdp_(i - 1, 14) = -half_dmd * si1;

            // drkplus1_dAz
            drdp_(i - 1, 15) = -half_dmd * si1 * sa1;
            drdp_(i - 1, 16) = half_dmd * si1 * ca1;
        }
    }

    void ErrorModel::compute_singularity_info() {
        size_t n = survey_.size();
        if (n < 3) return;

        sing_info_.double_delta_md.resize(n - 2);
        sing_info_.delta_md.resize(n - 2);
        sing_info_.azi2.resize(n - 2);

        for (size_t i = 1; i < n - 1; ++i) {
            sing_info_.double_delta_md(i - 1) = survey_.get_md(i + 1) - survey_.get_md(i - 1);
            sing_info_.delta_md(i - 1) = survey_.get_md(i) - survey_.get_md(i - 1);
            sing_info_.azi2(i - 1) = survey_.get_azi(i);
        }
    }

    Eigen::MatrixXd ErrorModel::e_NEV_from_DIA(const Eigen::MatrixXd& e_DIA) const {
        size_t n = survey_.size();
        Eigen::MatrixXd e_NEV = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 1; i < n; ++i) {
            double D = e_DIA(i, 0);
            double I = e_DIA(i, 1);
            double A = e_DIA(i, 2);

            e_NEV(i, 0) = (drdp_(i, 0) + drdp_(i, 9)) * D
                + (drdp_(i, 3) + drdp_(i, 12)) * I
                + (drdp_(i, 6) + drdp_(i, 15)) * A;
            e_NEV(i, 1) = (drdp_(i, 1) + drdp_(i, 10)) * D
                + (drdp_(i, 4) + drdp_(i, 13)) * I
                + (drdp_(i, 7) + drdp_(i, 16)) * A;
            e_NEV(i, 2) = (drdp_(i, 2) + drdp_(i, 11)) * D
                + (drdp_(i, 5) + drdp_(i, 14)) * I
                + (drdp_(i, 8) + drdp_(i, 17)) * A;
        }
        return e_NEV;
    }

    Eigen::MatrixXd ErrorModel::e_NEV_star_from_DIA(const Eigen::MatrixXd& e_DIA) const {
        size_t n = survey_.size();
        Eigen::MatrixXd e_star = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 1; i < n; ++i) {
            double D = e_DIA(i, 0);
            double I = e_DIA(i, 1);
            double A = e_DIA(i, 2);

            e_star(i, 0) = drdp_(i, 0) * D + drdp_(i, 3) * I + drdp_(i, 6) * A;
            e_star(i, 1) = drdp_(i, 1) * D + drdp_(i, 4) * I + drdp_(i, 7) * A;
            e_star(i, 2) = drdp_(i, 2) * D + drdp_(i, 5) * I + drdp_(i, 8) * A;
        }
        return e_star;
    }

    Eigen::MatrixXd ErrorModel::sigma_e_NEV_systematic(const Eigen::MatrixXd& e_NEV,
        const Eigen::MatrixXd& e_NEV_star) const {
        size_t n = survey_.size();
        Eigen::MatrixXd sigma = Eigen::MatrixXd::Zero(n, 3);
        Eigen::Vector3d running_sum = Eigen::Vector3d::Zero();

        for (size_t i = 0; i < n; ++i) {
            sigma.row(i) = e_NEV_star.row(i);
            if (i > 0) {
                sigma.row(i) += running_sum.transpose();
                running_sum += e_NEV.row(i).transpose();
            }
        }
        return sigma;
    }

    ErrorTerm ErrorModel::make_error_term(const std::string& code,
        const std::string& propagation,
        const Eigen::MatrixXd& e_DIA) const {
        ErrorTerm term;
        term.code = code;
        term.propagation = propagation;
        term.e_DIA = e_DIA;

        term.e_NEV = e_NEV_from_DIA(e_DIA);
        term.e_NEV_star = e_NEV_star_from_DIA(e_DIA);

        size_t n = e_DIA.rows();
        if (propagation == "systematic" || propagation == "global" || propagation == "within_pad") {
            term.sigma_e_NEV = sigma_e_NEV_systematic(term.e_NEV, term.e_NEV_star);
            term.cov_NEV.resize(n);
            for (size_t i = 0; i < n; ++i) {
                term.cov_NEV[i] = cov_from_vec(term.sigma_e_NEV.row(i));
            }
        }
        else if (propagation == "random") {
            std::vector<Eigen::Matrix3d> running_cov(n, Eigen::Matrix3d::Zero());
            for (size_t i = 1; i < n; ++i) {
                running_cov[i] = running_cov[i - 1] + cov_from_vec(term.e_NEV.row(i));
            }
            term.cov_NEV.resize(n);
            for (size_t i = 0; i < n; ++i) {
                term.cov_NEV[i] = cov_from_vec(term.e_NEV_star.row(i)) + running_cov[i];
            }
        }

        return term;
    }

    void ErrorModel::addError(const std::string& code,
        const std::string& function_name,
        double magnitude,
        const std::string& propagation) {
        auto it = error_functions_.find(function_name);
        if (it == error_functions_.end()) {
            throw std::runtime_error("Unknown error function: " + function_name);
        }

        ErrorTerm term = it->second(code, *this, magnitude, propagation);
        errors_[code] = term;
        update_covariance_sums();
    }

    void ErrorModel::update_covariance_sums() {
        size_t n = survey_.size();
        cov_NEVs.assign(n, Eigen::Matrix3d::Zero());
        cov_NEVs_random.assign(n, Eigen::Matrix3d::Zero());
        cov_NEVs_systematic.assign(n, Eigen::Matrix3d::Zero());
        cov_NEVs_global.assign(n, Eigen::Matrix3d::Zero());
        cov_NEVs_within_pad.assign(n, Eigen::Matrix3d::Zero());

        for (const auto& pair : errors_) {
            const ErrorTerm& term = pair.second;
            for (size_t i = 0; i < n; ++i) {
                cov_NEVs[i] += term.cov_NEV[i];
                if (term.propagation == "random")
                    cov_NEVs_random[i] += term.cov_NEV[i];
                else if (term.propagation == "systematic")
                    cov_NEVs_systematic[i] += term.cov_NEV[i];
                else if (term.propagation == "global")
                    cov_NEVs_global[i] += term.cov_NEV[i];
                else if (term.propagation == "within_pad")
                    cov_NEVs_within_pad[i] += term.cov_NEV[i];
            }
        }
    }

    bool ErrorModel::loadFromYAMLFile(const std::string& yaml_path) {
        try {
            std::string normalized_path = normalizePath(yaml_path);

            if (!fileExists(normalized_path)) {
                std::vector<std::string> alt_paths = {
                    "models/" + normalized_path,
                    "./models/" + normalized_path,
                    "../models/" + normalized_path,
                    normalized_path + ".yaml",
                    normalized_path + ".yml"
                };

                bool found = false;
                for (const auto& alt : alt_paths) {
                    if (fileExists(alt)) {
                        normalized_path = alt;
                        found = true;
                        break;
                    }
                }

                if (!found) {
                    std::cerr << "Error: YAML file not found: " << yaml_path << "\n";
                    return false;
                }
            }

            YAML::Node config = YAML::LoadFile(normalized_path);

            parseYAMLHeader(config);
            parseYAMLCodes(config);

            std::cout << "Loaded model: " << model_info_.name;
            if (!model_info_.version.empty() && model_info_.version != "1.0") {
                std::cout << " v" << model_info_.version;
            }
            std::cout << "\n";
            std::cout << "Error codes: " << errors_.size() << "\n";

            return true;

        }
        catch (const YAML::Exception& e) {
            std::cerr << "YAML error: " << e.what() << "\n";
            return false;
        }
        catch (const std::exception& e) {
            std::cerr << "Error: " << e.what() << "\n";
            return false;
        }
    }

    void ErrorModel::loadFromYAML(const std::string& yaml_file) {
        if (!loadFromYAMLFile(yaml_file)) {
            throw std::runtime_error("Failed to load YAML file: " + yaml_file);
        }
    }

    void ErrorModel::parseYAMLHeader(const YAML::Node& config) {
        if (!config["header"]) return;

        auto header = config["header"];

        // Читаем название модели (используем Long Name или Short Name)
        if (header["Long Name"] && header["Long Name"].IsScalar()) {
            model_info_.name = header["Long Name"].as<std::string>();
        }
        else if (header["Short Name"] && header["Short Name"].IsScalar()) {
            model_info_.name = header["Short Name"].as<std::string>();
        }
        else if (header["name"] && header["name"].IsScalar()) {
            model_info_.name = header["name"].as<std::string>();
        }
        else {
            model_info_.name = "Unknown";
        }

        // Версия
        if (header["Revision No"] && header["Revision No"].IsScalar()) {
            model_info_.version = std::to_string(header["Revision No"].as<int>());
        }
        else if (header["version"] && header["version"].IsScalar()) {
            model_info_.version = header["version"].as<std::string>();
        }
        else {
            model_info_.version = "1.0";
        }

        // Сохраняем все параметры для информации
        if (header.IsMap()) {
            for (auto it = header.begin(); it != header.end(); ++it) {
                std::string key = it->first.as<std::string>();
                try {
                    if (it->second.IsScalar()) {
                        model_info_.parameters[key] = it->second.as<std::string>();
                    }
                }
                catch (...) {}
            }
        }

        // Парсим числовые параметры
        if (header["G"] && header["G"].IsScalar())
            survey_.header.G = header["G"].as<double>();
        if (header["b_total"] && header["b_total"].IsScalar())
            survey_.header.b_total = header["b_total"].as<double>();
        if (header["dip"] && header["dip"].IsScalar())
            survey_.header.dip = header["dip"].as<double>() * DEG_TO_RAD;
        if (header["latitude"] && header["latitude"].IsScalar())
            survey_.header.latitude = header["latitude"].as<double>();
        if (header["vertical_inc_limit"] && header["vertical_inc_limit"].IsScalar())
            survey_.header.vertical_inc_limit = header["vertical_inc_limit"].as<double>();

        // Tortuosity - может быть в разных форматах
        if (header["Default Tortusity (rad/m)"] && header["Default Tortusity (rad/m)"].IsScalar())
            survey_.header.tortuosity = header["Default Tortusity (rad/m)"].as<double>();
        else if (header["Default Tortuosity (rad/m)"] && header["Default Tortuosity (rad/m)"].IsScalar())
            survey_.header.tortuosity = header["Default Tortuosity (rad/m)"].as<double>();

        // Inclination Range Max
        if (header["Inclination Range Max"] && header["Inclination Range Max"].IsScalar()) {
            std::string inc_max = header["Inclination Range Max"].as<std::string>();
            // Может быть "180 deg" или просто число
            std::istringstream iss(inc_max);
            double value;
            iss >> value;
            if (!iss.fail()) {
                survey_.header.max_inclination = value * DEG_TO_RAD;
            }
        }
    }

    void ErrorModel::parseYAMLCodes(const YAML::Node& config) {
        if (!config["codes"]) {
            std::cerr << "Warning: No 'codes' section in YAML\n";
            return;
        }

        auto codes = config["codes"];
        int loaded = 0, skipped = 0;

        for (auto it = codes.begin(); it != codes.end(); ++it) {
            std::string code = it->first.as<std::string>();
            auto node = it->second;

            try {
                if (!node["function"] || !node["magnitude"] || !node["propagation"]) {
                    std::cerr << "Warning: Missing required fields for code '" << code << "'\n";
                    skipped++;
                    continue;
                }

                std::string function = node["function"].as<std::string>();
                double magnitude = node["magnitude"].as<double>();
                std::string propagation = node["propagation"].as<std::string>();

                if (error_functions_.find(function) != error_functions_.end()) {
                    addError(code, function, magnitude, propagation);
                    loaded++;
                }
                else {
                    std::cerr << "Warning: Function '" << function << "' for code '"
                        << code << "' not registered\n";
                    skipped++;
                }
            }
            catch (const std::exception& e) {
                std::cerr << "Error parsing code '" << code << "': " << e.what() << "\n";
                skipped++;
            }
        }

        std::cout << "Loaded " << loaded << " error codes";
        if (skipped > 0) std::cout << ", skipped " << skipped;
        std::cout << "\n";
    }

    void ErrorModel::registerErrorFunction(const std::string& name, ErrorFunction func) {
        error_functions_[name] = func;
    }

} // namespace iscwsa