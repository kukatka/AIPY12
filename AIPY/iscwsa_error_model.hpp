#ifndef ISCWSA_ERROR_MODEL_HPP
#define ISCWSA_ERROR_MODEL_HPP

#include <Eigen/Dense>
#include <vector>
#include <string>
#include <unordered_map>
#include <functional>
#include <cmath>
#include <algorithm>
#include <memory>
#include <fstream>
#include <iostream>
#include <sstream>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

namespace YAML {
    class Node;
}

namespace iscwsa {

    // Константы
    constexpr double DEG_TO_RAD = M_PI / 180.0;
    constexpr double RAD_TO_DEG = 180.0 / M_PI;
    constexpr double G_STANDARD = 9.80665;
    constexpr double EPSILON = 1e-6;

    // Структуры данных
    struct SurveyStation {
        double md;      // measured depth [m]
        double inc;     // inclination [rad]
        double azi;     // azimuth [rad]

        SurveyStation(double m = 0, double i = 0, double a = 0)
            : md(m), inc(i), azi(a) {
        }
    };

    struct SurveyHeader {
        double G = G_STANDARD;
        double b_total = 50000.0;           // nT
        double dip = 60.0 * DEG_TO_RAD;     // rad
        double latitude = 60.0;             // deg
        double earth_rate = 7.292115e-5;    // rad/s
        double vertical_inc_limit = 0.1 * DEG_TO_RAD;
        double tortuosity = 0.0;
        std::string azi_reference = "true";
        double max_inclination = 90.0 * DEG_TO_RAD;
    };

    class SurveyData {
    public:
        std::vector<SurveyStation> stations;
        SurveyHeader header;

        std::vector<double> tvd;
        std::vector<double> north, east;
        std::vector<double> azi_mag_rad;
        std::vector<double> azi_true_rad;

        SurveyData() = default;
        void compute_tvd_and_coords();
        size_t size() const { return stations.size(); }

        double get_md(size_t i) const { return stations[i].md; }
        double get_inc(size_t i) const { return stations[i].inc; }
        double get_azi(size_t i) const { return stations[i].azi; }
    };

    class ErrorModel;

    struct ErrorTerm {
        std::string code;
        std::string propagation;

        Eigen::MatrixXd e_DIA;
        Eigen::MatrixXd e_NEV;
        Eigen::MatrixXd e_NEV_star;
        Eigen::MatrixXd sigma_e_NEV;
        std::vector<Eigen::Matrix3d> cov_NEV;

        ErrorTerm() = default;
    };

    using ErrorFunction = std::function<ErrorTerm(
        const std::string& code,
        const ErrorModel& model,
        double mag,
        const std::string& propagation)>;

    class ErrorModel {
    public:
        ErrorModel(SurveyData survey, const std::string& model_name);

        void addError(const std::string& code,
            const std::string& function_name,
            double magnitude,
            const std::string& propagation);

        bool loadFromYAMLFile(const std::string& yaml_path);
        void loadFromYAML(const std::string& yaml_file);

        static size_t getRegisteredFunctionCount() { return error_functions_.size(); }

        // Или сделайте дружественную функцию
        friend void registerAllErrorFunctions();

        static void registerErrorFunction(const std::string& name, ErrorFunction func);

        Eigen::MatrixXd e_NEV_from_DIA(const Eigen::MatrixXd& e_DIA) const;
        Eigen::MatrixXd e_NEV_star_from_DIA(const Eigen::MatrixXd& e_DIA) const;
        Eigen::MatrixXd sigma_e_NEV_systematic(const Eigen::MatrixXd& e_NEV,
            const Eigen::MatrixXd& e_NEV_star) const;

        ErrorTerm make_error_term(const std::string& code,
            const std::string& propagation,
            const Eigen::MatrixXd& e_DIA) const;

        const SurveyData& survey() const { return survey_; }
        const std::unordered_map<std::string, ErrorTerm>& errors() const { return errors_; }
        const Eigen::MatrixXd& drdp() const { return drdp_; }

        struct SingularityInfo {
            Eigen::VectorXd double_delta_md;
            Eigen::VectorXd delta_md;
            Eigen::VectorXd azi2;
        };
        const SingularityInfo& sing_info() const { return sing_info_; }

        std::vector<Eigen::Matrix3d> cov_NEVs;
        std::vector<Eigen::Matrix3d> cov_NEVs_random;
        std::vector<Eigen::Matrix3d> cov_NEVs_systematic;
        std::vector<Eigen::Matrix3d> cov_NEVs_global;
        std::vector<Eigen::Matrix3d> cov_NEVs_within_pad;

        struct ModelInfo {
            std::string name;
            std::string version;
            std::unordered_map<std::string, std::string> parameters;
        };
        ModelInfo getModelInfo() const { return model_info_; }

    private:
        SurveyData survey_;
        std::string model_name_;
        std::unordered_map<std::string, ErrorTerm> errors_;
        ModelInfo model_info_;

        Eigen::MatrixXd drdp_;
        SingularityInfo sing_info_;
        bool is_rev4_ = false;

        static std::unordered_map<std::string, ErrorFunction> error_functions_;

        void compute_jacobians();
        void compute_singularity_info();
        void update_covariance_sums();
        void parseYAMLHeader(const YAML::Node& config);
        void parseYAMLCodes(const YAML::Node& config);
    };

    Eigen::Matrix3d cov_from_vec(const Eigen::Vector3d& e);
    double funky_denominator(double inc, double azi_mag);
    std::vector<double> funky_denominator_array(const std::vector<double>& inc,
        const std::vector<double>& azi_mag);

    void registerAllErrorFunctions();

} // namespace iscwsa

#endif // ISCWSA_ERROR_MODEL_HPP