#include "iscwsa_error_model.hpp"
#include <cmath>
#include <algorithm>

namespace iscwsa {

    // Forward declarations для функций, которые используются до определения
    ErrorTerm XCLA_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XCLH_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XYM3E_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XYM3L_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XYM4L_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XYM3E_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);
    ErrorTerm XYM4E_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation);

    // ========================================================================
    // Depth Errors (Ошибки глубины)
    // ========================================================================

    // DREF - Depth Reference Error
    ErrorTerm DREF_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        e_DIA.col(0).setConstant(mag);
        return model.make_error_term(code, propagation, e_DIA);
    }

    // DSF - Depth Scale Factor Error
    ErrorTerm DSF_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 0) = mag * model.survey().get_md(i);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // DST - Drillstring Stretch Error
    ErrorTerm DST_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 0) = mag * model.survey().tvd[i] * model.survey().get_md(i);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Accelerometer Errors (Ошибки акселерометров)
    // ========================================================================

    // ABZ - Accelerometer Bias Z
    ErrorTerm ABZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double G = model.survey().header.G;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 1) = mag * (-std::sin(inc) / G);
            e_DIA(i, 2) = mag * (std::sin(inc) * std::tan(dip) * std::sin(azi_mag)) / G;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ABXY_TI1 - Accelerometer Bias XY TI1
    ErrorTerm ABXY_TI1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double G = model.survey().header.G;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 1) = mag * (-std::cos(inc) / G);
            e_DIA(i, 2) = mag * (std::cos(inc) * std::tan(dip) * std::sin(azi_mag)) / G;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ABXY_TI2 - Accelerometer Bias XY TI2
    ErrorTerm ABXY_TI2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double G = model.survey().header.G;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            double tan_inc = std::tan(M_PI / 2.0 - inc);
            e_DIA(i, 2) = mag * (tan_inc - std::tan(dip) * std::cos(azi_mag)) / G;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ABIZ - Accelerometer Bias Z (Internal)
    ErrorTerm ABIZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double G = model.survey().header.G;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            double denom = funky_denominator(inc, azi_mag) / G;
            denom = std::max(denom, EPSILON);

            e_DIA(i, 1) = mag * (-std::sin(inc) / G);
            e_DIA(i, 2) = mag * (std::sin(inc) * std::cos(inc) * std::sin(azi_mag) *
                (std::tan(dip) * std::cos(inc) + std::sin(inc) * std::cos(azi_mag))) / denom;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ASZ - Accelerometer Scale Z
    ErrorTerm ASZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 1) = mag * (-std::sin(inc) * std::cos(inc));
            e_DIA(i, 2) = mag * (std::sin(inc) * std::tan(dip) * std::cos(inc) * std::sin(azi_mag));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ASXY_TI1 - Accelerometer Scale XY TI1
    ErrorTerm ASXY_TI1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;
        double sqrt2 = std::sqrt(2.0);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 1) = mag * (std::sin(inc) * std::cos(inc)) / sqrt2;
            e_DIA(i, 2) = mag * (std::sin(inc) * (-std::tan(dip)) * std::cos(inc) * std::sin(azi_mag)) / sqrt2;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ASXY_TI2 - Accelerometer Scale XY TI2
    ErrorTerm ASXY_TI2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 1) = mag * std::sin(inc) * std::cos(inc) / 2.0;
            e_DIA(i, 2) = mag * (std::sin(inc) * (-std::tan(dip)) * std::cos(inc) * std::sin(azi_mag)) / 2.0;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ASXY_TI3 - Accelerometer Scale XY TI3
    ErrorTerm ASXY_TI3_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * (std::sin(inc) * std::tan(dip) * std::cos(azi_mag) - std::cos(inc)) / 2.0;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Magnetometer Errors (Ошибки магнитометров)
    // ========================================================================

    // MBZ - Magnetometer Bias Z
    ErrorTerm MBZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * (-std::sin(inc) * std::sin(azi_mag)) / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MBXY_TI1 - Magnetometer Bias XY TI1
    ErrorTerm MBXY_TI1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * (-std::cos(inc) * std::sin(azi_mag)) / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MBXY_TI2 - Magnetometer Bias XY TI2
    ErrorTerm MBXY_TI2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * std::cos(azi_mag) / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MSZ - Magnetometer Scale Z
    ErrorTerm MSZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = -mag * (std::sin(inc) * std::cos(azi_mag) + std::tan(dip) * std::cos(inc))
                * std::sin(inc) * std::sin(azi_mag);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MSXY_TI1 - Magnetometer Scale XY TI1
    ErrorTerm MSXY_TI1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;
        double sqrt2 = std::sqrt(2.0);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * std::sin(inc) * std::sin(azi_mag) *
                (std::tan(dip) * std::cos(inc) + std::sin(inc) * std::cos(azi_mag)) / sqrt2;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MSXY_TI2 - Magnetometer Scale XY TI2
    ErrorTerm MSXY_TI2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * std::sin(azi_mag) *
                (std::tan(dip) * std::sin(inc) * std::cos(inc) -
                    std::pow(std::cos(inc), 2) * std::cos(azi_mag) - std::cos(azi_mag)) / 2.0;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MSXY_TI3 - Magnetometer Scale XY TI3
    ErrorTerm MSXY_TI3_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * (std::cos(inc) * std::pow(std::cos(azi_mag), 2) -
                std::cos(inc) * std::pow(std::sin(azi_mag), 2) -
                std::tan(dip) * std::sin(inc) * std::cos(azi_mag)) / 2.0;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Misalignment Errors (Ошибки несоосности)
    // ========================================================================

    // XYM1 - X-Y Misalignment 1
    ErrorTerm XYM1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 1) = mag * std::abs(std::sin(model.survey().get_inc(i)));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // XYM2 - X-Y Misalignment 2
    ErrorTerm XYM2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        e_DIA.col(2).setConstant(-mag);
        return model.make_error_term(code, propagation, e_DIA);
    }

    // XYM3 - X-Y Misalignment 3
    ErrorTerm XYM3_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];
            e_DIA(i, 1) = mag * std::abs(std::cos(inc)) * std::cos(azi_true);

            if (std::sin(inc) > 1e-6) {
                e_DIA(i, 2) = -mag * std::abs(std::cos(inc)) * std::sin(azi_true) / std::sin(inc);
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // XYM4 - X-Y Misalignment 4
    ErrorTerm XYM4_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];
            e_DIA(i, 1) = mag * std::abs(std::cos(inc)) * std::sin(azi_true);

            if (std::sin(inc) > 1e-6) {
                e_DIA(i, 2) = mag * std::abs(std::cos(inc)) * std::cos(azi_true) / std::sin(inc);
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }
    ErrorTerm XYM3L_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        // Коэффициент для длинных интервалов
        std::vector<double> coeff(n, 1.0);
        for (size_t i = 1; i < n; ++i) {
            double delta_md = model.survey().get_md(i) - model.survey().get_md(i - 1);
            coeff[i] = std::max(1.0, std::sqrt(10.0 / delta_md));
        }

        for (size_t i = 1; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            e_DIA(i, 1) = mag * std::abs(std::cos(inc)) * std::cos(azi_true) * coeff[i];

            if (std::sin(inc) > 1e-6) {
                e_DIA(i, 2) = -mag * std::abs(std::cos(inc)) * std::sin(azi_true) / std::sin(inc) * coeff[i];
            }
            else {
                e_DIA(i, 2) = mag * coeff[i];
            }
        }

        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // XYM4L - X-Y Misalignment 4 Long
    // ========================================================================
    ErrorTerm XYM4L_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        // Коэффициент для длинных интервалов
        std::vector<double> coeff(n, 1.0);
        for (size_t i = 1; i < n; ++i) {
            double delta_md = model.survey().get_md(i) - model.survey().get_md(i - 1);
            coeff[i] = std::max(1.0, std::sqrt(10.0 / delta_md));
        }

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            e_DIA(i, 1) = mag * std::abs(std::cos(inc)) * std::sin(azi_true) * coeff[i];

            if (std::sin(inc) > 1e-6) {
                e_DIA(i, 2) = mag * std::abs(std::cos(inc)) * std::cos(azi_true) / std::sin(inc) * coeff[i];
            }
        }

        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // XYM3E - X-Y Misalignment 3 Enhanced
    // ========================================================================
    ErrorTerm XYM3E_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        // Аналогично XYM3L, но с random propagation
        return XYM3L_func(code, model, mag, propagation);
    }

    // ========================================================================
    // XYM4E - X-Y Misalignment 4 Enhanced
    // ========================================================================
    ErrorTerm XYM4E_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        // Аналогично XYM4L, но с random propagation
        return XYM4L_func(code, model, mag, propagation);
    }

    // ========================================================================
    // Other Errors (Прочие ошибки)
    // ========================================================================

    // SAG - Sag Correction Error
    ErrorTerm SAG_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 1) = mag * std::sin(model.survey().get_inc(i));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // SAGE - Sag Correction Error (Enhanced)
    ErrorTerm SAGE_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 1) = mag * std::pow(std::sin(model.survey().get_inc(i)), 0.25);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // AZ - Azimuth Reference Error
    ErrorTerm AZ_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        e_DIA.col(2).setConstant(mag);
        return model.make_error_term(code, propagation, e_DIA);
    }

    // DBH - Drillstring Borehole Interference
    ErrorTerm DBH_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 2) = mag / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // DBHR - Drillstring Borehole Interference (Random)
    ErrorTerm DBHR_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        // Аналогично DBH, но с random propagation
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 2) = mag / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // AMIL - Axial Magnetic Interference Limit
    ErrorTerm AMIL_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * (-std::sin(inc) * std::sin(azi_mag)) / (B * std::cos(dip));
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // AMID - Axial Magnetic Interference
    ErrorTerm AMID_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            e_DIA(i, 2) = mag * std::sin(inc) * std::sin(azi_mag);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // CNA - Continuous North Alignment
    ErrorTerm CNA_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            if (std::sin(inc) > 1e-6) {
                e_DIA(i, 2) = mag / std::sin(inc);
            }
            else {
                e_DIA(i, 2) = mag;  // Обработка сингулярности
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // CNI - Continuous Inclination
    ErrorTerm CNI_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        e_DIA.col(1).setConstant(mag);
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MDI - Magnetic Dip Interference
    ErrorTerm MDI_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            double denom = funky_denominator(inc, azi_mag);

            e_DIA(i, 2) = -mag * std::sin(inc) * std::sin(azi_mag) *
                (std::cos(inc) - std::tan(dip) * std::sin(inc) * std::cos(azi_mag)) / denom;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // MFI - Magnetic Field Interference
    ErrorTerm MFI_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double B = model.survey().header.b_total;
        double dip = model.survey().header.dip;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_mag = model.survey().azi_mag_rad[i];
            double denom = funky_denominator(inc, azi_mag);

            e_DIA(i, 2) = -mag * std::sin(inc) * std::sin(azi_mag) *
                (std::tan(dip) * std::cos(inc) + std::sin(inc) * std::cos(azi_mag)) / (denom * B);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Gyro Errors (Ошибки гироскопов)
    // ========================================================================

    // GXY_B1 - Gyro Bias 1
    ErrorTerm GXY_B1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double earth_rate = model.survey().header.earth_rate;
        double lat_rad = model.survey().header.latitude * DEG_TO_RAD;
        double vertical_limit = model.survey().header.vertical_inc_limit;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            if (inc <= vertical_limit) {
                e_DIA(i, 2) = mag * std::sin(azi_true) /
                    (earth_rate * std::cos(lat_rad) * std::cos(inc));
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // GXY_B2 - Gyro Bias 2
    ErrorTerm GXY_B2_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double earth_rate = model.survey().header.earth_rate;
        double lat_rad = model.survey().header.latitude * DEG_TO_RAD;
        double vertical_limit = model.survey().header.vertical_inc_limit;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            if (inc <= vertical_limit) {
                e_DIA(i, 2) = mag * std::cos(azi_true) /
                    (earth_rate * std::cos(lat_rad));
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // GXY_G1 - Gyro Scale 1
    ErrorTerm GXY_G1_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double earth_rate = model.survey().header.earth_rate;
        double lat_rad = model.survey().header.latitude * DEG_TO_RAD;
        double vertical_limit = model.survey().header.vertical_inc_limit;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            if (inc <= vertical_limit) {
                e_DIA(i, 2) = mag * std::cos(azi_true) * std::sin(inc) /
                    (earth_rate * std::cos(lat_rad));
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // GXY_G4 - Gyro Scale 4
    ErrorTerm GXY_G4_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double earth_rate = model.survey().header.earth_rate;
        double lat_rad = model.survey().header.latitude * DEG_TO_RAD;
        double vertical_limit = model.survey().header.vertical_inc_limit;

        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().azi_true_rad[i];

            if (inc <= vertical_limit) {
                e_DIA(i, 2) = mag * std::sin(azi_true) * std::tan(inc) /
                    (earth_rate * std::cos(lat_rad));
            }
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Tortuosity Errors (Ошибки из-за извилистости)
    // ========================================================================

    // XCL - Tortuosity (общая функция)
    ErrorTerm XCL_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        // Перенаправляет на XCLA или XCLH в зависимости от кода
        if (code == "XCLA") {
            return XCLA_func(code, model, mag, propagation);
        }
        else {
            return XCLH_func(code, model, mag, propagation);
        }
    }

    // XCLA - Tortuosity Azimuth
    ErrorTerm XCLA_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double tortuosity = model.survey().header.tortuosity;

        for (size_t i = 1; i < n; ++i) {
            double delta_md = model.survey().get_md(i) - model.survey().get_md(i - 1);
            double inc = model.survey().get_inc(i);
            double azi_true = model.survey().get_azi(i);
            double azi_prev = model.survey().get_azi(i - 1);

            double azi_change = std::abs(std::sin(inc) * (azi_true - azi_prev));
            double tort_term = tortuosity * delta_md;
            double weight = std::max(azi_change, tort_term);

            e_DIA(i, 0) = -delta_md * weight * std::sin(azi_true) * mag;
            e_DIA(i, 1) = delta_md * weight * std::cos(azi_true) * mag;
        }

        // Для tortuosity используем прямое преобразование в NEV
        ErrorTerm term = model.make_error_term(code, propagation, e_DIA);
        term.e_NEV = e_DIA;
        term.e_NEV_star = e_DIA;
        return term;
    }

    // XCLH - Tortuosity Inclination
    ErrorTerm XCLH_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double tortuosity = model.survey().header.tortuosity;

        for (size_t i = 1; i < n; ++i) {
            double delta_md = model.survey().get_md(i) - model.survey().get_md(i - 1);
            double inc = model.survey().get_inc(i);
            double inc_prev = model.survey().get_inc(i - 1);
            double azi_true = model.survey().get_azi(i);

            double inc_change = std::abs(inc - inc_prev);
            double tort_term = tortuosity * delta_md;
            double weight = std::max(inc_change, tort_term);

            e_DIA(i, 0) = delta_md * weight * std::cos(inc) * std::cos(azi_true) * mag;
            e_DIA(i, 1) = delta_md * weight * std::cos(inc) * std::sin(azi_true) * mag;
            e_DIA(i, 2) = -delta_md * weight * std::sin(inc) * mag;
        }

        // Для tortuosity используем прямое преобразование в NEV
        ErrorTerm term = model.make_error_term(code, propagation, e_DIA);
        term.e_NEV = e_DIA;
        term.e_NEV_star = e_DIA;
        return term;
    }

    // ========================================================================
    // AXYZ Errors (для гироскопов)
    // ========================================================================

    // AXYZ_MIS - AXYZ Misalignment
    ErrorTerm AXYZ_MIS_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            e_DIA(i, 1) = mag;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // AXYZ_SF - AXYZ Scale Factor
    ErrorTerm AXYZ_SF_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            e_DIA(i, 1) = mag * 1.3 * std::sin(inc) * std::cos(inc);
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // AXYZ_ZB - AXYZ Z-Bias
    ErrorTerm AXYZ_ZB_func(const std::string& code, const ErrorModel& model,
        double mag, const std::string& propagation) {
        size_t n = model.survey().size();
        Eigen::MatrixXd e_DIA = Eigen::MatrixXd::Zero(n, 3);
        double G = model.survey().header.G;
        for (size_t i = 0; i < n; ++i) {
            double inc = model.survey().get_inc(i);
            e_DIA(i, 1) = mag * std::sin(inc) / G;
        }
        return model.make_error_term(code, propagation, e_DIA);
    }

    // ========================================================================
    // Регистрация всех функций ошибок
    // ========================================================================

    void registerAllErrorFunctions() {
        // Depth errors
        ErrorModel::registerErrorFunction("DREF", DREF_func);
        ErrorModel::registerErrorFunction("DSF", DSF_func);
        ErrorModel::registerErrorFunction("DST", DST_func);

        // Accelerometer errors
        ErrorModel::registerErrorFunction("ABZ", ABZ_func);
        ErrorModel::registerErrorFunction("ABXY_TI1", ABXY_TI1_func);
        ErrorModel::registerErrorFunction("ABXY_TI2", ABXY_TI2_func);
        ErrorModel::registerErrorFunction("ABIZ", ABIZ_func);
        ErrorModel::registerErrorFunction("ASZ", ASZ_func);
        ErrorModel::registerErrorFunction("ASXY_TI1", ASXY_TI1_func);
        ErrorModel::registerErrorFunction("ASXY_TI2", ASXY_TI2_func);
        ErrorModel::registerErrorFunction("ASXY_TI3", ASXY_TI3_func);

        // Magnetometer errors
        ErrorModel::registerErrorFunction("MBZ", MBZ_func);
        ErrorModel::registerErrorFunction("MBXY_TI1", MBXY_TI1_func);
        ErrorModel::registerErrorFunction("MBXY_TI2", MBXY_TI2_func);
        ErrorModel::registerErrorFunction("MSZ", MSZ_func);
        ErrorModel::registerErrorFunction("MSXY_TI1", MSXY_TI1_func);
        ErrorModel::registerErrorFunction("MSXY_TI2", MSXY_TI2_func);
        ErrorModel::registerErrorFunction("MSXY_TI3", MSXY_TI3_func);

        // Misalignment errors
        ErrorModel::registerErrorFunction("XYM1", XYM1_func);
        ErrorModel::registerErrorFunction("XYM2", XYM2_func);
        ErrorModel::registerErrorFunction("XYM3", XYM3_func);
        ErrorModel::registerErrorFunction("XYM4", XYM4_func);
        ErrorModel::registerErrorFunction("XYM3L", XYM3L_func);
        ErrorModel::registerErrorFunction("XYM4L", XYM4L_func);
        ErrorModel::registerErrorFunction("XYM3E", XYM3E_func);
        ErrorModel::registerErrorFunction("XYM4E", XYM4E_func);

        // Other errors
        ErrorModel::registerErrorFunction("SAG", SAG_func);
        ErrorModel::registerErrorFunction("SAGE", SAGE_func);
        ErrorModel::registerErrorFunction("AZ", AZ_func);
        ErrorModel::registerErrorFunction("DBH", DBH_func);
        ErrorModel::registerErrorFunction("DBHR", DBHR_func);
        ErrorModel::registerErrorFunction("AMIL", AMIL_func);
        ErrorModel::registerErrorFunction("AMID", AMID_func);
        ErrorModel::registerErrorFunction("CNA", CNA_func);
        ErrorModel::registerErrorFunction("CNI", CNI_func);
        ErrorModel::registerErrorFunction("MDI", MDI_func);
        ErrorModel::registerErrorFunction("MFI", MFI_func);

        // Gyro errors
        ErrorModel::registerErrorFunction("GXY_B1", GXY_B1_func);
        ErrorModel::registerErrorFunction("GXY_B2", GXY_B2_func);
        ErrorModel::registerErrorFunction("GXY_G1", GXY_G1_func);
        ErrorModel::registerErrorFunction("GXY_G4", GXY_G4_func);

        // Tortuosity errors
        ErrorModel::registerErrorFunction("XCL", XCL_func);
        ErrorModel::registerErrorFunction("XCLA", XCLA_func);
        ErrorModel::registerErrorFunction("XCLH", XCLH_func);

        // AXYZ errors
        ErrorModel::registerErrorFunction("AXYZ_MIS", AXYZ_MIS_func);
        ErrorModel::registerErrorFunction("AXYZ_SF", AXYZ_SF_func);
        ErrorModel::registerErrorFunction("AXYZ_ZB", AXYZ_ZB_func);
        // Алиасы для DBH (все используют одну функцию)
        ErrorModel::registerErrorFunction("DBH-OH", DBH_func);
        ErrorModel::registerErrorFunction("DBH-OI", DBH_func);
        ErrorModel::registerErrorFunction("DBH-OS", DBH_func);
        ErrorModel::registerErrorFunction("DBH-U", DBH_func);
        ErrorModel::registerErrorFunction("DBHR", DBH_func);  // DBHR тоже использует DBH_func

        // Алиасы для AZ (деклинация)
        ErrorModel::registerErrorFunction("DEC-OH", AZ_func);
        ErrorModel::registerErrorFunction("DEC-OI", AZ_func);
        ErrorModel::registerErrorFunction("DEC-OS", AZ_func);
        ErrorModel::registerErrorFunction("DEC-U", AZ_func);
        ErrorModel::registerErrorFunction("DECR", AZ_func);

        // Алиасы для DREF
        ErrorModel::registerErrorFunction("DRFR", DREF_func);

        // Алиасы для DSF
        ErrorModel::registerErrorFunction("DSFS", DSF_func);

        // Алиасы для DST
        ErrorModel::registerErrorFunction("DSTG", DST_func);

        // Алиасы для SAGE
        ErrorModel::registerErrorFunction("SAGE", SAGE_func);

        std::cout << "Registered " << ErrorModel::error_functions_.size() << " error functions\n";
    }

} // namespace iscwsa