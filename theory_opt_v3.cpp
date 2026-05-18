#include <iostream>
#include <cmath>
#include <iomanip>
#include <algorithm>
#include <vector>

using namespace std;

// K=3, M=2 (BPSK) 資料の式(62)に基づく評価関数
double calc_f_r_under(double theta_deg_under) {
    double rad_under = theta_deg_under * M_PI / 180.0;
    double c_under = cos(rad_under);
    double s_under = sin(rad_under);
    double c2_under = c_under * c_under;
    double s2_under = s_under * s_under;
    double s3_under = s2_under * s_under;

    // --- 回転行列 R の成分定義 ---
    double r00_under = c2_under;
    double r01_under = -s_under * c_under;
    double r02_under = -s_under;

    double r10_under = s_under * c_under + s2_under * c_under;
    double r11_under = c2_under - s3_under;
    double r12_under = -s_under * c_under;

    double r20_under = s2_under - s_under * c2_under;
    double r21_under = s_under * c_under + s2_under * c_under;
    double r22_under = c2_under;

    // --- 第1グループ：軸上エラー由来の項 (Term A) ---
    auto calc_term_a_under = [](double r_i0, double r_i1, double r_i2) {
        double prod_under = (r_i0 * r_i0) * (r_i1 * r_i1) * (r_i2 * r_i2);
        if (std::abs(prod_under) < 1e-15) return 1e20; // 0除算回避
        return (1.0 / 3.0) * (4.0 / prod_under);
    };

    double term_a0_under = calc_term_a_under(r00_under, r01_under, r02_under);
    double term_a1_under = calc_term_a_under(r10_under, r11_under, r12_under);
    double term_a2_under = calc_term_a_under(r20_under, r21_under, r22_under);
    double total_term_a_under = term_a0_under + term_a1_under + term_a2_under;

    // --- 第2グループ：平面対角エラー由来の項 (Term B) ---
    auto calc_term_b_under = [](double ri0, double ri1, double ri2, double rj0, double rj1, double rj2) {
        double d0 = ri0 + rj0;
        double d1 = ri1 + rj1;
        double d2 = ri2 + rj2;
        double prod_under = (d0 * d0) * (d1 * d1) * (d2 * d2);
        if (std::abs(prod_under) < 1e-15) return 1e20;
        return (2.0 / 3.0) * (2.0 / prod_under);
    };

    double term_b0_under = calc_term_b_under(r00_under, r01_under, r02_under, r10_under, r11_under, r12_under);
    double term_b1_under = calc_term_b_under(r00_under, r01_under, r02_under, r20_under, r21_under, r22_under);
    double term_b2_under = calc_term_b_under(r10_under, r11_under, r12_under, r20_under, r21_under, r22_under);
    double total_term_b_under = term_b0_under + term_b1_under + term_b2_under;

    return total_term_a_under + total_term_b_under;
}

int main() {
    cout << fixed << setprecision(6);
    cout << "--- K=3, M=2 SSD Theoretical Optimization (Eq. 62) ---" << endl;

    double min_f_r_under = 1e20;
    double opt_theta_under = 0;

    // 1次探索 (0.1度刻み)
    for (double theta_deg_under = 0.1; theta_deg_under <= 45.0; theta_deg_under += 0.1) {
        double current_f_under = calc_f_r_under(theta_deg_under);
        if (current_f_under < min_f_r_under) {
            min_f_r_under = current_f_under;
            opt_theta_under = theta_deg_under;
        }
    }

    // 2次探索 (0.001度刻みで精緻化)
    double start_under = std::max(0.1, opt_theta_under - 0.5);
    double end_under = std::min(45.0, opt_theta_under + 0.5);
    for (double theta_deg_under = start_under; theta_deg_under <= end_under; theta_deg_under += 0.001) {
        double current_f_under = calc_f_r_under(theta_deg_under);
        if (current_f_under < min_f_r_under) {
            min_f_r_under = current_f_under;
            opt_theta_under = theta_deg_under;
        }
    }

    cout << "Optimal Theta (K=3, M=2): " << opt_theta_under << " deg" << endl;
    cout << "Minimum f(R)            : " << min_f_r_under << endl;

    return 0;
}
