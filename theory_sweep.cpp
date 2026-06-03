#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <vector>
#include <algorithm>

using namespace std;

// 各角度における Term A, Term B, Total を計算する構造体
struct Result_under {
    double theta_under;
    double term_a_under;
    double term_b_under;
    double total_under;
};

Result_under calculate_theory_terms_under(double theta_deg_under) {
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
    auto calc_single_a_under = [](double r_i0, double r_i1, double r_i2) {
        double prod_under = (r_i0 * r_i0) * (r_i1 * r_i1) * (r_i2 * r_i2);
        if (std::abs(prod_under) < 1e-20) return 1e15; // 0除算回避用の大きな値
        return (1.0 / 3.0) * (4.0 / prod_under);
    };

    double term_a0_under = calc_single_a_under(r00_under, r01_under, r02_under);
    double term_a1_under = calc_single_a_under(r10_under, r11_under, r12_under);
    double term_a2_under = calc_single_a_under(r20_under, r21_under, r22_under);
    double total_a_under = term_a0_under + term_a1_under + term_a2_under;

    // --- 第2グループ：平面対角エラー由来の項 (Term B) ---
    auto calc_single_b_under = [](double ri0, double ri1, double ri2, double rj0, double rj1, double rj2) {
        double d0 = ri0 + rj0;
        double d1 = ri1 + rj1;
        double d2 = ri2 + rj2;
        double prod_under = (d0 * d0) * (d1 * d1) * (d2 * d2);
        if (std::abs(prod_under) < 1e-20) return 1e15;
        return (2.0 / 3.0) * (2.0 / prod_under);
    };

    double term_b0_under = calc_single_b_under(r00_under, r01_under, r02_under, r10_under, r11_under, r12_under);
    double term_b1_under = calc_single_b_under(r00_under, r01_under, r02_under, r20_under, r21_under, r22_under);
    double term_b2_under = calc_single_b_under(r10_under, r11_under, r12_under, r20_under, r21_under, r22_under);
    double total_b_under = term_b0_under + term_b1_under + term_b2_under;

    return {theta_deg_under, total_a_under, total_b_under, total_a_under + total_b_under};
}

int main() {
    vector<double> angles_under;
    for (double th_under = 0.5; th_under <= 45.0; th_under += 0.5) { // 0度は発散するため0.5度から
        angles_under.push_back(th_under);
    }
    angles_under.push_back(24.095); // 最適角を追加
    sort(angles_under.begin(), angles_under.end());

    ofstream ofs_under("theory_angle_sweep_k3_m2.csv");
    ofs_under << "theta,term_A,term_B,f_R_total" << endl;

    cout << fixed << setprecision(3);
    cout << "--- Theory Sweep Analysis (K=3, M=2) ---" << endl;
    cout << " theta |   term_A   |   term_B   |  f_R_total" << endl;
    cout << "-------|------------|------------|------------" << endl;

    for (double th_under : angles_under) {
        Result_under res_under = calculate_theory_terms_under(th_under);
        
        ofs_under << fixed << setprecision(4) << res_under.theta_under << ","
                  << res_under.term_a_under << ","
                  << res_under.term_b_under << ","
                  << res_under.total_under << endl;

        // 主要なポイントのみ表示
        if (fmod(th_under, 5.0) == 0 || th_under == 24.095 || th_under == 0.5) {
            cout << setw(6) << th_under << " | "
                 << setw(10) << (res_under.term_a_under > 1e6 ? 999999.9 : res_under.term_a_under) << " | "
                 << setw(10) << (res_under.term_b_under > 1e6 ? 999999.9 : res_under.term_b_under) << " | "
                 << setw(10) << (res_under.total_under > 1e6 ? 999999.9 : res_under.total_under) << endl;
        }
    }

    ofs_under.close();
    cout << "----------------------------------------------" << endl;
    cout << "Theoretical sweep data saved to: theory_angle_sweep_k3_m2.csv" << endl;

    return 0;
}
