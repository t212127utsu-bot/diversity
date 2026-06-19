#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <vector>
#include <algorithm>

using namespace std;

// 資料の式(62)の重み付けを厳密に反映した BER 理論値計算
double calculate_strict_theory_ber_under(double theta_deg_under, double EsN0_dB_under) {
    double rad_under = theta_deg_under * M_PI / 180.0;
    double c_under = cos(rad_under);
    double s_under = sin(rad_under);
    double c2_under = c_under * c_under;
    double s2_under = s_under * s_under;
    double s3_under = s2_under * s_under;

    double EsN0_lin_under = pow(10.0, EsN0_dB_under / 10.0);

    // 正しい回転行列の要素定義 (R = Rz * Ry * Rx)
    double r_under[3][3];
    r_under[0][0] = c2_under;         r_under[0][1] = c_under * s2_under - s_under * c_under; r_under[0][2] = c2_under * s_under + s2_under;
    r_under[1][0] = s_under * c_under; r_under[1][1] = s3_under + c2_under; r_under[1][2] = s2_under * c_under - c_under * s_under;
    r_under[2][0] = -s_under;         r_under[2][1] = c_under * s_under; r_under[2][2] = c2_under;


    // SNR を考慮した項の計算用ラムダ
    auto calc_snr_term_under = [&](const vector<double>& dy_under, double numerator_under) {
        double prod_under = 1.0;
        for (double val_under : dy_under) {
            // 分母: prod(1 + (Es/4N0) * dy^2)
            prod_under *= (1.0 + (EsN0_lin_under / 4.0) * (val_under * val_under));
        }
        return numerator_under / prod_under;
    };

    // --- 第1グループ：軸上エラー由来 (Term A, Weight 1/3, Num 4) ---
    double term_a_total_under = 0;
    for (int i = 0; i < 3; ++i) {
        vector<double> dy_under = {2.0 * r_under[i][0], 2.0 * r_under[i][1], 2.0 * r_under[i][2]};
        term_a_total_under += (1.0 / 3.0) * calc_snr_term_under(dy_under, 4.0);
    }

    // --- 第2グループ：平面対角エラー由来 (Term B, Weight 2/3, Num 2) ---
    double term_b_total_under = 0;
    int pairs_under[3][2] = {{0,1}, {0,2}, {1,2}};
    for (int p = 0; p < 3; ++p) {
        int i = pairs_under[p][0];
        int j = pairs_under[p][1];
        vector<double> dy_under = {2.0 * (r_under[i][0] + r_under[j][0]), 
                                   2.0 * (r_under[i][1] + r_under[j][1]), 
                                   2.0 * (r_under[i][2] + r_under[j][2])};
        term_b_total_under += (2.0 / 3.0) * calc_snr_term_under(dy_under, 2.0);
    }

    return term_a_total_under + term_b_total_under;
}

int main() {
    double EsN0_dB_under = 25.0;
    vector<double> angles_under;
    for (double th_under = 0.0; th_under <= 45.01; th_under += 0.5) {
        angles_under.push_back(th_under);
    }
    angles_under.push_back(24.095);
    sort(angles_under.begin(), angles_under.end());
    angles_under.erase(unique(angles_under.begin(), angles_under.end()), angles_under.end());

    ofstream ofs_under("theory_ber_comparison_k3_m2_25dB.csv");
    ofs_under << "theta,BER_theory_bound" << endl;

    for (double th_under : angles_under) {
        double ber_bound_under = calculate_strict_theory_ber_under(th_under, EsN0_dB_under);
        ofs_under << fixed << setprecision(4) << th_under << ","
                  << scientific << setprecision(8) << ber_bound_under << endl;
    }

    ofs_under.close();
    cout << "Strict theoretical BER sweep (Eq. 62 based) saved to: theory_ber_comparison_k3_m2_25dB.csv" << endl;

    return 0;
}
