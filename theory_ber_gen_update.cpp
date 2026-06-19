#include <iostream>
#include <cmath>
#include <iomanip>
#include <fstream>
#include <vector>
#include <algorithm>

using namespace std;

// 理論的な BER 上界を計算する関数 (Es/N0 を考慮)
double calculate_theoretical_ber_under(double theta_deg_under, double EsN0_dB_under) {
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


    auto calc_bound_term_under = [&](const vector<double>& dy_under, int h_dist_under) {
        double prod_under = 1.0;
        for (double val_under : dy_under) {
            prod_under *= (1.0 + (EsN0_lin_under / 4.0) * (val_under * val_under));
        }
        return (double)h_dist_under / prod_under;
    };

    double total_bound_under = 0;

    // 軸上エラー (Hamming=1)
    for (int i = 0; i < 3; ++i) {
        vector<double> dy_under = {2.0 * r_under[i][0], 2.0 * r_under[i][1], 2.0 * r_under[i][2]};
        total_bound_under += calc_bound_term_under(dy_under, 1);
    }

    // 平面対角エラー (Hamming=2)
    int pairs_under[3][2] = {{0,1}, {0,2}, {1,2}};
    for (int p = 0; p < 3; ++p) {
        int i = pairs_under[p][0];
        int j = pairs_under[p][1];
        vector<double> dy_under = {2.0 * (r_under[i][0] + r_under[j][0]), 
                                   2.0 * (r_under[i][1] + r_under[j][1]), 
                                   2.0 * (r_under[i][2] + r_under[j][2])};
        total_bound_under += calc_bound_term_under(dy_under, 2);
    }

    return total_bound_under / 8.0;
}

int main() {
    double EsN0_dB_under = 25.0;
    vector<double> angles_under;
    // 0度から45度まで0.5度刻み
    for (double th_under = 0.0; th_under <= 45.01; th_under += 0.5) {
        angles_under.push_back(th_under);
    }
    // 最適角も追加
    angles_under.push_back(24.095);
    sort(angles_under.begin(), angles_under.end());
    // 重複を削除 (24.0度と24.095度などは残るが、もし0.5刻みに重なれば消す)
    angles_under.erase(unique(angles_under.begin(), angles_under.end()), angles_under.end());

    ofstream ofs_under("theory_ber_comparison_k3_m2_25dB.csv");
    ofs_under << "theta,BER_theory_bound" << endl;

    for (double th_under : angles_under) {
        double ber_bound_under = calculate_theoretical_ber_under(th_under, EsN0_dB_under);
        ofs_under << fixed << setprecision(4) << th_under << ","
                  << scientific << setprecision(8) << ber_bound_under << endl;
    }

    ofs_under.close();
    cout << "Updated theoretical BER sweep (0.0-45.0 deg) saved to: theory_ber_comparison_k3_m2_25dB.csv" << endl;

    return 0;
}
