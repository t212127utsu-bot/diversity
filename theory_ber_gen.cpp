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


    // 支配的な誤りベクトル (BPSK, d=1 -> Delta_x = 2)
    // 1. 軸上エラー (3パターン: (2,0,0), (0,2,0), (0,0,2))
    // 2. 平面対角エラー (3パターン: (2,2,0), (2,0,2), (0,2,2))
    
    auto calc_bound_term_under = [&](const vector<double>& dy_under, int h_dist_under) {
        double prod_under = 1.0;
        for (double val_under : dy_under) {
            prod_under *= (1.0 + (EsN0_lin_under / 4.0) * (val_under * val_under));
        }
        return (double)h_dist_under / prod_under;
    };

    double total_bound_under = 0;

    // Term A 相当 (軸上エラー, Hamming=1, 3通り)
    for (int i = 0; i < 3; ++i) {
        vector<double> dy_under = {2.0 * r_under[i][0], 2.0 * r_under[i][1], 2.0 * r_under[i][2]};
        total_bound_under += calc_bound_term_under(dy_under, 1);
    }

    // Term B 相当 (平面対角エラー, Hamming=2, 3通り)
    // (r0+r1), (r0+r2), (r1+r2)
    int pairs_under[3][2] = {{0,1}, {0,2}, {1,2}};
    for (int p = 0; p < 3; ++p) {
        int i = pairs_under[p][0];
        int j = pairs_under[p][1];
        vector<double> dy_under = {2.0 * (r_under[i][0] + r_under[j][0]), 
                                   2.0 * (r_under[i][1] + r_under[j][1]), 
                                   2.0 * (r_under[i][2] + r_under[j][2])};
        total_bound_under += calc_bound_term_under(dy_under, 2);
    }

    // 係数 1 / (M^K * log2 M) = 1 / (8 * 1)
    return total_bound_under / 8.0;
}

int main() {
    double EsN0_dB_under = 25.0;
    vector<double> angles_under;
    for (double th_under = 0.5; th_under <= 44.51; th_under += 0.5) {
        angles_under.push_back(th_under);
    }
    angles_under.push_back(24.095);
    sort(angles_under.begin(), angles_under.end());

    ofstream ofs_under("theory_ber_comparison_k3_m2_25dB.csv");
    ofs_under << "theta,BER_theory_bound" << endl;

    cout << fixed << setprecision(3);
    cout << "--- Theoretical BER Bound Sweep (Es/N0 = 25dB) ---" << endl;
    cout << " theta [deg] |   BER_theory_bound" << endl;
    cout << "-------------|-------------------" << endl;

    for (double th_under : angles_under) {
        double ber_bound_under = calculate_theoretical_ber_under(th_under, EsN0_dB_under);
        
        ofs_under << fixed << setprecision(4) << th_under << ","
                  << scientific << setprecision(8) << ber_bound_under << endl;

        if (fmod(th_under, 5.0) == 0 || th_under == 24.095 || th_under == 0.5) {
            cout << setw(12) << th_under << " | " << scientific << ber_bound_under << endl;
        }
    }

    ofs_under.close();
    cout << "--------------------------------------------------" << endl;
    cout << "Theoretical BER data saved to: theory_ber_comparison_k3_m2_25dB.csv" << endl;

    return 0;
}
